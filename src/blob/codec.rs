//! Integer transforms, byte order, compression scratch, and decompression.

use super::*;

thread_local! {
    // Independent, dictionary-free frames retain the existing decoder contract.
    static COMPRESSOR: std::cell::RefCell<Option<zstd::bulk::Compressor<'static>>> =
        std::cell::RefCell::new(zstd::bulk::Compressor::new(ZSTD_LEVEL).ok());
    static ENCODING_ERROR: std::cell::RefCell<Option<String>> = std::cell::RefCell::new(None);
    static VARINT_SCRATCH: std::cell::RefCell<Vec<u8>> = std::cell::RefCell::new(Vec::new());
}

/// Delta-encode a slice of i32 values.
/// Returns the deltas: [v[0], v[1]-v[0], v[2]-v[1], ...]
pub(super) fn delta_encode(values: &[i32]) -> Vec<i32> {
    if values.is_empty() {
        return Vec::new();
    }
    let mut deltas = Vec::with_capacity(values.len());
    deltas.push(values[0]);
    for i in 1..values.len() {
        let Some(delta) = values[i].checked_sub(values[i - 1]) else {
            record_encoding_error("Delta exceeds signed 32-bit storage range");
            return Vec::new();
        };
        deltas.push(delta);
    }
    deltas
}

/// Zigzag-encode signed integers to unsigned (maps negatives to odds, positives to evens).
/// This makes small-magnitude values (positive or negative) encode as small unsigned values.
#[inline]
pub(super) fn zigzag_encode_val(val: i32) -> u32 {
    ((val << 1) ^ (val >> 31)) as u32
}

/// Encode unsigned integers as variable-length bytes (LEB128).
pub(super) fn varint_encode(values: &[u32]) -> Vec<u8> {
    let mut buf = Vec::with_capacity(values.len() * 2);
    for &val in values {
        let mut v = val;
        loop {
            let mut byte = (v & 0x7F) as u8;
            v >>= 7;
            if v != 0 {
                byte |= 0x80;
            }
            buf.push(byte);
            if v == 0 {
                break;
            }
        }
    }
    buf
}

/// Compress bytes with zstd using a reusable worker-local compressor.
pub(super) fn take_encoding_error() -> Option<String> {
    ENCODING_ERROR.with(|error| error.borrow_mut().take())
}

pub(super) fn zstd_compress(data: &[u8]) -> Vec<u8> {
    let result = COMPRESSOR.with(|slot| {
        if let Some(compressor) = slot.borrow_mut().as_mut() {
            compressor.compress(data).map_err(|e| e.to_string())
        } else {
            zstd::encode_all(data, ZSTD_LEVEL).map_err(|e| e.to_string())
        }
    });
    match result {
        Ok(bytes) => bytes,
        Err(error) => {
            record_encoding_error(error);
            Vec::new()
        }
    }
}

/// Fuse delta/zigzag/varint transforms into reusable worker-local scratch.
/// Only the final compressed frame is owned by the output blob.
pub(super) fn compress_varints(values: impl IntoIterator<Item = i32>, delta: bool) -> Vec<u8> {
    VARINT_SCRATCH.with(|slot| {
        let mut scratch = slot.borrow_mut();
        scratch.clear();
        let mut previous = 0i32;
        for value in values {
            let signed = if delta {
                let Some(difference) = value.checked_sub(previous) else {
                    record_encoding_error("Delta exceeds signed 32-bit storage range");
                    return Vec::new();
                };
                difference
            } else {
                value
            };
            previous = value;
            let mut v = zigzag_encode_val(signed);
            loop {
                let byte = (v & 0x7f) as u8;
                v >>= 7;
                scratch.push(if v == 0 { byte } else { byte | 0x80 });
                if v == 0 {
                    break;
                }
            }
        }
        zstd_compress(&scratch)
    })
}

/// Write a little-endian u32 to a buffer.
pub(super) fn write_u32(buf: &mut Vec<u8>, val: u32) {
    buf.extend_from_slice(&val.to_le_bytes());
}

/// Write a little-endian i32 to a buffer.
pub(super) fn write_i32(buf: &mut Vec<u8>, val: i32) {
    buf.extend_from_slice(&val.to_le_bytes());
}

// A malformed frame must not expand without bound in either Rust or Python.
const MAX_DECOMPRESSED_BYTES: u64 = 100 * 1024 * 1024;

pub(crate) fn zstd_decompress(bytes: &[u8]) -> anyhow::Result<Vec<u8>> {
    use std::io::Read;
    anyhow::ensure!(!bytes.is_empty(), "Missing zstd frame");
    let decoder = zstd::stream::read::Decoder::new(bytes)?;
    let mut output = Vec::new();
    decoder
        .take(MAX_DECOMPRESSED_BYTES + 1)
        .read_to_end(&mut output)?;
    anyhow::ensure!(
        output.len() as u64 <= MAX_DECOMPRESSED_BYTES,
        "Decompressed payload exceeds 100 MiB"
    );
    Ok(output)
}

pub(super) fn record_encoding_error(error: impl Into<String>) {
    ENCODING_ERROR.with(|state| {
        state.borrow_mut().get_or_insert_with(|| error.into());
    });
}

#[inline]
pub(super) fn zigzag_decode_val(v: u32) -> i32 {
    ((v >> 1) as i32) ^ -((v & 1) as i32)
}

/// Decode canonical u32 LEB128 values; an expected count, when supplied, is exact.
pub(crate) fn decode_varints(bytes: &[u8], count: Option<usize>) -> anyhow::Result<Vec<u32>> {
    if let Some(count) = count {
        anyhow::ensure!(count <= bytes.len(), "Truncated varint payload");
    }
    let mut output = Vec::new();
    let mut index = 0;
    while index < bytes.len() {
        if let Some(count) = count {
            anyhow::ensure!(output.len() < count, "Trailing varint payload");
        }
        let mut value = 0u32;
        let mut shift = 0;
        loop {
            let byte = *bytes
                .get(index)
                .ok_or_else(|| anyhow::anyhow!("Truncated varint"))?;
            index += 1;
            anyhow::ensure!(
                shift < 32 && (shift != 28 || byte & 0xf0 == 0),
                "Invalid u32 varint"
            );
            value |= ((byte & 0x7f) as u32) << shift;
            if byte & 0x80 == 0 {
                anyhow::ensure!(shift == 0 || byte != 0, "Noncanonical varint");
                break;
            }
            shift += 7;
        }
        output.push(value);
    }
    if let Some(count) = count {
        anyhow::ensure!(output.len() == count, "Truncated varint payload");
    }
    Ok(output)
}

#[cfg(test)]
pub(super) fn varint_decode(bytes: &[u8], count: usize) -> anyhow::Result<Vec<u32>> {
    decode_varints(bytes, Some(count))
}

/// Shared signed-value decoding for base chunks and sparse zoom integers.
pub(crate) fn decode_integer_payload(
    bytes: &[u8],
    count: Option<usize>,
    delta: bool,
) -> anyhow::Result<Vec<i32>> {
    let values: Vec<i32> = decode_varints(bytes, count)?
        .into_iter()
        .map(zigzag_decode_val)
        .collect();
    if delta {
        undo_delta(&values)
    } else {
        Ok(values)
    }
}

pub(super) fn undo_delta(deltas: &[i32]) -> anyhow::Result<Vec<i32>> {
    let mut output = Vec::with_capacity(deltas.len());
    let mut accumulator = 0i64;
    for &delta in deltas {
        accumulator += i64::from(delta);
        output.push(i32::try_from(accumulator).map_err(|_| {
            anyhow::anyhow!("Delta accumulation exceeds signed 32-bit storage range")
        })?);
    }
    Ok(output)
}

pub(super) fn read_u32_le(bytes: &[u8], offset: usize) -> u32 {
    u32::from_le_bytes([
        bytes[offset],
        bytes[offset + 1],
        bytes[offset + 2],
        bytes[offset + 3],
    ])
}
