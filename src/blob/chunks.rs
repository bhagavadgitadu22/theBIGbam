//! Strict base-resolution chunk decoding shared by reconstruction and Python.

use super::{
    codec::decode_integer_payload, decode_sparse_metadata_block, read_u32_le, zstd_decompress,
    EventMeta, MetadataFlags, CHUNK_SIZE,
};

pub(crate) fn decode_dense_chunk(data: &[u8], count: Option<usize>) -> anyhow::Result<Vec<i32>> {
    if let Some(count) = count {
        anyhow::ensure!(
            count <= CHUNK_SIZE as usize,
            "Dense chunk count exceeds chunk size"
        );
    }
    let bytes = zstd_decompress(data)?;
    anyhow::ensure!(
        bytes.len() <= CHUNK_SIZE as usize * 5,
        "Dense integer payload exceeds chunk size"
    );
    let values = decode_integer_payload(&bytes, count, true)?;
    anyhow::ensure!(
        values.len() <= CHUNK_SIZE as usize,
        "Dense chunk exceeds chunk size"
    );
    Ok(values)
}

pub(crate) struct SparseChunk {
    pub(crate) positions: Vec<u32>,
    pub(crate) values: Vec<i32>,
    pub(crate) metadata: Vec<EventMeta>,
    pub(crate) flags: MetadataFlags,
    // Python converts validated metadata bytes to scaled NumPy columns without
    // decompressing the same frame again. Rust reconstruction uses parsed events.
    #[cfg(feature = "python")]
    pub(crate) metadata_bytes: Option<Vec<u8>>,
}

struct Frame<'a> {
    data: &'a [u8],
    offset: usize,
}
impl<'a> Frame<'a> {
    fn take(&mut self, length: usize) -> anyhow::Result<&'a [u8]> {
        let end = self
            .offset
            .checked_add(length)
            .ok_or_else(|| anyhow::anyhow!("Sparse frame length overflow"))?;
        let bytes = self
            .data
            .get(self.offset..end)
            .ok_or_else(|| anyhow::anyhow!("Truncated sparse frame"))?;
        self.offset = end;
        Ok(bytes)
    }
    fn u32(&mut self) -> anyhow::Result<u32> {
        Ok(read_u32_le(self.take(4)?, 0))
    }
    fn compressed(&mut self) -> anyhow::Result<Vec<u8>> {
        let length = self.u32()? as usize;
        zstd_decompress(self.take(length)?)
    }
    fn finish(&self) -> anyhow::Result<()> {
        anyhow::ensure!(
            self.offset == self.data.len(),
            "Trailing sparse chunk payload"
        );
        Ok(())
    }
}

/// Empty chunks are encoded as a zero u32 event count. Empty byte vectors in the
/// writer are omitted-row placeholders, handled by the reconstruction caller.
pub(crate) fn decode_sparse_chunk(
    data: &[u8],
    chunk_index: Option<u32>,
    contig_length: Option<u32>,
) -> anyhow::Result<SparseChunk> {
    let mut frame = Frame { data, offset: 0 };
    let count = frame.u32()? as usize;
    if count == 0 {
        frame.finish()?;
        return Ok(SparseChunk {
            positions: Vec::new(),
            values: Vec::new(),
            metadata: Vec::new(),
            flags: MetadataFlags::default(),
            #[cfg(feature = "python")]
            metadata_bytes: None,
        });
    }
    let positions = decode_integer_payload(&frame.compressed()?, Some(count), true)?;
    let positions: Vec<u32> = positions
        .into_iter()
        .map(|p| u32::try_from(p).map_err(|_| anyhow::anyhow!("Negative sparse position")))
        .collect::<anyhow::Result<_>>()?;
    validate_positions(&positions, chunk_index, contig_length)?;
    let values = decode_integer_payload(&frame.compressed()?, Some(count), false)?;
    let flag_byte = frame.take(1)?[0];
    anyhow::ensure!(flag_byte & !0x1f == 0, "Unknown sparse metadata flags");
    let flags = MetadataFlags::from_byte(flag_byte);
    let has_metadata =
        flags.has_stats || flags.has_sequence || flags.has_codons || flags.has_partner;
    let metadata_bytes = if has_metadata {
        Some(frame.compressed()?)
    } else {
        None
    };
    let metadata = if let Some(bytes) = &metadata_bytes {
        decode_sparse_metadata_block(bytes, &flags, count)?
    } else {
        vec![EventMeta::default(); count]
    };
    frame.finish()?;
    Ok(SparseChunk {
        positions,
        values,
        metadata,
        flags,
        #[cfg(feature = "python")]
        metadata_bytes,
    })
}

fn validate_positions(
    positions: &[u32],
    chunk_index: Option<u32>,
    length: Option<u32>,
) -> anyhow::Result<()> {
    anyhow::ensure!(
        positions.windows(2).all(|pair| pair[0] <= pair[1]),
        "Unsorted sparse positions"
    );
    if let Some(length) = length {
        anyhow::ensure!(
            positions.iter().all(|&p| p < length),
            "Sparse position outside reference"
        );
    }
    if let Some(index) = chunk_index {
        anyhow::ensure!(
            positions.iter().all(|&p| p / CHUNK_SIZE == index),
            "Sparse position outside chunk"
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests;
