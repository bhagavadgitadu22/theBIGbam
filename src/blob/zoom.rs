//! Zoom-level calculation, serialization, and standalone header construction.

use super::*;

/// Compute zoom levels for dense (per-position) data.
/// Stores only the mean value per bin.
pub(super) fn compute_zoom_levels_dense(
    values: &[i32],
    contig_length: u32,
    bin_sizes: &[u32],
) -> Vec<Vec<ZoomBinDense>> {
    let mut all_levels = Vec::with_capacity(bin_sizes.len());

    for &bin_size in bin_sizes {
        let num_bins = contig_length.div_ceil(bin_size);
        let mut bins = Vec::with_capacity(num_bins as usize);

        for bin_idx in 0..num_bins {
            let start = (bin_idx * bin_size) as usize;
            let end = ((bin_idx + 1) * bin_size) as usize;
            let end = end.min(values.len());

            if start >= values.len() {
                bins.push(ZoomBinDense { mean: 0 });
                continue;
            }

            let slice = &values[start..end];
            let count = slice.len() as i64;
            let sum: i64 = slice.iter().map(|&v| v as i64).sum();
            let mean = if count > 0 { (sum / count) as i32 } else { 0 };

            bins.push(ZoomBinDense { mean });
        }

        all_levels.push(bins);
    }

    all_levels
}

/// Compute zoom levels for sparse (event) data.
/// Stores only the max value per bin (0 if no events in bin).
pub(super) fn compute_zoom_levels_sparse(
    positions: &[u32],
    values: &[i32],
    contig_length: u32,
    bin_sizes: &[u32],
) -> Vec<Vec<ZoomBinSparse>> {
    let mut all_levels = Vec::with_capacity(bin_sizes.len());

    for &bin_size in bin_sizes {
        let num_bins = contig_length.div_ceil(bin_size);
        let mut bins: Vec<ZoomBinSparse> = (0..num_bins)
            .map(|_| ZoomBinSparse { max_value: 0 })
            .collect();

        for (&pos, &val) in positions.iter().zip(values.iter()) {
            let bin_idx = (pos / bin_size) as usize;
            if bin_idx < bins.len() {
                bins[bin_idx].max_value = bins[bin_idx].max_value.max(val);
            }
        }

        all_levels.push(bins);
    }

    all_levels
}

/// Encode dense zoom levels to bytes.
/// Each bin stores only the mean value (i32).
pub(super) fn encode_zoom_levels_dense(levels: &[Vec<ZoomBinDense>]) -> Vec<u8> {
    let mut buf = Vec::new();

    for level in levels {
        let mut level_buf = Vec::new();
        for bin in level {
            write_i32(&mut level_buf, bin.mean);
        }
        let compressed = zstd_compress(&level_buf);
        write_u32(&mut buf, compressed.len() as u32);
        buf.extend_from_slice(&compressed);
    }

    buf
}

/// Encode sparse zoom levels to bytes.
/// Only nonzero bins are stored as (bin_index, max_value) pairs using the same
/// encoding pipeline as sparse base data: delta+zigzag+varint for indices,
/// zigzag+varint for values, then zstd compression.
pub(super) fn encode_zoom_levels_sparse(levels: &[Vec<ZoomBinSparse>]) -> Vec<u8> {
    let mut buf = Vec::new();

    for level in levels {
        // Collect nonzero bins
        let mut indices: Vec<u32> = Vec::new();
        let mut values: Vec<i32> = Vec::new();
        for (i, bin) in level.iter().enumerate() {
            if bin.max_value != 0 {
                indices.push(i as u32);
                values.push(bin.max_value);
            }
        }

        let mut level_buf = Vec::new();
        // Write nonzero count
        write_u32(&mut level_buf, indices.len() as u32);

        if !indices.is_empty() {
            // Bin indices: delta + zigzag + varint
            let idx_deltas = delta_encode(&indices.iter().map(|&i| i as i32).collect::<Vec<_>>());
            let idx_zigzagged: Vec<u32> =
                idx_deltas.iter().map(|&d| zigzag_encode_val(d)).collect();
            let idx_varint = varint_encode(&idx_zigzagged);
            write_u32(&mut level_buf, idx_varint.len() as u32);
            level_buf.extend_from_slice(&idx_varint);

            // Max values: zigzag + varint (no delta)
            let val_zigzagged: Vec<u32> = values.iter().map(|&v| zigzag_encode_val(v)).collect();
            let val_varint = varint_encode(&val_zigzagged);
            write_u32(&mut level_buf, val_varint.len() as u32);
            level_buf.extend_from_slice(&val_varint);
        }

        let compressed = zstd_compress(&level_buf);
        write_u32(&mut buf, compressed.len() as u32);
        buf.extend_from_slice(&compressed);
    }

    buf
}

/// Build a standalone zoom BLOB that can be fetched independently of base-resolution data.
///
/// Format: ZOOM_MAGIC (4) + scale_code (1) + flags (1) + num_zoom_levels (1) + reserved (1)
///       + contig_length (4) + reserved (4) = 16-byte header + zoom level data
pub(super) fn build_zoom_blob(
    scale: ValueScale,
    sparse: bool,
    num_zoom_levels: u8,
    contig_length: u32,
    zoom_bytes: &[u8],
) -> Vec<u8> {
    let mut buf = Vec::with_capacity(16 + zoom_bytes.len());
    buf.extend_from_slice(ZOOM_MAGIC); // [0..4] magic
    buf.push(scale as u8); // [4] scale_code
    let flags: u8 = if sparse { 0x01 } else { 0x00 };
    buf.push(flags); // [5] flags (sparse bit)
    buf.push(num_zoom_levels); // [6] num_zoom_levels
    buf.push(0); // [7] reserved
    write_u32(&mut buf, contig_length); // [8..12] contig_length
    write_u32(&mut buf, 0); // [12..16] reserved
    buf.extend_from_slice(zoom_bytes); // zoom level data
    buf
}
