//! Dense per-position and windowed contig chunk encoding.

use super::*;

/// Encode a dense (per-position) feature as a compressed BLOB.
///
/// Dense features have a value at every position (e.g., coverage, MAPQ).
/// The array index IS the position, so no position column is needed.
///
/// # Arguments
/// * `values` - Per-position values (length = contig_length)
/// * `scale` - Scale factor applied to values
/// * `contig_length` - Length of the contig in base pairs
pub fn encode_dense_blob(values: &[i32], scale: ValueScale, contig_length: u32) -> EncodedBlob {
    let _ = take_encoding_error();
    if values.iter().all(|&v| v == 0) {
        return EncodedBlob {
            error: None,
            zoom: Vec::new(),
            chunks: Vec::new(),
        };
    }

    // === Base Resolution Chunks ===
    let num_chunks = (values.len() as u32).div_ceil(CHUNK_SIZE);
    let mut chunks = Vec::with_capacity(num_chunks as usize);
    for chunk_idx in 0..num_chunks {
        let start = (chunk_idx * CHUNK_SIZE) as usize;
        let end = ((chunk_idx + 1) * CHUNK_SIZE) as usize;
        let end = end.min(values.len());
        let chunk_values = &values[start..end];

        chunks.push(compress_varints(chunk_values.iter().copied(), true));
    }

    // === Zoom Levels ===
    let zoom_levels = compute_zoom_levels_dense(values, contig_length, ZOOM_BIN_SIZES);
    let zoom_bytes = encode_zoom_levels_dense(&zoom_levels);
    let zoom_blob = build_zoom_blob(
        scale,
        false,
        ZOOM_BIN_SIZES.len() as u8,
        contig_length,
        &zoom_bytes,
    );

    EncodedBlob {
        error: take_encoding_error(),
        zoom: zoom_blob,
        chunks,
    }
}

/// Adaptive smoothing for dense values before blob encoding.
///
/// Grows a run while `max(run) - min(run) <= r * min(|min(run)|, |max(run)|)`
/// (floor 1). When the next value would break the invariant the run is flushed
/// to its midpoint `(min + max) / 2`, producing long constant runs that
/// delta-encode to zeros. No-op when `variation_pct` <= 0.
pub fn smooth_dense_values(values: &mut [i32], variation_pct: f64) {
    if variation_pct <= 0.0 || values.is_empty() {
        return;
    }
    let ratio = variation_pct / 100.0;
    let mut run_start = 0usize;
    let mut run_min = values[0];
    let mut run_max = values[0];

    for i in 1..values.len() {
        let new_min = run_min.min(values[i]);
        let new_max = run_max.max(values[i]);
        let spread = (i64::from(new_max) - i64::from(new_min)) as f64;
        let base = (i64::from(new_min).abs().min(i64::from(new_max).abs()) as f64).max(1.0);

        if spread > ratio * base {
            let rep = ((i64::from(run_min) + i64::from(run_max)) / 2) as i32;
            for v in &mut values[run_start..i] {
                *v = rep;
            }
            run_start = i;
            run_min = values[i];
            run_max = values[i];
        } else {
            run_min = new_min;
            run_max = new_max;
        }
    }
    let rep = ((i64::from(run_min) + i64::from(run_max)) / 2) as i32;
    for v in &mut values[run_start..] {
        *v = rep;
    }
}

/// Encode a windowed contig feature (GC content, GC skew) as a compressed BLOB.
/// Uses only 10kbp zoom since these features are already windowed.
/// Repeat and BLAST contig features use encode_sparse_blob() directly (3 zoom levels).
///
/// `window_size` is the genomic window each value represents (e.g. 500 for GC content).
/// Zoom bins are computed in window-index space so indices align with the values array.
pub fn encode_contig_dense_blob(
    values: &[i32],
    scale: ValueScale,
    contig_length: u32,
    window_size: u32,
) -> EncodedBlob {
    let _ = take_encoding_error();
    // === Base Resolution Chunks ===
    let num_chunks = (values.len() as u32).div_ceil(CHUNK_SIZE);
    let mut chunks = Vec::with_capacity(num_chunks as usize);
    for chunk_idx in 0..num_chunks {
        let start = (chunk_idx * CHUNK_SIZE) as usize;
        let end = ((chunk_idx + 1) * CHUNK_SIZE) as usize;
        let end = end.min(values.len());
        let chunk_values = &values[start..end];

        chunks.push(compress_varints(chunk_values.iter().copied(), true));
    }

    // === Zoom Levels (only 10kbp for contig features) ===
    let scaled_bins: Vec<u32> = CONTIG_ZOOM_BIN_SIZES
        .iter()
        .map(|&bs| (bs / window_size).max(1))
        .collect();
    let zoom_levels = compute_zoom_levels_dense(values, values.len() as u32, &scaled_bins);
    let zoom_bytes = encode_zoom_levels_dense(&zoom_levels);
    let zoom_blob = build_zoom_blob(
        scale,
        false,
        CONTIG_ZOOM_BIN_SIZES.len() as u8,
        contig_length,
        &zoom_bytes,
    );

    EncodedBlob {
        error: take_encoding_error(),
        zoom: zoom_blob,
        chunks,
    }
}
