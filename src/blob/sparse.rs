//! Sparse event and interval chunk encoding.

use super::*;

/// Inclusive repeat intervals in zero-based contig coordinates.
pub struct SparseInterval {
    pub start: u32,
    pub end: u32,
    pub value: i32,
    pub partner_start: Option<i32>,
    pub partner_end: Option<i32>,
}

/// Encode a sparse (event-based) feature as a compressed BLOB.
///
/// Sparse features have values only at certain positions (e.g., mismatches, clippings).
/// Positions are stored explicitly using delta + varint encoding.
///
/// # Arguments
/// * `positions` - Sorted 0-indexed positions within the reference, at most i32::MAX
/// * `values` - Event values (parallel to positions)
/// * `metadata` - Optional per-event metadata
/// * `flags` - Which metadata fields are present
/// * `scale` - Scale factor applied to values
/// * `contig_length` - Length of the contig in base pairs
pub fn encode_sparse_blob(
    positions: &[u32],
    values: &[i32],
    metadata: Option<&[EventMeta]>,
    flags: MetadataFlags,
    scale: ValueScale,
    contig_length: u32,
) -> EncodedBlob {
    encode_sparse_blob_with_levels(
        positions,
        values,
        metadata,
        flags,
        scale,
        contig_length,
        None,
    )
}

pub(super) fn encode_sparse_blob_with_levels(
    positions: &[u32],
    values: &[i32],
    metadata: Option<&[EventMeta]>,
    flags: MetadataFlags,
    scale: ValueScale,
    contig_length: u32,
    levels: Option<Vec<Vec<ZoomBinSparse>>>,
) -> EncodedBlob {
    let _ = take_encoding_error();
    let invalid = positions.len() != values.len()
        || metadata.map_or(false, |entries| entries.len() != positions.len())
        || positions.windows(2).any(|pair| pair[0] > pair[1])
        || positions
            .iter()
            .any(|&p| p >= contig_length || p > i32::MAX as u32);
    if invalid {
        return EncodedBlob {
            error: Some("Invalid sparse input: lengths must match and positions must be sorted, within the reference and signed 32-bit range".into()),
            zoom: Vec::new(), chunks: Vec::new(),
        };
    }

    if positions.is_empty() {
        return EncodedBlob {
            error: None,
            zoom: Vec::new(),
            chunks: Vec::new(),
        };
    }

    // === Zoom Levels ===
    let zoom_levels = levels.unwrap_or_else(|| {
        compute_zoom_levels_sparse(positions, values, contig_length, ZOOM_BIN_SIZES)
    });
    let zoom_bytes = encode_zoom_levels_sparse(&zoom_levels);
    let zoom_blob = build_zoom_blob(
        scale,
        true,
        ZOOM_BIN_SIZES.len() as u8,
        contig_length,
        &zoom_bytes,
    );

    // === Build sparse chunks: group events by CHUNK_SIZE bp position ranges ===
    let has_meta = metadata.is_some()
        && metadata.unwrap().len() == positions.len()
        && (flags.has_stats || flags.has_sequence || flags.has_codons || flags.has_partner);
    let num_chunks = contig_length.div_ceil(CHUNK_SIZE);
    let mut chunks = Vec::with_capacity(num_chunks as usize);
    for chunk_idx in 0..num_chunks {
        let range_start = chunk_idx * CHUNK_SIZE;
        let range_end = range_start.saturating_add(CHUNK_SIZE);
        let lo = positions.partition_point(|&p| p < range_start);
        let hi = positions.partition_point(|&p| p < range_end);
        if lo >= hi {
            chunks.push(Vec::new());
            continue;
        }
        let chunk_pos = &positions[lo..hi];
        let chunk_vals = &values[lo..hi];
        let n_events = (hi - lo) as u32;

        let mut cb = Vec::new();
        write_u32(&mut cb, n_events);
        let p_compressed = compress_varints(chunk_pos.iter().map(|&p| p as i32), true);
        write_u32(&mut cb, p_compressed.len() as u32);
        cb.extend_from_slice(&p_compressed);
        let v_compressed = compress_varints(chunk_vals.iter().copied(), false);
        write_u32(&mut cb, v_compressed.len() as u32);
        cb.extend_from_slice(&v_compressed);
        if has_meta {
            let chunk_meta = &metadata.unwrap()[lo..hi];
            let meta_bytes = encode_sparse_metadata(chunk_meta, &flags);
            let meta_compressed = zstd_compress(&meta_bytes);
            cb.push(flags.to_byte());
            write_u32(&mut cb, meta_compressed.len() as u32);
            cb.extend_from_slice(&meta_compressed);
        } else {
            cb.push(0u8);
        }
        chunks.push(cb);
    }

    EncodedBlob {
        error: take_encoding_error(),
        zoom: zoom_blob,
        chunks,
    }
}

/// Encode intervals with explicit gap anchors and a plateau in every crossed chunk.
/// Zoom maxima cover all overlapping bins, without expanding to per-base arrays.
pub fn encode_sparse_intervals(
    intervals: &[SparseInterval],
    flags: MetadataFlags,
    scale: ValueScale,
    contig_length: u32,
) -> EncodedBlob {
    let mut events: Vec<(u32, i32, EventMeta)> = Vec::new();
    for interval in intervals {
        let (start, end) = (
            interval.start,
            interval.end.min(contig_length.saturating_sub(1)),
        );
        if start > end || start >= contig_length {
            continue;
        }
        if start > 0 {
            events.push((start - 1, 0, EventMeta::default()));
        }
        for chunk in start / CHUNK_SIZE..=end / CHUNK_SIZE {
            let lo = start.max(chunk * CHUNK_SIZE);
            let hi = end.min((chunk + 1) * CHUNK_SIZE - 1);
            events.push((
                lo,
                interval.value,
                EventMeta {
                    partner: interval.partner_start,
                    ..Default::default()
                },
            ));
            events.push((
                hi,
                interval.value,
                EventMeta {
                    partner: interval.partner_end,
                    ..Default::default()
                },
            ));
        }
        if end + 1 < contig_length {
            events.push((end + 1, 0, EventMeta::default()));
        }
    }
    events.sort_by_key(|event| event.0);
    // Adjacent intervals supersede each other's zero anchors. Preserve paired
    // metadata at single-base intervals, which legitimately have equal endpoints.
    let mut positions = Vec::new();
    let mut values = Vec::new();
    let mut metadata = Vec::new();
    let mut index = 0;
    while index < events.len() {
        let mut end = index + 1;
        while end < events.len() && events[end].0 == events[index].0 {
            end += 1;
        }
        let nonzero = events[index..end].iter().any(|event| event.1 != 0);
        if nonzero {
            for event in &events[index..end] {
                if event.1 != 0 {
                    positions.push(event.0);
                    values.push(event.1);
                    metadata.push(event.2.clone());
                }
            }
        } else {
            positions.push(events[index].0);
            values.push(0);
            metadata.push(EventMeta::default());
        }
        index = end;
    }
    let mut levels = Vec::new();
    for &size in ZOOM_BIN_SIZES {
        let mut bins = vec![ZoomBinSparse { max_value: 0 }; contig_length.div_ceil(size) as usize];
        for interval in intervals {
            if interval.start > interval.end || interval.start >= contig_length {
                continue;
            }
            let end = interval.end.min(contig_length - 1);
            for bin in &mut bins[(interval.start / size) as usize..=(end / size) as usize] {
                bin.max_value = bin.max_value.max(interval.value);
            }
        }
        levels.push(bins);
    }
    encode_sparse_blob_with_levels(
        &positions,
        &values,
        Some(&metadata),
        flags,
        scale,
        contig_length,
        Some(levels),
    )
}
