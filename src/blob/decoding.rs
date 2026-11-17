//! Zoom headers and base-resolution chunk reconstruction.

use super::*;

/// Read header metadata out of a standalone zoom blob (TBZ format — see
/// `build_zoom_blob`): returns (scale, sparse, contig_length).
pub fn decode_zoom_blob_header(bytes: &[u8]) -> Option<(ValueScale, bool, u32)> {
    if bytes.len() < 16 || &bytes[0..4] != ZOOM_MAGIC {
        return None;
    }
    let scale = ValueScale::from_code(bytes[4]);
    let sparse = (bytes[5] & 0x01) != 0;
    let contig_length = read_u32_le(bytes, 8);
    Some((scale, sparse, contig_length))
}

/// Reassemble a dense per-position array from `Feature_blob_chunk` /
/// `Contig_blob_chunk` rows. Chunks must be passed in `Chunk_idx` order.
/// Missing chunks (sparse tail) are filled with zeros.
pub fn decode_dense_from_chunks(
    chunks: &[(i32, Vec<u8>)],
    total_values: u32,
) -> anyhow::Result<Vec<i32>> {
    let mut out = vec![0i32; total_values as usize];
    let mut previous = None;
    for (chunk_idx, data) in chunks {
        let index =
            u32::try_from(*chunk_idx).map_err(|_| anyhow::anyhow!("Negative dense chunk index"))?;
        anyhow::ensure!(
            previous.map_or(true, |last| index > last),
            "Dense chunks must have unique increasing indices"
        );
        previous = Some(index);
        let start = u64::from(index) * u64::from(CHUNK_SIZE);
        anyhow::ensure!(
            start < u64::from(total_values),
            "Dense chunk outside reference"
        );
        let expected = (u64::from(total_values) - start).min(u64::from(CHUNK_SIZE)) as usize;
        let values = super::chunks::decode_dense_chunk(data, Some(expected))?;
        let start = start as usize;
        out[start..start + expected].copy_from_slice(&values);
    }
    Ok(out)
}

/// Reassemble sparse events from chunks. Returns positions, values, per-event
/// metadata (empty `EventMeta` values if the chunk carried no metadata), and
/// the union of metadata flags observed across chunks.
pub fn decode_sparse_from_chunks(
    chunks: &[(i32, Vec<u8>)],
) -> anyhow::Result<(Vec<u32>, Vec<i32>, Vec<EventMeta>, MetadataFlags)> {
    decode_sparse_from_chunks_bounded(chunks, None)
}

/// As above, with an optional reference length for final-chunk bounds checking.
pub fn decode_sparse_from_chunks_bounded(
    chunks: &[(i32, Vec<u8>)],
    contig_length: Option<u32>,
) -> anyhow::Result<(Vec<u32>, Vec<i32>, Vec<EventMeta>, MetadataFlags)> {
    let mut all_pos = Vec::new();
    let mut all_val = Vec::new();
    let mut all_meta = Vec::new();
    let mut union_flags = MetadataFlags {
        sparse: true,
        ..Default::default()
    };
    let mut previous = None;
    for (chunk_idx, data) in chunks {
        let index = u32::try_from(*chunk_idx)
            .map_err(|_| anyhow::anyhow!("Negative sparse chunk index"))?;
        anyhow::ensure!(
            previous.map_or(true, |last| index > last),
            "Sparse chunks must have unique increasing indices"
        );
        previous = Some(index);
        if let Some(length) = contig_length {
            anyhow::ensure!(
                u64::from(index) * u64::from(CHUNK_SIZE) < u64::from(length),
                "Sparse chunk outside reference"
            );
        }
        if data.is_empty() {
            continue;
        } // In-memory omitted-row placeholder.
        let chunk = super::chunks::decode_sparse_chunk(data, Some(index), contig_length)?;
        union_flags.has_stats |= chunk.flags.has_stats;
        union_flags.has_sequence |= chunk.flags.has_sequence;
        union_flags.has_codons |= chunk.flags.has_codons;
        union_flags.has_partner |= chunk.flags.has_partner;
        all_pos.extend(chunk.positions);
        all_val.extend(chunk.values);
        all_meta.extend(chunk.metadata);
    }
    Ok((all_pos, all_val, all_meta, union_flags))
}
