//! Compressed BLOB encoding for genomic feature data.
//!
//! BigWig-inspired encoding that produces two outputs per feature/contig/sample:
//! - **Zoom blob**: standalone summary at 100/1000/10000bp bins (→ Feature_blob table)
//! - **Chunks**: base-resolution data split into 65,536bp pieces (→ Feature_blob_chunk table)
//!
//! Compression: delta + zigzag + varint + zstd for dense; sparse uses position + value pairs.
//!
//! Format types/constants stay here. `codec` owns transforms and worker-local
//! scratch/error state; `zoom` owns summaries; `dense` and `sparse` write chunks.
//! `metadata` preserves column order and sentinels; `decoding` reconstructs chunks.
//! `vocabulary` owns stable IDs. These children share one byte-format contract.

// ============================================================================
// Constants
// ============================================================================

/// Positions per chunk for large genomes
pub const CHUNK_SIZE: u32 = 65536;

/// Zoom level bin sizes (100bp, 1000bp, 10000bp)
pub const ZOOM_BIN_SIZES: &[u32] = &[100, 1000, 10000];

/// Zoom level bin sizes for windowed contig features (GC content, GC skew only).
/// Only 10kbp zoom — these features are already windowed (500bp / 1000bp),
/// so finer bins would not add resolution.
/// Repeat and BLAST features use ZOOM_BIN_SIZES via encode_sparse_blob().
pub const CONTIG_ZOOM_BIN_SIZES: &[u32] = &[10000];

/// Zstd compression level (3 = good balance of speed and compression)
const ZSTD_LEVEL: i32 = 3;

/// Magic bytes for standalone zoom BLOB
const ZOOM_MAGIC: &[u8; 4] = b"TBZ\x01";

// ============================================================================
// Types
// ============================================================================

/// Result of encoding a feature BLOB: the full data blob and a lightweight zoom-only blob.
/// The zoom blob can be fetched independently for large-window views, avoiding the cost
/// of transferring the full base-resolution data from the database.
pub struct EncodedBlob {
    /// Encoding failures are propagated before any payload can be persisted.
    pub error: Option<String>,
    /// Standalone zoom-only BLOB (small header + zoom levels only)
    pub zoom: Vec<u8>,
    /// Individual base-resolution chunks (one per CHUNK_SIZE bp region).
    /// Each entry is the raw zstd-compressed chunk data, stored as separate DB rows
    /// so Python can fetch only the 1-2 chunks overlapping a zoomed-in view.
    /// Empty sparse regions have placeholder entries; writers omit those rows
    /// while preserving the original indices of chunks containing events.
    pub chunks: Vec<Vec<u8>>,
}

impl EncodedBlob {
    pub(crate) fn ensure_valid(&self) -> anyhow::Result<()> {
        if let Some(error) = &self.error {
            anyhow::bail!("Feature blob encoding failed: {error}");
        }
        Ok(())
    }

    /// Sparse events carry absolute positions; absent chunks need no database row.
    /// Dense readers require every chunk, including all-zero regions.
    pub(crate) fn should_store_chunk(&self, chunk: &[u8]) -> bool {
        self.zoom.get(5).map_or(true, |flags| flags & 1 == 0)
            || (!chunk.is_empty()
                && (chunk.len() < 4 || u32::from_le_bytes(chunk[..4].try_into().unwrap()) != 0))
    }
}

// ValueScale is defined in types.rs (single source of truth) and re-exported here for convenience.
pub use crate::types::ValueScale;

/// Flags indicating what metadata is present in a sparse BLOB.
#[derive(Clone, Copy, Debug, Default)]
pub struct MetadataFlags {
    /// BLOB contains sparse (event) data rather than dense per-position data
    pub sparse: bool,
    /// BLOB contains mean/median/std statistics per event
    pub has_stats: bool,
    /// BLOB contains sequence data per event
    pub has_sequence: bool,
    /// BLOB contains codon change data per event
    pub has_codons: bool,
    /// BLOB contains partner contig_id per event (used by hit_identity_within_mag)
    pub has_partner: bool,
}

impl MetadataFlags {
    pub(crate) fn to_byte(&self) -> u8 {
        let mut flags = 0u8;
        if self.sparse {
            flags |= 0x01;
        }
        if self.has_stats {
            flags |= 0x02;
        }
        if self.has_sequence {
            flags |= 0x04;
        }
        if self.has_codons {
            flags |= 0x08;
        }
        if self.has_partner {
            flags |= 0x10;
        }
        flags
    }

    fn from_byte(b: u8) -> Self {
        Self {
            sparse: b & 0x01 != 0,
            has_stats: b & 0x02 != 0,
            has_sequence: b & 0x04 != 0,
            has_codons: b & 0x08 != 0,
            has_partner: b & 0x10 != 0,
        }
    }
}

/// Per-event metadata for sparse features.
#[derive(Clone, Debug, Default)]
pub struct EventMeta {
    /// Mean of event lengths (e.g., clip lengths) — scaled ×100
    pub mean: Option<i32>,
    /// Median of event lengths — scaled ×100
    pub median: Option<i32>,
    /// Standard deviation of event lengths — scaled ×100
    pub std: Option<i32>,
    /// Dominant sequence at this position (e.g., "A" for mismatch, "ACGT" for insertion)
    pub sequence: Option<Vec<u8>>,
    /// Prevalence of the dominant sequence (percentage × 10, e.g., 853 = 85.3%)
    pub prevalence: Option<i16>,
    /// Codon category: 0=Synonymous, 1=Non-synonymous, 2=Intergenic
    pub codon_category: Option<u8>,
    /// Codon ID: 0-63 index into standard 64-codon table (255=none)
    pub codon_id: Option<u8>,
    /// Amino acid ID: 0-20 index into amino acid list (255=none)
    pub aa_id: Option<u8>,
    /// Partner contig_id (used by hit_identity_within_mag; -1 = none)
    pub partner: Option<i32>,
}

/// Dense zoom level bin - stores only mean value.
#[derive(Clone, Debug)]
struct ZoomBinDense {
    mean: i32,
}

/// Sparse zoom level bin - stores only max value.
#[derive(Clone, Debug)]
struct ZoomBinSparse {
    max_value: i32,
}

/// Chunk size in base pairs (same as the encoding chunk size).
pub const BLOB_CHUNK_SIZE: u32 = CHUNK_SIZE;

mod codec;
use codec::{
    compress_varints, delta_encode, read_u32_le, take_encoding_error,
    varint_encode, write_i32, write_u32, zigzag_encode_val, zstd_compress,
    zstd_decompress,
};
#[cfg(test)]
use codec::{varint_decode, zigzag_decode_val};
mod zoom;
use zoom::{
    build_zoom_blob, compute_zoom_levels_dense, compute_zoom_levels_sparse,
    encode_zoom_levels_dense, encode_zoom_levels_sparse,
};
mod dense;
pub use dense::{encode_contig_dense_blob, encode_dense_blob, smooth_dense_values};
mod sparse;
pub use sparse::{encode_sparse_blob, encode_sparse_intervals, SparseInterval};
mod metadata;
use metadata::{decode_sparse_metadata_block, encode_sparse_metadata};
mod chunks;
#[cfg(feature = "python")]
pub(crate) use chunks::{decode_dense_chunk, decode_sparse_chunk};
#[cfg(feature = "python")]
pub(crate) use codec::{decode_integer_payload, zstd_decompress as decompress_frame};
mod decoding;
pub use decoding::{decode_dense_from_chunks, decode_sparse_from_chunks, decode_sparse_from_chunks_bounded, decode_zoom_blob_header};
mod vocabulary;
pub use vocabulary::{
    aa_to_id, codon_category_to_id, codon_to_id, feature_id, AMINO_ACID_TABLE, CODON_TABLE,
};

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fused_encoding_preserves_legacy_varint_bytes() {
        for values in [
            vec![],
            vec![0],
            vec![127, 128, -129, 65_535, -32_768, 0],
            (0..100_000).map(|i| (i % 1000) - 500).collect(),
        ] {
            for delta in [true, false] {
                let signed = if delta {
                    delta_encode(&values)
                } else {
                    values.clone()
                };
                let expected = varint_encode(
                    &signed
                        .iter()
                        .map(|&v| zigzag_encode_val(v))
                        .collect::<Vec<_>>(),
                );
                let compressed = compress_varints(values.iter().copied(), delta);
                assert_eq!(zstd::decode_all(compressed.as_slice()).unwrap(), expected);
            }
        }
    }

    #[test]
    fn reused_compressor_produces_independent_frames() {
        for data in [
            vec![1u8; 100_000],
            vec![],
            vec![7],
            vec![9; 65536],
            vec![1; 100_000],
        ] {
            let compressed = zstd_compress(&data);
            assert_eq!(zstd::decode_all(compressed.as_slice()).unwrap(), data);
        }
    }

    #[test]
    fn test_delta_encode() {
        let values = vec![10, 12, 15, 13, 20];
        let deltas = delta_encode(&values);
        assert_eq!(deltas, vec![10, 2, 3, -2, 7]);
    }

    #[test]
    fn test_zigzag_encode() {
        assert_eq!(zigzag_encode_val(0), 0);
        assert_eq!(zigzag_encode_val(-1), 1);
        assert_eq!(zigzag_encode_val(1), 2);
        assert_eq!(zigzag_encode_val(-2), 3);
        assert_eq!(zigzag_encode_val(2), 4);
    }

    #[test]
    fn test_varint_encode() {
        let values = vec![0, 1, 127, 128, 300];
        let encoded = varint_encode(&values);
        // 0 → [0x00], 1 → [0x01], 127 → [0x7F], 128 → [0x80, 0x01], 300 → [0xAC, 0x02]
        assert_eq!(encoded, vec![0x00, 0x01, 0x7F, 0x80, 0x01, 0xAC, 0x02]);
    }

    #[test]
    fn test_dense_blob_zoom_header() {
        let values = vec![100, 102, 98, 200, 95];
        let encoded = encode_dense_blob(&values, ValueScale::Raw, 5);
        let zoom = &encoded.zoom;

        assert_eq!(&zoom[0..4], ZOOM_MAGIC);
        assert_eq!(zoom[4], 0); // Raw scale
        assert_eq!(zoom[5], 0); // dense (not sparse)
        assert_eq!(zoom[6], ZOOM_BIN_SIZES.len() as u8);
        assert_eq!(
            u32::from_le_bytes([zoom[8], zoom[9], zoom[10], zoom[11]]),
            5
        );
        assert!(!encoded.chunks.is_empty());
    }

    #[test]
    fn test_sparse_blob_zoom_header() {
        let positions = vec![10, 50, 100];
        let values = vec![5, 3, 8];
        let flags = MetadataFlags {
            sparse: true,
            ..Default::default()
        };
        let encoded =
            encode_sparse_blob(&positions, &values, None, flags, ValueScale::Times1000, 200);
        let zoom = &encoded.zoom;

        assert_eq!(&zoom[0..4], ZOOM_MAGIC);
        assert_eq!(zoom[5] & 0x01, 1); // sparse flag
        assert_eq!(zoom[4], 2); // Times1000 scale
    }

    #[test]
    fn test_feature_id_mapping() {
        assert!(feature_id("primary_reads").is_some());
        assert!(feature_id("mismatches").is_some());
        assert!(feature_id("nonexistent_feature").is_none());
    }

    #[test]
    fn test_codon_encoding() {
        assert_eq!(codon_to_id("ATG"), 14);
        assert_eq!(codon_to_id("TAA"), 48);
        assert_eq!(codon_to_id("XYZ"), 255);
        assert_eq!(codon_category_to_id("Synonymous"), 0);
        assert_eq!(codon_category_to_id("Non-synonymous"), 1);
        assert_eq!(codon_category_to_id("Intergenic"), 2);
    }

    #[test]
    fn test_encode_dense_blob_small() {
        // Small genome — should produce exactly 1 chunk
        let values: Vec<i32> = (0..1000).collect();
        let blob = encode_dense_blob(&values, ValueScale::Raw, 1000);

        // Verify chunk count
        assert_eq!(blob.chunks.len(), 1);
        let chunks = blob
            .chunks
            .into_iter()
            .enumerate()
            .map(|(i, data)| (i as i32, data))
            .collect::<Vec<_>>();
        assert_eq!(decode_dense_from_chunks(&chunks, 1000).unwrap(), values);
    }

    #[test]
    fn test_encode_dense_blob_large() {
        // Large genome — should produce multiple chunks
        let values: Vec<i32> = (0..100_000).collect();
        let blob = encode_dense_blob(&values, ValueScale::Raw, 100_000);

        assert_eq!(blob.chunks.len(), 2); // 100000 / 65536 = 2 chunks
    }

    #[test]
    fn test_smooth_dense_noop_at_zero() {
        let mut vals = vec![100, 102, 98, 200, 95];
        let original = vals.clone();
        smooth_dense_values(&mut vals, 0.0);
        assert_eq!(vals, original);
    }

    #[test]
    fn test_smooth_dense_collapses_similar() {
        let mut vals = vec![100, 101, 99, 102, 98, 200, 195, 205];
        smooth_dense_values(&mut vals, 5.0); // 5% tolerance
                                             // 100 ± 5 → 101,99,102,98 all within 5 of 100 → collapsed
        assert_eq!(vals[0], 100);
        assert_eq!(vals[1], 100);
        assert_eq!(vals[2], 100);
        assert_eq!(vals[3], 100);
        assert_eq!(vals[4], 100);
        // [200,195] fits; adding 205 makes spread 10 > 5% of 195.
        assert_eq!(vals[5], 197);
        assert_eq!(vals[6], 197);
        assert_eq!(vals[7], 205);
    }

    #[test]
    fn test_smooth_dense_near_zero() {
        let mut vals = vec![0, 1, 0, 1, 0, 5, 0];
        smooth_dense_values(&mut vals, 10.0);
        // The implemented threshold is ratio * max(min_abs, 1) = 0.1.
        assert_eq!(vals, vec![0, 1, 0, 1, 0, 5, 0]);
    }

    #[test]
    fn test_sparse_with_metadata() {
        let positions = vec![10, 20, 30];
        let values = vec![5, 3, 8];
        let metadata = vec![
            EventMeta {
                mean: Some(100),
                median: Some(95),
                std: Some(10),
                sequence: Some(b"A".to_vec()),
                prevalence: Some(850),
                codon_category: Some(1),
                codon_id: Some(14),
                aa_id: Some(17),
                ..Default::default()
            },
            EventMeta {
                mean: Some(200),
                median: Some(190),
                std: Some(20),
                sequence: Some(b"ACGT".to_vec()),
                prevalence: Some(600),
                codon_category: Some(0),
                codon_id: Some(6),
                aa_id: Some(16),
                ..Default::default()
            },
            EventMeta {
                mean: Some(50),
                median: Some(48),
                std: Some(5),
                sequence: None,
                prevalence: None,
                codon_category: Some(2),
                codon_id: Some(255),
                aa_id: Some(255),
                ..Default::default()
            },
        ];
        let flags = MetadataFlags {
            sparse: true,
            has_stats: true,
            has_sequence: true,
            has_codons: true,
            has_partner: false,
        };
        let blob = encode_sparse_blob(
            &positions,
            &values,
            Some(&metadata),
            flags,
            ValueScale::Times1000,
            100,
        );

        let chunks = blob
            .chunks
            .into_iter()
            .enumerate()
            .map(|(i, data)| (i as i32, data))
            .collect::<Vec<_>>();
        let (decoded_pos, decoded_values, decoded_meta, decoded_flags) =
            decode_sparse_from_chunks(&chunks).unwrap();
        assert_eq!(decoded_pos, positions);
        assert_eq!(decoded_values, values);
        assert!(decoded_flags.has_stats && decoded_flags.has_sequence && decoded_flags.has_codons);
        assert_eq!(decoded_meta.len(), metadata.len());
        for (actual, expected) in decoded_meta.iter().zip(&metadata) {
            assert_eq!(actual.mean, expected.mean);
            assert_eq!(actual.median, expected.median);
            assert_eq!(actual.std, expected.std);
            assert_eq!(actual.sequence, expected.sequence);
            assert_eq!(actual.prevalence, Some(expected.prevalence.unwrap_or(0)));
            assert_eq!(actual.codon_category, expected.codon_category);
            // The wire format reserves 255 for missing IDs.
            assert_eq!(actual.codon_id, expected.codon_id.filter(|&id| id != 255));
            assert_eq!(actual.aa_id, expected.aa_id.filter(|&id| id != 255));
        }
    }
}

#[cfg(test)]
mod chunk_storage_tests {
    use super::*;
    #[test]
    fn empty_sparse_chunks_are_optional_but_dense_chunks_are_required() {
        let sparse = encode_sparse_blob(
            &[1, 2 * CHUNK_SIZE + 1],
            &[2, 3],
            None,
            MetadataFlags::default(),
            ValueScale::Times1000,
            3 * CHUNK_SIZE,
        );
        let kept = sparse
            .chunks
            .iter()
            .enumerate()
            .filter(|(_, c)| sparse.should_store_chunk(c))
            .map(|(i, c)| (i as i32, c.clone()))
            .collect::<Vec<_>>();
        assert_eq!(kept.iter().map(|(i, _)| *i).collect::<Vec<_>>(), vec![0, 2]);
        assert_eq!(
            decode_sparse_from_chunks(&kept).unwrap().0,
            vec![1, 2 * CHUNK_SIZE + 1]
        );
        let mut values = vec![0; (3 * CHUNK_SIZE) as usize];
        values[0] = 1;
        let dense = encode_dense_blob(&values, ValueScale::Times1000, 3 * CHUNK_SIZE);
        assert_eq!(dense.chunks.len(), 3);
        assert!(dense.chunks.iter().all(|c| dense.should_store_chunk(c)));
    }
}

#[cfg(test)]
mod invalid_frame_tests {
    use super::*;
    #[test]
    fn invalid_zstd_and_truncated_chunks_are_errors() {
        assert!(decode_dense_from_chunks(&[(0, b"not-zstd".to_vec())], 10).is_err());
        assert!(decode_sparse_from_chunks(&[(0, vec![1, 0])]).is_err());
        let blob = encode_sparse_blob(
            &[1],
            &[2],
            None,
            MetadataFlags::default(),
            ValueScale::Raw,
            100,
        );
        let mut data = blob.chunks[0].clone();
        data.truncate(5);
        assert!(decode_sparse_from_chunks(&[(0, data)]).is_err());
        assert!(varint_decode(&[0x80], 1).is_err());
    }
    #[test]
    fn repeat_intervals_fill_zoom_bins_and_middle_chunks() {
        let encoded = encode_sparse_intervals(
            &[SparseInterval {
                start: 10,
                end: 300000,
                value: 8849,
                partner_start: Some(400000),
                partner_end: Some(699990),
            }],
            MetadataFlags {
                sparse: true,
                has_partner: true,
                ..Default::default()
            },
            ValueScale::Times100,
            800000,
        );
        encoded.ensure_valid().unwrap();
        let (positions, values, metadata, _) =
            decode_sparse_from_chunks(&[(1, encoded.chunks[1].clone())]).unwrap();
        assert_eq!(positions, vec![CHUNK_SIZE, 2 * CHUNK_SIZE - 1]);
        assert_eq!(values, vec![8849, 8849]);
        assert_eq!(metadata[0].partner, Some(400000));
        assert_eq!(metadata[1].partner, Some(699990));
        let compressed_size = read_u32_le(&encoded.zoom, 16) as usize;
        let level = zstd::decode_all(&encoded.zoom[20..20 + compressed_size]).unwrap();
        let count = read_u32_le(&level, 0) as usize;
        let index_bytes = read_u32_le(&level, 4) as usize;
        let indices = varint_decode(&level[8..8 + index_bytes], count).unwrap();
        let mut bin = 0;
        let indices = indices
            .into_iter()
            .map(|value| {
                bin += zigzag_decode_val(value);
                bin
            })
            .collect::<Vec<_>>();
        assert!(indices.contains(&2000)); // Interior at 200 kb, far from either endpoint.
        assert_eq!(indices.first(), Some(&0));
        assert_eq!(indices.last(), Some(&3000));
    }

    #[test]
    fn adjacent_repeat_intervals_do_not_create_false_zero_peaks() {
        let intervals = [
            SparseInterval {
                start: 0,
                end: 9,
                value: 1,
                partner_start: None,
                partner_end: None,
            },
            SparseInterval {
                start: 10,
                end: 20,
                value: 2,
                partner_start: None,
                partner_end: None,
            },
        ];
        let encoded =
            encode_sparse_intervals(&intervals, MetadataFlags::default(), ValueScale::Raw, 100);
        let (positions, values, _, _) =
            decode_sparse_from_chunks(&[(0, encoded.chunks[0].clone())]).unwrap();
        assert_eq!(positions, vec![0, 9, 10, 20, 21]);
        assert_eq!(values, vec![1, 1, 2, 2, 0]);
    }
}
