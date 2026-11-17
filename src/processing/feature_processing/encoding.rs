//! Feature-family BLOB output.

use super::{clipping_statistics, FeatureInput, LengthStatistics};
use crate::features::{compute_codon_changes_from_summaries, FeatureArrays};
use std::collections::HashMap;

pub(super) fn encode_coverage(
    input: &FeatureInput<'_>,
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) {
    let arrays = input.arrays;
    let config = input.config;
    let cid = input.contig_id;
    let clen = input.arrays.ref_length() as u32;

    use crate::blob::smooth_dense_values;
    use crate::types::{get_encoding, get_value_scale, Encoding};

    // MAPQ - average mapping quality per position (needed for blob encoding below)
    let mapq_f64: Vec<f64> = arrays
        .sum_mapq
        .iter()
        .zip(&arrays.primary_reads)
        .map(|(&sum, &count)| {
            if count > 0 {
                sum as f64 / count as f64
            } else {
                0.0
            }
        })
        .collect();

    // === BLOB encoding for dense coverage features ===
    for (feature, counts) in [
        ("primary_reads", arrays.primary_reads.as_slice()),
        (
            "primary_reads_plus_only",
            arrays.primary_reads_plus_only.as_slice(),
        ),
        (
            "primary_reads_minus_only",
            arrays.primary_reads_minus_only.as_slice(),
        ),
        ("secondary_reads", arrays.secondary_reads.as_slice()),
        ("supplementary_reads", arrays.supplementary_reads.as_slice()),
    ] {
        encode_depth(input, feature, counts, blob_output);
    }

    let mapq_scale = get_value_scale("mapq").multiplier();
    let mut mapq_i32: Vec<i32> = mapq_f64
        .iter()
        .map(|&x| (x * mapq_scale).round() as i32)
        .collect();
    smooth_dense_values(&mut mapq_i32, config.variation_percentage);
    debug_assert_eq!(get_encoding("mapq"), Encoding::Dense);
    blob_output.push((
        "mapq".into(),
        cid,
        input.encode_dense_blob(&mapq_i32, get_value_scale("mapq"), clen),
    ));
}

pub(super) fn encode_mapping(
    input: &FeatureInput<'_>,
    primary_reads_f64: &[f64],
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
    sparse_scale: f64,
    left: (&[f64], &[f64], &[f64], &[f64]),
    right: (&[f64], &[f64], &[f64], &[f64]),
) {
    let summaries = mapping_summaries(input);
    encode_base_changes(
        input,
        &summaries,
        primary_reads_f64,
        sparse_scale,
        blob_output,
    );
    encode_length_events(
        input,
        &summaries,
        primary_reads_f64,
        sparse_scale,
        blob_output,
        left,
        right,
    );
}

pub(super) fn encode_rna(
    input: &FeatureInput<'_>,
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) {
    let arrays = input.arrays;
    let cid = input.contig_id;
    let clen = input.arrays.ref_length() as u32;

    use crate::blob::MetadataFlags;
    use crate::types::{get_encoding, get_value_scale, Encoding};

    // splicings — absolute per-base count of CIGAR 'N' spans
    // Stored as raw counts (not coverage-relative) because N-correction
    // decrements coverage at intronic positions, making the ratio meaningless.
    let mut spl_pos = Vec::new();
    let mut spl_vals = Vec::new();
    for (i, &count) in arrays.splices.iter().enumerate() {
        if count > 0 {
            spl_pos.push(i as u32);
            spl_vals.push(count as i32);
        }
    }
    let flags = MetadataFlags {
        sparse: true,
        ..Default::default()
    };
    debug_assert_eq!(get_encoding("splicings"), Encoding::Sparse);
    blob_output.push((
        "splicings".into(),
        cid,
        input.encode_sparse_blob(
            &spl_pos,
            &spl_vals,
            None,
            flags,
            get_value_scale("splicings"),
            clen,
        ),
    ));
}

pub(super) fn encode_paired(
    input: &FeatureInput<'_>,
    primary_reads_f64: &[f64],
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) {
    let arrays = input.arrays;
    let config = input.config;
    let cid = input.contig_id;
    let clen = input.arrays.ref_length() as u32;

    use crate::blob::smooth_dense_values;
    use crate::types::{get_encoding, get_value_scale, Encoding};

    let non_inward_f64: Vec<f64> = arrays.non_inward_pairs.iter().map(|&x| x as f64).collect();
    let mate_unmapped_f64: Vec<f64> = arrays.mate_not_mapped.iter().map(|&x| x as f64).collect();
    let mate_other_contig_f64: Vec<f64> = arrays
        .mate_on_another_contig
        .iter()
        .map(|&x| x as f64)
        .collect();

    // Insert sizes (curve for paired reads)
    let values: Vec<f64> = arrays
        .sum_insert_sizes
        .iter()
        .zip(&arrays.count_insert_sizes)
        .map(|(&s, &c)| if c > 0 { s as f64 / c as f64 } else { 0.0 })
        .collect();

    // === BLOB encoding for paired-reads features ===
    let sparse_scale_pr = get_value_scale("non_inward_pairs").multiplier();

    for (feature, counts) in [
        ("non_inward_pairs", non_inward_f64.as_slice()),
        ("mate_not_mapped", mate_unmapped_f64.as_slice()),
        ("mate_on_another_contig", mate_other_contig_f64.as_slice()),
    ] {
        encode_pair_count(
            input,
            feature,
            counts,
            primary_reads_f64,
            sparse_scale_pr,
            blob_output,
        );
    }

    // insert_sizes: dense curve
    let is_scale = get_value_scale("insert_sizes").multiplier();
    let mut is_i32: Vec<i32> = values
        .iter()
        .map(|&x| (x * is_scale).round() as i32)
        .collect();
    smooth_dense_values(&mut is_i32, config.variation_percentage);
    debug_assert_eq!(get_encoding("insert_sizes"), Encoding::Dense);
    blob_output.push((
        "insert_sizes".into(),
        cid,
        input.encode_dense_blob(&is_i32, get_value_scale("insert_sizes"), clen),
    ));
}

pub(super) fn encode_long_reads(
    input: &FeatureInput<'_>,
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) {
    let arrays = input.arrays;
    let config = input.config;
    let cid = input.contig_id;
    let clen = input.arrays.ref_length() as u32;

    use crate::blob::smooth_dense_values;
    use crate::types::{get_encoding, get_value_scale, Encoding};

    let values: Vec<f64> = arrays
        .sum_read_lengths
        .iter()
        .zip(&arrays.count_read_lengths)
        .map(|(&s, &c)| if c > 0 { s as f64 / c as f64 } else { 0.0 })
        .collect();

    // === BLOB encoding for long-reads features ===
    let rl_scale = get_value_scale("read_lengths").multiplier();
    let mut rl_i32: Vec<i32> = values
        .iter()
        .map(|&x| (x * rl_scale).round() as i32)
        .collect();
    smooth_dense_values(&mut rl_i32, config.variation_percentage);
    debug_assert_eq!(get_encoding("read_lengths"), Encoding::Dense);
    blob_output.push((
        "read_lengths".into(),
        cid,
        input.encode_dense_blob(&rl_i32, get_value_scale("read_lengths"), clen),
    ));
}

pub(super) fn encode_mismatch_events(
    input: &FeatureInput<'_>,
    mismatches_f64: &[f64],
    primary_reads_f64: &[f64],
    sparse_scale: f64,
    dominant_mismatches: &[(u8, i32)],
    dominant_codons: &HashMap<usize, (String, String, String)>,
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) {
    let cid = input.contig_id;
    let clen = input.arrays.ref_length() as u32;
    use crate::blob::{aa_to_id, codon_category_to_id, codon_to_id, EventMeta, MetadataFlags};
    use crate::types::{get_encoding, get_value_scale, Encoding};

    let (pos, vals) = input.filter_sparse(&mismatches_f64, &primary_reads_f64, sparse_scale);
    let meta: Vec<EventMeta> = pos
        .iter()
        .map(|&p| {
            let idx = p as usize;
            let mut em = EventMeta::default();
            if idx < dominant_mismatches.len() {
                let (base, pct) = dominant_mismatches[idx];
                if base != 0 {
                    em.sequence = Some(vec![base]);
                    em.prevalence = Some(pct as i16);
                }
            }
            if let Some((cat, codon, aa)) = dominant_codons.get(&idx) {
                em.codon_category = Some(codon_category_to_id(cat));
                em.codon_id = Some(codon_to_id(codon));
                em.aa_id = Some(aa_to_id(aa));
            }
            em
        })
        .collect();
    let flags = MetadataFlags {
        sparse: true,
        has_stats: false,
        has_sequence: true,
        has_codons: true,
        has_partner: false,
    };
    debug_assert_eq!(get_encoding("mismatches"), Encoding::Sparse);
    blob_output.push((
        "mismatches".into(),
        cid,
        input.encode_sparse_blob(
            &pos,
            &vals,
            Some(&meta),
            flags,
            get_value_scale("mismatches"),
            clen,
        ),
    ));
}

pub(super) fn encode_sequence_events(
    input: &FeatureInput<'_>,
    feature: &str,
    counts: &[f64],
    stats: (&[f64], &[f64], &[f64]),
    sequences: &HashMap<usize, (String, i32)>,
    primary_reads_f64: &[f64],
    sparse_scale: f64,
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) {
    let (means, medians, stds) = stats;
    let cid = input.contig_id;
    let clen = input.arrays.ref_length() as u32;
    use crate::blob::{EventMeta, MetadataFlags};
    use crate::types::{get_encoding, get_value_scale, Encoding, METADATA_STATS_SCALE};

    let (pos, vals) = input.filter_sparse(&counts, &primary_reads_f64, sparse_scale);
    let meta: Vec<EventMeta> = pos
        .iter()
        .map(|&p| {
            let idx = p as usize;
            let mut em = EventMeta {
                mean: Some(
                    (means.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round() as i32,
                ),
                median: Some(
                    (medians.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round()
                        as i32,
                ),
                std: Some(
                    (stds.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round() as i32,
                ),
                ..Default::default()
            };
            if let Some((seq_str, pct)) = sequences.get(&idx) {
                em.sequence = Some(seq_str.as_bytes().to_vec());
                em.prevalence = Some(*pct as i16);
            }
            em
        })
        .collect();
    let flags = MetadataFlags {
        sparse: true,
        has_stats: true,
        has_sequence: true,
        has_codons: false,
        has_partner: false,
    };
    debug_assert_eq!(get_encoding(feature), Encoding::Sparse);
    blob_output.push((
        feature.into(),
        cid,
        input.encode_sparse_blob(
            &pos,
            &vals,
            Some(&meta),
            flags,
            get_value_scale(feature),
            clen,
        ),
    ));
}

pub(super) fn encode_depth(
    input: &FeatureInput<'_>,
    feature: &str,
    counts: &[u64],
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) {
    use crate::blob::smooth_dense_values;
    use crate::types::{get_encoding, get_value_scale, Encoding};
    let mut values: Vec<i32> = counts.iter().map(|&x| x as i32).collect();
    smooth_dense_values(&mut values, input.config.variation_percentage);
    debug_assert_eq!(get_encoding(feature), Encoding::Dense);
    blob_output.push((
        feature.into(),
        input.contig_id,
        input.encode_dense_blob(
            &values,
            get_value_scale(feature),
            input.arrays.ref_length() as u32,
        ),
    ));
}

pub(super) fn encode_pair_count(
    input: &FeatureInput<'_>,
    feature: &str,
    counts: &[f64],
    coverage: &[f64],
    scale: f64,
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) {
    use crate::blob::MetadataFlags;
    use crate::types::{get_encoding, get_value_scale, Encoding};
    let (pos, vals) = input.filter_sparse(counts, coverage, scale);
    let flags = MetadataFlags {
        sparse: true,
        ..Default::default()
    };
    debug_assert_eq!(get_encoding(feature), Encoding::Sparse);
    blob_output.push((
        feature.into(),
        input.contig_id,
        input.encode_sparse_blob(
            &pos,
            &vals,
            None,
            flags,
            get_value_scale(feature),
            input.arrays.ref_length() as u32,
        ),
    ));
}

pub(super) fn encode_deletion_events(
    input: &FeatureInput<'_>,
    deletions_f64: &[f64],
    primary_reads_f64: &[f64],
    sparse_scale: f64,
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) {
    use crate::blob::MetadataFlags;
    use crate::types::{get_encoding, get_value_scale, Encoding};
    let cid = input.contig_id;
    let clen = input.arrays.ref_length() as u32;

    let (pos, vals) = input.filter_sparse(&deletions_f64, &primary_reads_f64, sparse_scale);
    let flags = MetadataFlags {
        sparse: true,
        ..Default::default()
    };
    debug_assert_eq!(get_encoding("deletions"), Encoding::Sparse);
    blob_output.push((
        "deletions".into(),
        cid,
        input.encode_sparse_blob(&pos, &vals, None, flags, get_value_scale("deletions"), clen),
    ));
}

struct MappingSummaries {
    mismatches_f64: Vec<f64>,
    deletions_f64: Vec<f64>,
    insertion_counts: Vec<f64>,
    insertion_means: Vec<f64>,
    insertion_medians: Vec<f64>,
    insertion_stds: Vec<f64>,
    dominant_mismatches: Vec<(u8, i32)>,
    dominant_insertions: HashMap<usize, (String, i32)>,
    dominant_left_clips: HashMap<usize, (String, i32)>,
    dominant_right_clips: HashMap<usize, (String, i32)>,
    dominant_codons: HashMap<usize, (String, String, String)>,
}

fn mapping_summaries(input: &FeatureInput<'_>) -> MappingSummaries {
    let arrays = input.arrays;
    let contig_length = arrays.ref_length();
    let bar_threshold = input.config.bar_ratio * 0.01;
    let cds_index = input.cds_index;
    let mismatches_f64: Vec<f64> = arrays.mismatches.iter().map(|&x| x as f64).collect();
    let deletions_f64: Vec<f64> = arrays.deletions.iter().map(|&x| x as f64).collect();
    let LengthStatistics {
        counts: insertion_counts,
        means: insertion_means,
        medians: insertion_medians,
        stds: insertion_stds,
    } = clipping_statistics(&arrays.insertion_lengths);

    // --- Compute dominant bases/sequences (used by blob encoding below) ---
    let dominant_mismatches =
        arrays.compute_dominant_mismatch_bases(&arrays.primary_reads, bar_threshold);
    let dominant_insertions = FeatureArrays::compute_dominant_sequences(
        &arrays.insertion_sequences,
        &arrays.primary_reads,
        bar_threshold,
    );
    let dominant_left_clips = FeatureArrays::compute_dominant_sequences(
        &arrays.left_clip_sequences,
        &arrays.primary_reads,
        bar_threshold,
    );
    let dominant_right_clips = FeatureArrays::compute_dominant_sequences(
        &arrays.right_clip_sequences,
        &arrays.primary_reads,
        bar_threshold,
    );

    // Compute codon changes from position-level mismatch summaries
    let dominant_codons = compute_codon_changes_from_summaries(
        &arrays.mismatch_base_counts,
        &arrays.primary_reads,
        cds_index,
        contig_length,
        bar_threshold,
    );

    MappingSummaries {
        mismatches_f64,
        deletions_f64,
        insertion_counts,
        insertion_means,
        insertion_medians,
        insertion_stds,
        dominant_mismatches,
        dominant_insertions,
        dominant_left_clips,
        dominant_right_clips,
        dominant_codons,
    }
}

fn encode_base_changes(
    input: &FeatureInput<'_>,
    summaries: &MappingSummaries,
    primary_reads_f64: &[f64],
    sparse_scale: f64,
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) {
    encode_mismatch_events(
        input,
        &summaries.mismatches_f64,
        primary_reads_f64,
        sparse_scale,
        &summaries.dominant_mismatches,
        &summaries.dominant_codons,
        blob_output,
    );

    encode_deletion_events(
        input,
        &summaries.deletions_f64,
        primary_reads_f64,
        sparse_scale,
        blob_output,
    );
}

fn encode_length_events(
    input: &FeatureInput<'_>,
    summaries: &MappingSummaries,
    primary_reads_f64: &[f64],
    sparse_scale: f64,
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
    left: (&[f64], &[f64], &[f64], &[f64]),
    right: (&[f64], &[f64], &[f64], &[f64]),
) {
    let (left_clip_counts, left_clip_means, left_clip_medians, left_clip_stds) = left;
    let (right_clip_counts, right_clip_means, right_clip_medians, right_clip_stds) = right;
    encode_sequence_events(
        input,
        "insertions",
        &summaries.insertion_counts,
        (
            &summaries.insertion_means,
            &summaries.insertion_medians,
            &summaries.insertion_stds,
        ),
        &summaries.dominant_insertions,
        primary_reads_f64,
        sparse_scale,
        blob_output,
    );

    encode_sequence_events(
        input,
        "left_clippings",
        &left_clip_counts,
        (&left_clip_means, &left_clip_medians, &left_clip_stds),
        &summaries.dominant_left_clips,
        primary_reads_f64,
        sparse_scale,
        blob_output,
    );

    encode_sequence_events(
        input,
        "right_clippings",
        &right_clip_counts,
        (&right_clip_means, &right_clip_medians, &right_clip_stds),
        &summaries.dominant_right_clips,
        primary_reads_f64,
        sparse_scale,
        blob_output,
    );
}
