//! Terminal evidence, repeat regions, and packaging inference.

use super::FeatureInput;
use crate::features::FeatureArrays;
use crate::processing_phage_packaging::{
    classify_packaging_areas, filter_and_merge_to_areas_with_diagnostics, is_valid_terminal_repeat,
    DtrRegion, PeakArea,
};
use crate::types::{PackagingData, RepeatsData};
use std::collections::HashMap;
use std::sync::Arc;

pub(super) enum RepeatEvidence<'a> {
    Borrowed(&'a [RepeatsData]),
    Cached(Arc<Vec<RepeatsData>>),
}
impl RepeatEvidence<'_> {
    pub(super) fn as_slice(&self) -> &[RepeatsData] {
        match self {
            Self::Borrowed(values) => values,
            Self::Cached(values) => values.as_slice(),
        }
    }
}

pub(super) fn compute_area_median_clippings(area: &PeakArea, event_lengths: &[Vec<u32>]) -> f64 {
    let mut lengths: Vec<u32> = Vec::new();
    for pos in area.start_pos..=area.end_pos {
        let idx = (pos - 1) as usize;
        if idx < event_lengths.len() {
            lengths.extend_from_slice(&event_lengths[idx]);
        }
    }
    if lengths.is_empty() {
        return 0.0;
    }
    lengths.sort_unstable();
    let mid = lengths.len() / 2;
    if lengths.len() % 2 == 0 {
        (lengths[mid - 1] as f64 + lengths[mid] as f64) / 2.0
    } else {
        lengths[mid] as f64
    }
}

pub(super) fn process_packaging(
    input: &FeatureInput<'_>,
    dtr_regions: &[DtrRegion],
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) -> Option<PackagingData> {
    encode_terminal_evidence(input, blob_output);
    let coverage = &input.arrays.coverage_reduced;
    let aligned_count = coverage.iter().filter(|&&x| x > 0).count();
    let aligned_fraction = if coverage.is_empty() {
        0.0
    } else {
        (aligned_count as f64 / coverage.len() as f64) * 100.0
    };
    if aligned_fraction >= input.config.phagetermini_config.min_aligned_fraction as f64 {
        let (start_areas, end_areas) = packaging_areas(input, dtr_regions);
        classify_packaging(input, dtr_regions, &start_areas, &end_areas)
    } else {
        None
    }
}

pub(super) fn encode_terminal_evidence(
    input: &FeatureInput<'_>,
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) {
    let arrays = input.arrays;
    let bar_threshold = input.config.bar_ratio * 0.01;

    // === STEP 1: Save ORIGINAL data to database (before any DTR merging) ===
    let reads_starts_original: Vec<f64> = arrays.reads_starts.iter().map(|&x| x as f64).collect();
    let reads_ends_original: Vec<f64> = arrays.reads_ends.iter().map(|&x| x as f64).collect();
    let start_evt_medians = event_medians(&arrays.start_event_lengths);
    let end_evt_medians = event_medians(&arrays.end_event_lengths);

    // Compute dominant clip sequences (used by blob encoding below)
    let dominant_start_clips = FeatureArrays::compute_dominant_sequences(
        &arrays.start_clip_sequences,
        &arrays.coverage_reduced,
        bar_threshold,
    );
    let dominant_end_clips = FeatureArrays::compute_dominant_sequences(
        &arrays.end_clip_sequences,
        &arrays.coverage_reduced,
        bar_threshold,
    );

    // === BLOB encoding for phagetermini features ===
    {
        // coverage_reduced: dense curve
        super::encoding::encode_depth(
            input,
            "coverage_reduced",
            &arrays.coverage_reduced,
            blob_output,
        );

        // reads_starts: sparse with median + sequence
        let cov_reduced_f64: Vec<f64> = arrays.coverage_reduced.iter().map(|&x| x as f64).collect();
        encode_terminal_side(
            input,
            "reads_starts",
            &reads_starts_original,
            &start_evt_medians,
            &dominant_start_clips,
            &cov_reduced_f64,
            blob_output,
        );
        encode_terminal_side(
            input,
            "reads_ends",
            &reads_ends_original,
            &end_evt_medians,
            &dominant_end_clips,
            &cov_reduced_f64,
            blob_output,
        );
    }
}

pub(super) fn select_repeat_evidence<'a>(
    input: &FeatureInput<'_>,
    repeats: &'a [RepeatsData],
) -> RepeatEvidence<'a> {
    if !input.flags.phagetermini {
        return RepeatEvidence::Borrowed(repeats);
    }
    let Some(search) = &input.config.terminal_repeats else {
        return RepeatEvidence::Borrowed(repeats);
    };
    let arrays = input.arrays;
    let config = input.config;
    let pt_config = config.phagetermini_config;
    if !crate::terminal_repeats::has_candidate(
        &arrays.reads_starts,
        &arrays.reads_ends,
        &arrays.coverage_reduced,
        &pt_config,
    ) {
        return RepeatEvidence::Borrowed(&[]);
    }
    let existing: Vec<_> = repeats
        .iter()
        .filter(|r| {
            r.contig_name == input.contig_name
                && r.pident >= pt_config.min_identity_dtr as f64
                && is_valid_terminal_repeat(
                    r,
                    arrays.ref_length(),
                    pt_config.max_distance_duplication,
                )
        })
        .cloned()
        .collect();
    RepeatEvidence::Cached(search.lookup_for_sample(
        input.contig_id,
        input.contig_name,
        &existing,
        &config.sample_name,
    ))
}

pub(super) fn build_dtr_regions(
    input: &FeatureInput<'_>,
    repeats: &[RepeatsData],
) -> Vec<DtrRegion> {
    let flags = input.flags;
    let pt_config = input.config.phagetermini_config;
    let contig_name = input.contig_name;
    let contig_length = input.arrays.ref_length();
    if flags.phagetermini && !repeats.is_empty() {
        repeats
            .iter()
            .filter(|d| {
                d.contig_name == contig_name
                    && d.pident >= pt_config.min_identity_dtr as f64
                    && is_valid_terminal_repeat(
                        d,
                        contig_length,
                        pt_config.max_distance_duplication,
                    )
            })
            .map(|d| {
                // Determine if direct (DTR) or inverted (ITR)
                let is_direct = (d.position1 < d.position2 && d.position1prime < d.position2prime)
                    || (d.position1 > d.position2 && d.position1prime > d.position2prime);

                // Determine first and second regions (first = lower start position)
                if d.position1 < d.position1prime {
                    DtrRegion {
                        first_start: d.position1.min(d.position2),
                        first_end: d.position1.max(d.position2),
                        second_start: d.position1prime.min(d.position2prime),
                        second_end: d.position1prime.max(d.position2prime),
                        is_direct,
                    }
                } else {
                    DtrRegion {
                        first_start: d.position1prime.min(d.position2prime),
                        first_end: d.position1prime.max(d.position2prime),
                        second_start: d.position1.min(d.position2),
                        second_end: d.position1.max(d.position2),
                        is_direct,
                    }
                }
            })
            .collect()
    } else {
        Vec::new()
    }
}

pub(super) fn clipped_read_ratio(input: &FeatureInput<'_>) -> f64 {
    let arrays = input.arrays;
    let seq_type = input.seq_type;
    let primary_count = input.primary_count;
    if arrays.clean_reads_count > 0 {
        let effective_primary = if seq_type.is_long() {
            primary_count as f64 * 2.0
        } else {
            primary_count as f64
        };
        ((effective_primary - arrays.clean_reads_count as f64) / arrays.clean_reads_count as f64)
            .max(0.0)
    } else {
        1.0
    }
}

pub(super) fn packaging_areas(
    input: &FeatureInput<'_>,
    dtr_regions: &[DtrRegion],
) -> (Vec<PeakArea>, Vec<PeakArea>) {
    let arrays = input.arrays;
    let pt_config = input.config.phagetermini_config;
    let contig_length = arrays.ref_length();
    let is_circular = input.is_circular;
    let clipped_ratio = clipped_read_ratio(input);
    // Get clipping counts as u64 arrays, filtering by min_clipping_length
    let min_clip_len = pt_config.min_clipping_length;
    let left_clip_counts: Vec<u64> = arrays
        .left_clipping_lengths
        .iter()
        .map(|v| v.iter().filter(|&&len| len >= min_clip_len).count() as u64)
        .collect();
    let right_clip_counts: Vec<u64> = arrays
        .right_clipping_lengths
        .iter()
        .map(|v| v.iter().filter(|&&len| len >= min_clip_len).count() as u64)
        .collect();

    // === STEP 3-5: Filter, statistical test, merge into areas, global filter ===
    // Returns ALL areas (both kept and discarded) with filtering metadata
    let (mut start_areas, mut end_areas) = filter_and_merge_to_areas_with_diagnostics(
        &arrays.reads_starts,
        &arrays.reads_ends,
        &left_clip_counts,
        &right_clip_counts,
        &arrays.coverage_reduced,
        &arrays.primary_reads,
        clipped_ratio,
        &pt_config,
        contig_length,
        is_circular,
        &dtr_regions,
    );

    // Compute median clipping lengths per area using event lengths
    for area in &mut start_areas {
        area.median_clippings = compute_area_median_clippings(area, &arrays.start_event_lengths);
    }
    for area in &mut end_areas {
        area.median_clippings = compute_area_median_clippings(area, &arrays.end_event_lengths);
    }

    (start_areas, end_areas)
}

pub(super) fn classify_packaging(
    input: &FeatureInput<'_>,
    dtr_regions: &[DtrRegion],
    start_areas: &[PeakArea],
    end_areas: &[PeakArea],
) -> Option<PackagingData> {
    let contig_length = input.arrays.ref_length();
    let is_circular = input.is_circular;
    let pt_config = input.config.phagetermini_config;
    let contig_id = input.contig_id;
    let contig_name = input.contig_name;
    let (
        mechanism,
        left_termini,
        right_termini,
        duplication,
        repeat_length,
        median_left_clippings,
        median_right_clippings,
    ) = classify_packaging_areas(
        &start_areas,
        &end_areas,
        contig_length,
        is_circular,
        &dtr_regions,
        pt_config.max_distance_peaks,
    );

    // Only return PackagingData if there's a detected mechanism (not "No_packaging")
    // All termini (both kept and discarded) are included with filtering metadata
    if mechanism != "No_packaging" {
        Some(PackagingData {
            contig_id,
            contig_name: contig_name.to_string(),
            mechanism,
            left_termini,
            right_termini,
            duplication,
            repeat_length,
            median_left_termini_clippings: median_left_clippings,
            median_right_termini_clippings: median_right_clippings,
        })
    } else {
        None
    }
}

pub(super) fn encode_terminal_side(
    input: &FeatureInput<'_>,
    feature: &str,
    reads: &[f64],
    medians: &[f64],
    sequences: &HashMap<usize, (String, i32)>,
    cov_reduced_f64: &[f64],
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) {
    use crate::blob::{EventMeta, MetadataFlags};
    use crate::types::{get_encoding, get_value_scale, Encoding, METADATA_STATS_SCALE};
    let cid = input.contig_id;
    let clen = input.arrays.ref_length() as u32;
    let scale = get_value_scale(feature).multiplier();
    let (positions, values) = input.filter_sparse(reads, cov_reduced_f64, scale);
    let metadata: Vec<EventMeta> = positions
        .iter()
        .map(|&p| {
            let idx = p as usize;
            let mut em = EventMeta {
                median: Some(
                    (medians.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round()
                        as i32,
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
    let pt_flags = MetadataFlags {
        sparse: true,
        has_stats: false,
        has_sequence: true,
        has_codons: false,
        has_partner: false,
    };
    debug_assert_eq!(get_encoding(feature), Encoding::Sparse);
    blob_output.push((
        feature.into(),
        cid,
        input.encode_sparse_blob(
            &positions,
            &values,
            Some(&metadata),
            pt_flags,
            get_value_scale(feature),
            clen,
        ),
    ));
}

fn event_medians(lengths: &[Vec<u32>]) -> Vec<f64> {
    lengths
        .iter()
        .map(|v| {
            if v.is_empty() {
                0.0
            } else {
                let mut sorted = v.clone();
                sorted.sort_unstable();
                sorted[sorted.len() / 2] as f64
            }
        })
        .collect()
}
