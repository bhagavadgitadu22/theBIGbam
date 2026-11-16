//! Parallel BAM file processing and feature calculation.
//!
//! Orchestrates parallel processing of BAM files:
//! 1. Each BAM file processed by separate thread (rayon)
//! 2. Results collected in memory
//! 3. Written to DuckDB sequentially (DuckDB is single-writer)
//!
//! Per-contig feature work is parallelized. Large MAG calculations stream
//! bounded batches to a dedicated writer while computation continues.

use anyhow::{Context, Result};
use rayon::prelude::*;
use rust_htslib::bam::IndexedReader;
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::Arc;

use crate::bam_reader::{process_contig_streaming_counted, BamPhaseTimings};
#[cfg(test)]
use crate::bam_reader::process_contig_streaming;
use crate::compress::{
    Run,
    add_compressed_feature_with_stats,
};
use crate::db::{DbWriter, MisassemblyData, MicrodiversityData, SideMisassemblyData, TopologyData, RepeatsData};
use crate::features::{CdsIndex, FeatureArrays, ModuleFlags, compute_codon_changes_from_summaries};
use crate::types::{
    ContigInfo, FeatureAnnotation, PackagingData, PresenceData, SequencingType
};

use crate::processing_phage_packaging::{
    classify_packaging_areas, filter_and_merge_to_areas_with_diagnostics,
    is_valid_terminal_repeat, DtrRegion, PeakArea,
};
use crate::processing_completeness::compute_all_metrics;

mod config;
mod diagnostics;
mod inputs;
mod references;
mod database_setup;
mod reference_processing;
mod reference_gc;
mod finalization;
mod runtime;
mod pipeline;
mod mag_stream;
mod sample_preparation;
mod sample_writer;
mod sample_workers;
mod sample_scheduling;
mod sample_sequential;
mod sample_setup;
#[cfg(test)]
use sample_setup::bam_reader_worker_limit;
#[cfg(test)]
use mag_stream::process_mag_sample_streamed;

pub use config::{BlastMode, MagInput, MagMemberLookup, ProcessConfig, ViewMode};
pub(crate) use config::{BLAST_ARGS, BLAST_PARAMETERS};
pub use diagnostics::{ProcessResult, SampleTimings};
pub use inputs::ContigLookup;
use diagnostics::{get_rss_mb, PreSampleTimings, TimingAccum};
#[cfg(test)]
use inputs::database_contig_lookup;

pub mod annotation_data;
use annotation_data::{CdsSource, needs_codon_annotations};
mod reference_blast;
mod contig;
mod writing;
use writing::MagResultVec;
#[cfg(test)]
use writing::{filter_failing_mags, apply_mag_filter};
use contig::build_presence;

/// A group of contigs belonging to one MAG, ready for batch processing.
struct MagJobGroup {
    mag_name: String,
    mag_id: i64,
    mag_length: u32,
    members: Vec<MagContigJob>,
}

/// One contig within a MAG job group.
struct MagContigJob {
    tid: u32,
    contig_id: i64,
    ref_name: String,
    ref_length: usize,
    offset_in_mag: u32,
}

/// Result of processing one MAG group (all member contigs + MAG-level stats).
struct MagGroupResult {
    mag_name: String,
    mag_id: i64,
    contig_blobs: Vec<(String, i64, crate::blob::EncodedBlob)>,
    mag_cov_stats: crate::mag_blob::MagCoverageStats,
    presences: Vec<PresenceData>,
    packaging: Vec<PackagingData>,
    misassembly: Vec<MisassemblyData>,
    microdiversity: Vec<MicrodiversityData>,
    side_misassembly: Vec<SideMisassemblyData>,
    topology: Vec<TopologyData>,
    mapped_reads: u64,
}

/// Compute median of event lengths (0 for exact match, clip/insertion length for near-match)
/// across all positions in an area. The event_lengths array already contains the correct
/// values collected during BAM processing.
fn compute_area_median_clippings(
    area: &PeakArea,
    event_lengths: &[Vec<u32>],
) -> f64 {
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


/// Encode features from FeatureArrays into BLOB format and compute metrics.
/// Returns a tuple of:
/// - Optional packaging data for phagetermini module (includes all termini with filtering metadata)
/// - Optional metric structs (misassembly, microdiversity, side_misassembly, topology)
fn add_features_from_arrays(
    arrays: &mut FeatureArrays,
    contig_name: &str,
    contig_id: i64,
    config: &ProcessConfig,
    is_circular: bool,
    seq_type: SequencingType,
    flags: ModuleFlags,
    primary_count: u64,
    repeats: &[RepeatsData],
    cds_index: Option<&CdsIndex>,
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
    timing: Option<&TimingAccum>,
) -> (Option<PackagingData>, Option<(MisassemblyData, MicrodiversityData, SideMisassemblyData, TopologyData)>) {
    use crate::blob::{encode_dense_blob, smooth_dense_values, encode_sparse_blob, EventMeta, MetadataFlags,
                       codon_category_to_id, codon_to_id, aa_to_id};
    use crate::types::{get_encoding, get_value_scale, Encoding, METADATA_STATS_SCALE};
    let encode_dense_blob = |values: &[i32], scale, len| {
        let start = timing.map(|_| std::time::Instant::now());
        let encoded = encode_dense_blob(values, scale, len);
        if let (Some(a), Some(t)) = (timing, start) {
            a.dense_encode_ns.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
        }
        encoded
    };
    let encode_sparse_blob = |positions: &[u32], values: &[i32], metadata: Option<&[EventMeta]>, flags, scale, len| {
        let start = timing.map(|_| std::time::Instant::now());
        let encoded = encode_sparse_blob(positions, values, metadata, flags, scale, len);
        if let (Some(a), Some(t)) = (timing, start) {
            a.sparse_encode_ns.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
        }
        encoded
    };
    let pt_config = config.phagetermini_config;
    let contig_length = arrays.ref_length();

    // Select candidates from unmodified read evidence before DTR-dependent filters.
    let terminal_evidence;
    let repeats = if flags.phagetermini {
        if let Some(search) = &config.terminal_repeats {
            if crate::terminal_repeats::has_candidate(&arrays.reads_starts, &arrays.reads_ends,
                &arrays.coverage_reduced, &pt_config) {
                let existing: Vec<_> = repeats.iter().filter(|r| r.contig_name == contig_name
                    && r.pident >= pt_config.min_identity_dtr as f64
                    && is_valid_terminal_repeat(r, contig_length, pt_config.max_distance_duplication))
                    .cloned().collect();
                terminal_evidence = search.lookup_for_sample(contig_id, contig_name, &existing, &config.sample_name);
                terminal_evidence.as_slice()
            } else { &[] }
        } else { repeats }
    } else { repeats };

    // Build DTR regions from repeats for this contig (used for both merging and classification)
    // Filter criteria:
    // - Same contig
    // - ≥90% identity
    // - Valid terminal repeat (one region at start, other at end of contig)
    let dtr_regions: Vec<DtrRegion> = if flags.phagetermini && !repeats.is_empty() {
        repeats
            .iter()
            .filter(|d| {
                d.contig_name == contig_name
                    && d.pident >= pt_config.min_identity_dtr as f64
                    && is_valid_terminal_repeat(d, contig_length, pt_config.max_distance_duplication)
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
    };

    // Coverage (always compress self-referentially)
    let primary_reads_f64: Vec<f64> = arrays.primary_reads.iter().map(|&x| x as f64).collect();
    let cid = contig_id;
    let clen = contig_length as u32;
    let bar_threshold = config.bar_ratio * 0.01;
    let min_occ = config.min_occurrences;
    if flags.coverage {
        // MAPQ - average mapping quality per position (needed for blob encoding below)
        let mapq_f64: Vec<f64> = arrays.sum_mapq.iter()
            .zip(&arrays.primary_reads)
            .map(|(&sum, &count)| if count > 0 { sum as f64 / count as f64 } else { 0.0 })
            .collect();

        // === BLOB encoding for dense coverage features ===
        // primary_reads: raw i32
        let mut pr_i32: Vec<i32> = arrays.primary_reads.iter().map(|&x| x as i32).collect();
        smooth_dense_values(&mut pr_i32, config.variation_percentage);
        debug_assert_eq!(get_encoding("primary_reads"), Encoding::Dense);
        blob_output.push(("primary_reads".into(), cid, encode_dense_blob(&pr_i32, get_value_scale("primary_reads"), clen)));

        // plus/minus strand
        let mut pp_i32: Vec<i32> = arrays.primary_reads_plus_only.iter().map(|&x| x as i32).collect();
        smooth_dense_values(&mut pp_i32, config.variation_percentage);
        debug_assert_eq!(get_encoding("primary_reads_plus_only"), Encoding::Dense);
        blob_output.push(("primary_reads_plus_only".into(), cid, encode_dense_blob(&pp_i32, get_value_scale("primary_reads_plus_only"), clen)));
        let mut pm_i32: Vec<i32> = arrays.primary_reads_minus_only.iter().map(|&x| x as i32).collect();
        smooth_dense_values(&mut pm_i32, config.variation_percentage);
        debug_assert_eq!(get_encoding("primary_reads_minus_only"), Encoding::Dense);
        blob_output.push(("primary_reads_minus_only".into(), cid, encode_dense_blob(&pm_i32, get_value_scale("primary_reads_minus_only"), clen)));

        // secondary, supplementary
        let mut sec_i32: Vec<i32> = arrays.secondary_reads.iter().map(|&x| x as i32).collect();
        smooth_dense_values(&mut sec_i32, config.variation_percentage);
        debug_assert_eq!(get_encoding("secondary_reads"), Encoding::Dense);
        blob_output.push(("secondary_reads".into(), cid, encode_dense_blob(&sec_i32, get_value_scale("secondary_reads"), clen)));
        let mut sup_i32: Vec<i32> = arrays.supplementary_reads.iter().map(|&x| x as i32).collect();
        smooth_dense_values(&mut sup_i32, config.variation_percentage);
        debug_assert_eq!(get_encoding("supplementary_reads"), Encoding::Dense);
        blob_output.push(("supplementary_reads".into(), cid, encode_dense_blob(&sup_i32, get_value_scale("supplementary_reads"), clen)));

        let mapq_scale = get_value_scale("mapq").multiplier();
        let mut mapq_i32: Vec<i32> = mapq_f64.iter().map(|&x| (x * mapq_scale).round() as i32).collect();
        smooth_dense_values(&mut mapq_i32, config.variation_percentage);
        debug_assert_eq!(get_encoding("mapq"), Encoding::Dense);
        blob_output.push(("mapq".into(), cid, encode_dense_blob(&mapq_i32, get_value_scale("mapq"), clen)));
    }

    // Clipping statistics (shared between assemblycheck run-length encoding and sparse blob encoding)
    let left_clip_counts: Vec<f64> = arrays.left_clipping_lengths.iter().map(|v| v.len() as f64).collect();
    let left_clip_means: Vec<f64> = arrays.left_clipping_lengths.iter().map(|v| {
        if v.is_empty() { 0.0 } else { v.iter().map(|&x| x as f64).sum::<f64>() / v.len() as f64 }
    }).collect();
    let left_clip_medians: Vec<f64> = arrays.left_clipping_lengths.iter().map(|v| {
        if v.is_empty() { 0.0 } else { let mut s = v.clone(); s.sort_unstable(); s[s.len()/2] as f64 }
    }).collect();
    let left_clip_stds: Vec<f64> = arrays.left_clipping_lengths.iter().map(|v| {
        if v.len() <= 1 { 0.0 } else {
            let mean = v.iter().map(|&x| x as f64).sum::<f64>() / v.len() as f64;
            let var = v.iter().map(|&x| { let d = x as f64 - mean; d*d }).sum::<f64>() / v.len() as f64;
            var.sqrt()
        }
    }).collect();
    let right_clip_counts: Vec<f64> = arrays.right_clipping_lengths.iter().map(|v| v.len() as f64).collect();
    let right_clip_means: Vec<f64> = arrays.right_clipping_lengths.iter().map(|v| {
        if v.is_empty() { 0.0 } else { v.iter().map(|&x| x as f64).sum::<f64>() / v.len() as f64 }
    }).collect();
    let right_clip_medians: Vec<f64> = arrays.right_clipping_lengths.iter().map(|v| {
        if v.is_empty() { 0.0 } else { let mut s = v.clone(); s.sort_unstable(); s[s.len()/2] as f64 }
    }).collect();
    let right_clip_stds: Vec<f64> = arrays.right_clipping_lengths.iter().map(|v| {
        if v.len() <= 1 { 0.0 } else {
            let mean = v.iter().map(|&x| x as f64).sum::<f64>() / v.len() as f64;
            let var = v.iter().map(|&x| { let d = x as f64 - mean; d*d }).sum::<f64>() / v.len() as f64;
            var.sqrt()
        }
    }).collect();

    let mut left_clip_runs: Vec<Run> = Vec::new();
    let mut right_clip_runs: Vec<Run> = Vec::new();
    if flags.mapping_metrics || flags.phagetermini {
        left_clip_runs = add_compressed_feature_with_stats(&left_clip_counts, &left_clip_means, &left_clip_medians, &left_clip_stds,
            Some(&primary_reads_f64), "left_clippings", config);
        right_clip_runs = add_compressed_feature_with_stats(&right_clip_counts, &right_clip_means, &right_clip_medians, &right_clip_stds,
            Some(&primary_reads_f64), "right_clippings", config);
    }
            
    let sparse_scale = get_value_scale("mismatches").multiplier();

    let filter_sparse = |counts: &[f64], coverage: &[f64], scale: f64| -> (Vec<u32>, Vec<i32>) {
        let mut positions = Vec::new();
        let mut values = Vec::new();
        let n = counts.len().min(coverage.len());
        for i in 0..n {
            let val = counts[i];
            let cov = coverage[i];
            if val >= cov * bar_threshold && val >= min_occ as f64 {
                positions.push(i as u32);
                values.push((val / cov * scale).round() as i32);
            }
        }
        (positions, values)
    };

    if flags.mapping_metrics {
        let mismatches_f64: Vec<f64> = arrays.mismatches.iter().map(|&x| x as f64).collect();
        let deletions_f64: Vec<f64> = arrays.deletions.iter().map(|&x| x as f64).collect();
        let insertion_counts: Vec<f64> = arrays.insertion_lengths.iter().map(|v| v.len() as f64).collect();
        let insertion_means: Vec<f64> = arrays.insertion_lengths.iter().map(|v| {
            if v.is_empty() { 0.0 } else { v.iter().map(|&x| x as f64).sum::<f64>() / v.len() as f64 }
        }).collect();
        let insertion_medians: Vec<f64> = arrays.insertion_lengths.iter().map(|v| {
            if v.is_empty() { 0.0 } else { let mut s = v.clone(); s.sort_unstable(); s[s.len()/2] as f64 }
        }).collect();
        let insertion_stds: Vec<f64> = arrays.insertion_lengths.iter().map(|v| {
            if v.len() <= 1 { 0.0 } else {
                let mean = v.iter().map(|&x| x as f64).sum::<f64>() / v.len() as f64;
                let var = v.iter().map(|&x| { let d = x as f64 - mean; d*d }).sum::<f64>() / v.len() as f64;
                var.sqrt()
            }
        }).collect();

        // --- Compute dominant bases/sequences (used by blob encoding below) ---
        let dominant_mismatches = arrays.compute_dominant_mismatch_bases(&arrays.primary_reads, bar_threshold);
        let dominant_insertions = FeatureArrays::compute_dominant_sequences(&arrays.insertion_sequences, &arrays.primary_reads, bar_threshold);
        let dominant_left_clips = FeatureArrays::compute_dominant_sequences(&arrays.left_clip_sequences, &arrays.primary_reads, bar_threshold);
        let dominant_right_clips = FeatureArrays::compute_dominant_sequences(&arrays.right_clip_sequences, &arrays.primary_reads, bar_threshold);

        // Compute codon changes from position-level mismatch summaries
        let dominant_codons = compute_codon_changes_from_summaries(
            &arrays.mismatch_base_counts, &arrays.primary_reads,
            cds_index, contig_length, bar_threshold,
        );

        // mismatches (with sequence + codons)
        {
            let (pos, vals) = filter_sparse(&mismatches_f64, &primary_reads_f64, sparse_scale);
            let meta: Vec<EventMeta> = pos.iter().map(|&p| {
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
            }).collect();
            let flags = MetadataFlags { sparse: true, has_stats: false, has_sequence: true, has_codons: true, has_partner: false };
            debug_assert_eq!(get_encoding("mismatches"), Encoding::Sparse);
            blob_output.push(("mismatches".into(), cid,
                encode_sparse_blob(&pos, &vals, Some(&meta), flags, get_value_scale("mismatches"), clen)));

        }

        // deletions (value only)
        {
            let (pos, vals) = filter_sparse(&deletions_f64, &primary_reads_f64, sparse_scale);
            let flags = MetadataFlags { sparse: true, ..Default::default() };
            debug_assert_eq!(get_encoding("deletions"), Encoding::Sparse);
            blob_output.push(("deletions".into(), cid,
                encode_sparse_blob(&pos, &vals, None, flags, get_value_scale("deletions"), clen)));

        }

        // insertions (with stats + sequence)
        {
            let (pos, vals) = filter_sparse(&insertion_counts, &primary_reads_f64, sparse_scale);
            let meta: Vec<EventMeta> = pos.iter().map(|&p| {
                let idx = p as usize;
                let mut em = EventMeta {
                    mean: Some((insertion_means.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round() as i32),
                    median: Some((insertion_medians.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round() as i32),
                    std: Some((insertion_stds.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round() as i32),
                    ..Default::default()
                };
                if let Some((seq_str, pct)) = dominant_insertions.get(&idx) {
                    em.sequence = Some(seq_str.as_bytes().to_vec());
                    em.prevalence = Some(*pct as i16);
                }
                em
            }).collect();
            let flags = MetadataFlags { sparse: true, has_stats: true, has_sequence: true, has_codons: false, has_partner: false };
            debug_assert_eq!(get_encoding("insertions"), Encoding::Sparse);
            blob_output.push(("insertions".into(), cid,
                encode_sparse_blob(&pos, &vals, Some(&meta), flags, get_value_scale("insertions"), clen)));

        }

        // left_clippings (with stats + sequence) — reuses clip stats computed above
        {
            let (pos, vals) = filter_sparse(&left_clip_counts, &primary_reads_f64, sparse_scale);
            let meta: Vec<EventMeta> = pos.iter().map(|&p| {
                let idx = p as usize;
                let mut em = EventMeta {
                    mean: Some((left_clip_means.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round() as i32),
                    median: Some((left_clip_medians.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round() as i32),
                    std: Some((left_clip_stds.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round() as i32),
                    ..Default::default()
                };
                if let Some((seq_str, pct)) = dominant_left_clips.get(&idx) {
                    em.sequence = Some(seq_str.as_bytes().to_vec());
                    em.prevalence = Some(*pct as i16);
                }
                em
            }).collect();
            let flags = MetadataFlags { sparse: true, has_stats: true, has_sequence: true, has_codons: false, has_partner: false };
            debug_assert_eq!(get_encoding("left_clippings"), Encoding::Sparse);
            blob_output.push(("left_clippings".into(), cid,
                encode_sparse_blob(&pos, &vals, Some(&meta), flags, get_value_scale("left_clippings"), clen)));
        }

        // right_clippings (with stats + sequence) — reuses clip stats computed above
        {
            let (pos, vals) = filter_sparse(&right_clip_counts, &primary_reads_f64, sparse_scale);
            let meta: Vec<EventMeta> = pos.iter().map(|&p| {
                let idx = p as usize;
                let mut em = EventMeta {
                    mean: Some((right_clip_means.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round() as i32),
                    median: Some((right_clip_medians.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round() as i32),
                    std: Some((right_clip_stds.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round() as i32),
                    ..Default::default()
                };
                if let Some((seq_str, pct)) = dominant_right_clips.get(&idx) {
                    em.sequence = Some(seq_str.as_bytes().to_vec());
                    em.prevalence = Some(*pct as i16);
                }
                em
            }).collect();
            let flags = MetadataFlags { sparse: true, has_stats: true, has_sequence: true, has_codons: false, has_partner: false };
            debug_assert_eq!(get_encoding("right_clippings"), Encoding::Sparse);
            blob_output.push(("right_clippings".into(), cid,
                encode_sparse_blob(&pos, &vals, Some(&meta), flags, get_value_scale("right_clippings"), clen)));
        }
    }

    // RNA module
    if flags.rna {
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
        let flags = MetadataFlags { sparse: true, ..Default::default() };
        debug_assert_eq!(get_encoding("splicings"), Encoding::Sparse);
        blob_output.push(("splicings".into(), cid,
            encode_sparse_blob(&spl_pos, &spl_vals, None, flags, get_value_scale("splicings"), clen)));

    }

    // Paired-reads module
    if flags.paired_read_metrics && seq_type.is_short_paired() {
        let non_inward_f64: Vec<f64> = arrays.non_inward_pairs.iter().map(|&x| x as f64).collect();
        let mate_unmapped_f64: Vec<f64> = arrays.mate_not_mapped.iter().map(|&x| x as f64).collect();
        let mate_other_contig_f64: Vec<f64> = arrays.mate_on_another_contig.iter().map(|&x| x as f64).collect();

        // Insert sizes (curve for paired reads)
        let values: Vec<f64> = arrays
            .sum_insert_sizes
            .iter()
            .zip(&arrays.count_insert_sizes)
            .map(|(&s, &c)| if c > 0 { s as f64 / c as f64 } else { 0.0 })
            .collect();

        // === BLOB encoding for paired-reads features ===
        let sparse_scale_pr = get_value_scale("non_inward_pairs").multiplier();

        let (pos, vals) = filter_sparse(&non_inward_f64, &primary_reads_f64, sparse_scale_pr);
        let sp_flags = MetadataFlags { sparse: true, ..Default::default() };
        debug_assert_eq!(get_encoding("non_inward_pairs"), Encoding::Sparse);
        blob_output.push(("non_inward_pairs".into(), cid,
            encode_sparse_blob(&pos, &vals, None, sp_flags, get_value_scale("non_inward_pairs"), clen)));

        let (pos, vals) = filter_sparse(&mate_unmapped_f64, &primary_reads_f64, sparse_scale_pr);
        debug_assert_eq!(get_encoding("mate_not_mapped"), Encoding::Sparse);
        blob_output.push(("mate_not_mapped".into(), cid,
            encode_sparse_blob(&pos, &vals, None, sp_flags, get_value_scale("mate_not_mapped"), clen)));

        let (pos, vals) = filter_sparse(&mate_other_contig_f64, &primary_reads_f64, sparse_scale_pr);
        debug_assert_eq!(get_encoding("mate_on_another_contig"), Encoding::Sparse);
        blob_output.push(("mate_on_another_contig".into(), cid,
            encode_sparse_blob(&pos, &vals, None, sp_flags, get_value_scale("mate_on_another_contig"), clen)));


        // insert_sizes: dense curve
        let is_scale = get_value_scale("insert_sizes").multiplier();
        let mut is_i32: Vec<i32> = values.iter().map(|&x| (x * is_scale).round() as i32).collect();
        smooth_dense_values(&mut is_i32, config.variation_percentage);
        debug_assert_eq!(get_encoding("insert_sizes"), Encoding::Dense);
        blob_output.push(("insert_sizes".into(), cid, encode_dense_blob(&is_i32, get_value_scale("insert_sizes"), clen)));
    }

    // Long-reads module
    if flags.long_read_metrics && seq_type.is_long() {
        let values: Vec<f64> = arrays
            .sum_read_lengths
            .iter()
            .zip(&arrays.count_read_lengths)
            .map(|(&s, &c)| if c > 0 { s as f64 / c as f64 } else { 0.0 })
            .collect();

        // === BLOB encoding for long-reads features ===
        let rl_scale = get_value_scale("read_lengths").multiplier();
        let mut rl_i32: Vec<i32> = values.iter().map(|&x| (x * rl_scale).round() as i32).collect();
        smooth_dense_values(&mut rl_i32, config.variation_percentage);
        debug_assert_eq!(get_encoding("read_lengths"), Encoding::Dense);
        blob_output.push(("read_lengths".into(), cid, encode_dense_blob(&rl_i32, get_value_scale("read_lengths"), clen)));
    }

    // Phagetermini features
    let packaging_result = if flags.phagetermini {
        // === STEP 1: Save ORIGINAL data to database (before any DTR merging) ===
        let reads_starts_original: Vec<f64> = arrays.reads_starts.iter().map(|&x| x as f64).collect();
        let reads_ends_original: Vec<f64> = arrays.reads_ends.iter().map(|&x| x as f64).collect();
        let start_evt_medians: Vec<f64> = arrays.start_event_lengths.iter().map(|v| {
            if v.is_empty() { 0.0 } else { let mut s = v.clone(); s.sort_unstable(); s[s.len()/2] as f64 }
        }).collect();
        let end_evt_medians: Vec<f64> = arrays.end_event_lengths.iter().map(|v| {
            if v.is_empty() { 0.0 } else { let mut s = v.clone(); s.sort_unstable(); s[s.len()/2] as f64 }
        }).collect();

        // Compute dominant clip sequences (used by blob encoding below)
        let dominant_start_clips = FeatureArrays::compute_dominant_sequences(&arrays.start_clip_sequences, &arrays.coverage_reduced, bar_threshold);
        let dominant_end_clips = FeatureArrays::compute_dominant_sequences(&arrays.end_clip_sequences, &arrays.coverage_reduced, bar_threshold);

        // === BLOB encoding for phagetermini features ===
        {
            // coverage_reduced: dense curve
            let mut cr_i32: Vec<i32> = arrays.coverage_reduced.iter().map(|&x| x as i32).collect();
            smooth_dense_values(&mut cr_i32, config.variation_percentage);
            debug_assert_eq!(get_encoding("coverage_reduced"), Encoding::Dense);
            blob_output.push(("coverage_reduced".into(), cid, encode_dense_blob(&cr_i32, get_value_scale("coverage_reduced"), clen)));

            // reads_starts: sparse with median + sequence
            let cov_reduced_f64: Vec<f64> = arrays.coverage_reduced.iter().map(|&x| x as f64).collect();
            let rs_scale = get_value_scale("reads_starts").multiplier();
            let mut rs_pos = Vec::new();
            let mut rs_vals = Vec::new();
            for i in 0..reads_starts_original.len().min(cov_reduced_f64.len()) {
                let val = reads_starts_original[i];
                let cov = cov_reduced_f64[i];
                if val >= cov * bar_threshold && val >= min_occ as f64 {
                    rs_pos.push(i as u32);
                    rs_vals.push((val / cov * rs_scale).round() as i32);
                }
            }
            let rs_meta: Vec<EventMeta> = rs_pos.iter().map(|&p| {
                let idx = p as usize;
                let mut em = EventMeta {
                    median: Some((start_evt_medians.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round() as i32),
                    ..Default::default()
                };
                if let Some((seq_str, pct)) = dominant_start_clips.get(&idx) {
                    em.sequence = Some(seq_str.as_bytes().to_vec());
                    em.prevalence = Some(*pct as i16);
                }
                em
            }).collect();
            let pt_flags = MetadataFlags { sparse: true, has_stats: false, has_sequence: true, has_codons: false, has_partner: false };
            debug_assert_eq!(get_encoding("reads_starts"), Encoding::Sparse);
            blob_output.push(("reads_starts".into(), cid,
                encode_sparse_blob(&rs_pos, &rs_vals, Some(&rs_meta), pt_flags, get_value_scale("reads_starts"), clen)));


            // reads_ends: sparse with median + sequence
            let re_scale = get_value_scale("reads_ends").multiplier();
            let mut re_pos = Vec::new();
            let mut re_vals = Vec::new();
            for i in 0..reads_ends_original.len().min(cov_reduced_f64.len()) {
                let val = reads_ends_original[i];
                let cov = cov_reduced_f64[i];
                if val >= cov * bar_threshold && val >= min_occ as f64 {
                    re_pos.push(i as u32);
                    re_vals.push((val / cov * re_scale).round() as i32);
                }
            }
            let re_meta: Vec<EventMeta> = re_pos.iter().map(|&p| {
                let idx = p as usize;
                let mut em = EventMeta {
                    median: Some((end_evt_medians.get(idx).copied().unwrap_or(0.0) * METADATA_STATS_SCALE).round() as i32),
                    ..Default::default()
                };
                if let Some((seq_str, pct)) = dominant_end_clips.get(&idx) {
                    em.sequence = Some(seq_str.as_bytes().to_vec());
                    em.prevalence = Some(*pct as i16);
                }
                em
            }).collect();
            debug_assert_eq!(get_encoding("reads_ends"), Encoding::Sparse);
            blob_output.push(("reads_ends".into(), cid,
                encode_sparse_blob(&re_pos, &re_vals, Some(&re_meta), pt_flags, get_value_scale("reads_ends"), clen)));

        }

        // === STEP 2: Calculate aligned fraction and global metrics ===
        let aligned_count = arrays.coverage_reduced.iter().filter(|&&x| x > 0).count();
        let aligned_fraction = if arrays.coverage_reduced.is_empty() {
            0.0
        } else {
            (aligned_count as f64 / arrays.coverage_reduced.len() as f64) * 100.0
        };

        if aligned_fraction >= pt_config.min_aligned_fraction as f64 {
            // Compute clipped_ratio = (number of primary reads - reads with clean termini) / reads with clean termini
            // This represents the fraction of reads that are clipped relative to clean reads.
            // For long reads, each read is split in two (start half and end half), so
            // clean_reads_count already counts each clean terminus separately.
            // We double primary_count to match (each read = 2 potential termini).
            let clipped_ratio = if arrays.clean_reads_count > 0 {
                let effective_primary = if seq_type.is_long() {
                    primary_count as f64 * 2.0
                } else {
                    primary_count as f64
                };
                ((effective_primary - arrays.clean_reads_count as f64) / arrays.clean_reads_count as f64).max(0.0)
            } else {
                1.0
            };

            // Get clipping counts as u64 arrays, filtering by min_clipping_length
            let min_clip_len = pt_config.min_clipping_length;
            let left_clip_counts: Vec<u64> = arrays.left_clipping_lengths.iter()
                .map(|v| v.iter().filter(|&&len| len >= min_clip_len).count() as u64)
                .collect();
            let right_clip_counts: Vec<u64> = arrays.right_clipping_lengths.iter()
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

            // === STEP 6: Classify packaging based on peak-areas ===
            let (mechanism, left_termini, right_termini, duplication, repeat_length, median_left_clippings, median_right_clippings) = classify_packaging_areas(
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
        } else {
            None
        }
    } else {
        None
    };

    // Compute all metrics when mapping_metrics is enabled
    let metrics_result = if flags.mapping_metrics {
        let (misassembly, microdiversity, side_misassembly, topology) = compute_all_metrics(
            &arrays.left_clipping_lengths,
            &arrays.right_clipping_lengths,
            &arrays.insertion_lengths,
            &arrays.deletion_lengths,
            &arrays.primary_reads,
            &arrays.mismatches,
            &arrays.deletions,
            contig_name,
            contig_id,
            contig_length,
            arrays.circularising_reads_count,
            arrays.circularising_inserts_count,
            &arrays.circularising_insert_sizes,
            &arrays.all_proper_insert_sizes,
            arrays.contig_end_mates_mapped_on_another_contig,
            arrays.circularising_confirmed,
            &arrays.circularising_min_overlaps,
            is_circular,
            &left_clip_runs,
            &right_clip_runs,
        );
        Some((misassembly, microdiversity, side_misassembly, topology))
    } else {
        None
    };

    (packaging_result, metrics_result)
}

/// Keep MAG coordinates independent of BAM access order.
fn mag_members_in_bam_order(group: &MagJobGroup) -> Vec<&MagContigJob> {
    let mut members: Vec<_> = group.members.iter().collect();
    members.sort_unstable_by_key(|member| member.tid);
    members
}

/// Process one MAG group: all member contigs in sequence with one BAM reader.
/// Keeps primary coverage in MAG coordinates for summary statistics. Other
/// feature arrays are encoded per contig, without duplicate MAG accumulators.
fn process_mag_group(
    bam: &mut IndexedReader,
    group: &MagJobGroup,
    seq_type: SequencingType,
    flags: ModuleFlags,
    config: &ProcessConfig,
    is_circular: bool,
    repeats: &[RepeatsData],
    cds_indexes: &dyn CdsSource,
    accum_ref: Option<&TimingAccum>,
) -> Result<Option<MagGroupResult>> {
    use crate::blob::EncodedBlob;

    let mag_len = group.mag_length as usize;
    if mag_len == 0 || group.members.is_empty() { return Ok(None); }

    // Read each member once; MAG thresholds are applied to the completed results.
    // Only primary coverage is needed for MAG stats. All other per-position
    // features are encoded from contig arrays, so avoid duplicate MAG arrays.
    let mut mag_primary_reads = vec![0i32; mag_len];
    let mut contig_blobs: Vec<(String, i64, EncodedBlob)> = Vec::new();
    let mut presences = Vec::new();
    let mut all_packaging = Vec::new();
    let mut all_misassembly = Vec::new();
    let mut all_microdiversity = Vec::new();
    let mut all_side_misassembly = Vec::new();
    let mut all_topology = Vec::new();
    let mut mapped_reads: u64 = 0;
    // Preserve offset-order boundaries for the existing MAG roughness statistic.
    let contig_lengths_ordered: Vec<u32> = group.members.iter().map(|m| m.ref_length as u32).collect();

    for member in mag_members_in_bam_order(group) {
        let off = member.offset_in_mag as usize;
        let clen = member.ref_length;


        // Process contig streaming (no per-contig AF filtering in MAG mode)
        let ts = accum_ref.map(|_| std::time::Instant::now());
        let mut phase_t: Option<BamPhaseTimings> = accum_ref.map(|_| BamPhaseTimings::default());
        let (mut arrays, coverage_pct, primary_count) = match process_contig_streaming_counted(
            bam, member.tid, &member.ref_name, member.ref_length, seq_type, flags,
            is_circular, 0.0, config.phagetermini_config.min_clipping_length, &mut phase_t,
        ).map(|(result,count)| { config.primary_reads_seen.fetch_add(count,Ordering::Relaxed); result }) {
            Ok(Some(result)) => result,
            Ok(None) => {
                if let (Some(a), Some(pt)) = (accum_ref, phase_t.as_ref()) {
                    a.stream_fetch_seek_ns.fetch_add(pt.fetch_seek_ns, Ordering::Relaxed);
                    a.stream_records_ns.fetch_add(pt.records_ns, Ordering::Relaxed);
                    a.stream_process_read_ns.fetch_add(pt.process_read_ns, Ordering::Relaxed);
                    a.stream_finalize_ns.fetch_add(pt.finalize_ns, Ordering::Relaxed);
                }
                if let (Some(a), Some(t)) = (accum_ref, ts) {
                    a.streaming_ns.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
                }
                continue;
            }
            Err(e) => {
                return Err(e).with_context(||format!("Processing contig {} in MAG {}",member.ref_name,group.mag_name));
            }
        };
        if let (Some(a), Some(pt)) = (accum_ref, phase_t.as_ref()) {
            a.stream_fetch_seek_ns.fetch_add(pt.fetch_seek_ns, Ordering::Relaxed);
            a.stream_records_ns.fetch_add(pt.records_ns, Ordering::Relaxed);
            a.stream_process_read_ns.fetch_add(pt.process_read_ns, Ordering::Relaxed);
            a.stream_finalize_ns.fetch_add(pt.finalize_ns, Ordering::Relaxed);
        }
        if let (Some(a), Some(t)) = (accum_ref, ts) {
            a.streaming_ns.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
        }

        let end = (off + clen).min(mag_len);
        let n = end - off;
        for i in 0..n.min(arrays.primary_reads.len()) {
            mag_primary_reads[off + i] = arrays.primary_reads[i] as i32;
        }

        let coverage_mean = arrays.coverage_mean() as f32;
        presences.push(build_presence(&arrays, member.contig_id, &member.ref_name,
            coverage_pct, primary_count, coverage_mean));
        mapped_reads += primary_count;

        let ts = accum_ref.map(|_| std::time::Instant::now());
        let mut blob_output: Vec<(String, i64, EncodedBlob)> = Vec::new();
        let cds_index = if flags.mapping_metrics && needs_codon_annotations(&arrays, config.bar_ratio * 0.01) {
            cds_indexes.lookup(member.contig_id)
        } else { None };
        let (pkg, metrics) = add_features_from_arrays(
            &mut arrays, &member.ref_name, member.contig_id, config, is_circular, seq_type, flags,
            primary_count, repeats, cds_index.as_deref(), &mut blob_output, accum_ref,
        );
        crate::features::recycle_feature_arrays(arrays);
        contig_blobs.extend(blob_output);
        if let Some(p) = pkg { all_packaging.push(p); }
        if let Some((mis, micro, side, topo)) = metrics {
            all_misassembly.push(mis);
            all_microdiversity.push(micro);
            all_side_misassembly.push(side);
            all_topology.push(topo);
        }
        if let (Some(a), Some(t)) = (accum_ref, ts) {
            a.feature_calc_ns.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
        }
    }

    if presences.is_empty() {
        return Ok(None);
    }

    // --- MAG coverage stats from raw primary_reads accumulator ---
    let total_reads_in_mag: u64 = presences.iter().map(|p| p.read_count).sum();
    let mag_cov_stats = crate::mag_blob::compute_mag_coverage_stats_from_raw(
        &mag_primary_reads, group.mag_length, &contig_lengths_ordered, total_reads_in_mag,
    );

    Ok(Some(MagGroupResult {
        mag_name: group.mag_name.clone(),
        mag_id: group.mag_id,
        contig_blobs,
        mag_cov_stats,
        presences,
        packaging: all_packaging,
        misassembly: all_misassembly,
        microdiversity: all_microdiversity,
        side_misassembly: all_side_misassembly,
        topology: all_topology,
        mapped_reads,
    }))
}

/// Process one BAM file using streaming (single-pass, optimized).
/// Parallelizes at the contig level for samples with many contigs.
/// Returns (feature_blobs, presences, packaging, misassembly, microdiversity, side_misassembly, topology, sample_name, seq_type, total_reads, mapped_reads)
/// Per-sample result including optional MAG-level blobs.
pub struct SampleProcessResult {
    pub feature_blobs: Vec<(String, i64, crate::blob::EncodedBlob)>,
    pub presences: Vec<PresenceData>,
    pub packaging: Vec<PackagingData>,
    pub misassembly: Vec<MisassemblyData>,
    pub microdiversity: Vec<MicrodiversityData>,
    pub side_misassembly: Vec<SideMisassemblyData>,
    pub topology: Vec<TopologyData>,
    pub sample_name: String,
    pub seq_type: SequencingType,
    pub total_reads: u64,
    /// Primary reads from processed contigs (MAG filtering occurs separately).
    pub mapped_reads: u64,
    /// Total mapped reads from BAI index — non-zero even when all contigs are filtered out.
    pub bai_mapped_reads: u64,
    pub is_circular: bool,
    pub timings: Option<SampleTimings>,
    /// MAG-level coverage stats, ready to write. Empty in contig mode.
    pub mag_results: Vec<(String, i64, crate::mag_blob::MagCoverageStats)>,
}

pub fn process_sample(
    bam_path: &Path,
    flags: ModuleFlags,
    config: &ProcessConfig,
    is_circular: bool,
    repeats: &[RepeatsData],
    contig_by_name: &dyn ContigLookup,
    cds_indexes: &dyn CdsSource,
    mag_member_lookup: Option<&MagMemberLookup>,
) -> Result<SampleProcessResult> {
    process_sample_with_mag_sink(bam_path, flags, config, is_circular, repeats,
        contig_by_name, cds_indexes, mag_member_lookup, None)
}

fn process_sample_with_mag_sink(
    bam_path: &Path,
    flags: ModuleFlags,
    config: &ProcessConfig,
    is_circular: bool,
    repeats: &[RepeatsData],
    contig_by_name: &dyn ContigLookup,
    cds_indexes: &dyn CdsSource,
    mag_member_lookup: Option<&MagMemberLookup>,
    mag_sink: Option<&(dyn Fn(MagStreamMessage) -> Result<()> + Sync)>,
) -> Result<SampleProcessResult> {
    if let Some(search) = &config.terminal_repeats { search.check_error()?; }
    let sample_name = bam_path
        .file_stem()
        .unwrap_or_default()
        .to_string_lossy()
        .replace("_with_MD", "");

    let mut sample_config = config.clone();
    sample_config.sample_name = sample_name.clone();
    sample_config.primary_reads_seen = Arc::new(AtomicU64::new(0));
    let config = &sample_config;
    let time_on = config.enable_timing;
    let mut st = if time_on { Some(SampleTimings::default()) } else { None };
    if let Some(s) = st.as_mut() {
        s.sample_name = sample_name.clone();
        s.bam_path = bam_path.display().to_string();
    }

    let sample_setup::PreparedSample {
        jobs, seq_type, n_refs, unmapped_reads, bai_mapped_reads, measured_reader_mib,
    } = sample_setup::prepare(sample_setup::SetupInputs {
        bam_path, config, contig_by_name, mag_member_lookup, mag_sink,
        sample_name: &sample_name, is_circular,
    }, &mut st)?;

    // --- Phase: par_iter ---
    let accum = if time_on { Some(TimingAccum::new()) } else { None };
    let accum_ref = accum.as_ref();
    let streamed_contigs = AtomicUsize::new(0);
    let stream_error = std::sync::Mutex::new(None);
    let streamed_contigs_ref = &streamed_contigs;
    let stream_error_ref = &stream_error;
    let t_par = if time_on { Some(std::time::Instant::now()) } else { None };

    // Headers/indexes are replicated per reader. Reserve half the remaining
    // headroom for feature arrays, result batches, and writer allocations.
    let reader_workers = sample_setup::reader_workers(config, n_refs, measured_reader_mib, &sample_name, &mut st);

    // MAG mode: group jobs by MAG, process MAG-by-MAG (one BAM open per chunk).
    // Contig mode: par_chunks over individual jobs (unchanged).
    let (all_feature_blobs, all_presences, all_packaging, all_misassembly, all_microdiversity, all_side_misassembly, all_topology, _retained_mapped_reads, mag_results) = if let Some(lookup) = mag_member_lookup {
        // Group jobs into MagJobGroups
        let mut mag_groups_map: HashMap<String, MagJobGroup> = HashMap::new();
        for (tid, contig_id, ref_name, ref_length) in &jobs {
            if let Some((mag_name, mag_id, offset, mag_length)) = lookup.get(ref_name.as_str()) {
                let group = mag_groups_map.entry(mag_name.clone()).or_insert_with(|| MagJobGroup {
                    mag_name: mag_name.clone(),
                    mag_id: *mag_id,
                    mag_length: *mag_length,
                    members: Vec::new(),
                });
                group.members.push(MagContigJob {
                    tid: *tid,
                    contig_id: *contig_id,
                    ref_name: ref_name.clone(),
                    ref_length: *ref_length,
                    offset_in_mag: *offset,
                });
            }
        }
        drop(jobs); // Group members now own the selected job names.
        // Sort members within each group by offset so smooth_per_contig works correctly
        let mut mag_groups: Vec<MagJobGroup> = mag_groups_map.into_values().collect();
        for g in &mut mag_groups {
            g.members.sort_by_key(|m| m.offset_in_mag);
        }
        // Nearby reference IDs stay on the same worker instead of hash-map order.
        mag_groups.sort_unstable_by_key(|g| g.members.iter().map(|m| m.tid).min().unwrap_or(u32::MAX));

        let chunk_size = mag_groups.len().div_ceil(reader_workers).max(1);
        let mag_results_vec: Vec<MagGroupResult> = mag_groups
            .par_chunks(chunk_size.max(1))
            .flat_map_iter(|chunk| {
                let ts_open = accum_ref.map(|_| std::time::Instant::now());
                let mut bam = match IndexedReader::from_path(bam_path) {
                    Ok(b) => Some(b),
                    Err(e) => {
                        *stream_error_ref.lock().unwrap()=Some(anyhow::anyhow!("Opening BAM worker for {}: {}",bam_path.display(),e));
                        None
                    }
                };
                if let (Some(a), Some(t)) = (accum_ref, ts_open) {
                    a.bam_open_ns.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
                }

                chunk.iter().filter_map(move |group| {
                    let bam = bam.as_mut()?;
                    if stream_error_ref.lock().unwrap().is_some() { return None; }
                    let r = match process_mag_group(bam, group, seq_type, flags, config, is_circular, repeats, cds_indexes, accum_ref) {
                        Ok(Some(result))=>result, Ok(None)=>return None,
                        Err(error)=>{ *stream_error_ref.lock().unwrap()=Some(error); return None; }
                    };
                    if let Some(sink) = mag_sink {
                        streamed_contigs_ref.fetch_add(r.presences.len(), Ordering::Relaxed);
                        // Keep only cheap summaries in the sample result. The bounded
                        // channel owns and releases the large per-contig payloads.
                        let summary = MagGroupResult {
                            mag_name: r.mag_name.clone(), mag_id: r.mag_id,
                            mag_cov_stats: r.mag_cov_stats.clone(), mapped_reads: r.mapped_reads,
                            contig_blobs: vec![], presences: vec![], packaging: vec![],
                            misassembly: vec![], microdiversity: vec![], side_misassembly: vec![], topology: vec![],
                        };
                        let queue_start = accum_ref.map(|_| std::time::Instant::now());
                        let sent = sink(MagStreamMessage::Group(r));
                        if let (Some(a), Some(start)) = (accum_ref, queue_start) {
                            a.mag_queue_wait_ns.fetch_add(start.elapsed().as_nanos() as u64, Ordering::Relaxed);
                        }
                        if let Err(error) = sent {
                            *stream_error_ref.lock().unwrap() = Some(error);
                            return None;
                        }
                        Some(summary)
                    } else { Some(r) }
                })
            })
            .collect();

        if let (Some(s), Some(t)) = (st.as_mut(), t_par) {
            s.par_iter_wall = t.elapsed();
            s.n_contigs_processed = if mag_sink.is_some() { streamed_contigs.load(Ordering::Relaxed) }
                else { mag_results_vec.iter().map(|r| r.presences.len()).sum() };
        }

        let t0 = if time_on { Some(std::time::Instant::now()) } else { None };
        let mut all_blobs = Vec::new();
        let mut all_pres = Vec::new();
        let mut all_pkg = Vec::new();
        let mut all_mis = Vec::new();
        let mut all_micro = Vec::new();
        let mut all_side = Vec::new();
        let mut all_topo = Vec::new();
        let mut mapped: u64 = 0;
        let mut mag_res = Vec::new();

        for r in mag_results_vec {
            all_blobs.extend(r.contig_blobs);
            all_pres.extend(r.presences);
            all_pkg.extend(r.packaging);
            all_mis.extend(r.misassembly);
            all_micro.extend(r.microdiversity);
            all_side.extend(r.side_misassembly);
            all_topo.extend(r.topology);
            mapped += r.mapped_reads;
            mag_res.push((r.mag_name, r.mag_id, r.mag_cov_stats));
        }

        if let (Some(s), Some(t)) = (st.as_mut(), t0) {
            s.merge_results = t.elapsed();
        }

        (all_blobs, all_pres, all_pkg, all_mis, all_micro, all_side, all_topo, mapped, mag_res)
    } else {
        // Contig mode: par_chunks over individual contigs
        let chunk_size = jobs.len().div_ceil(reader_workers).max(1);
        let results: Vec<_> = jobs
            .par_chunks(chunk_size.max(1))
            .flat_map_iter(|chunk| {
                let ts_open = accum_ref.map(|_| std::time::Instant::now());
                let mut bam = match IndexedReader::from_path(bam_path) {
                    Ok(b) => Some(b),
                    Err(e) => {
                        *stream_error_ref.lock().unwrap()=Some(anyhow::anyhow!("Opening BAM worker for {}: {}",bam_path.display(),e));
                        None
                    }
                };
                if let (Some(a), Some(t)) = (accum_ref, ts_open) {
                    a.bam_open_ns.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
                }

                chunk.iter().filter_map(move |(tid, contig_id, ref_name, ref_length)| {
                    if stream_error_ref.lock().unwrap().is_some() {return None;}
                    let bam = bam.as_mut()?;
                    let tid = *tid;
                    let contig_id = *contig_id;
                    let ref_length = *ref_length;


                    let ts = accum_ref.map(|_| std::time::Instant::now());
                    let mut phase_t: Option<BamPhaseTimings> = accum_ref.map(|_| BamPhaseTimings::default());
                    let (mut arrays, coverage_pct, primary_count) = match process_contig_streaming_counted(bam, tid, ref_name, ref_length, seq_type, flags, is_circular, config.min_aligned_fraction, config.phagetermini_config.min_clipping_length, &mut phase_t).map(|(result,count)| { config.primary_reads_seen.fetch_add(count,Ordering::Relaxed); result }) {
                        Ok(Some(result)) => result,
                        Ok(None) => {
                            if let (Some(a), Some(pt)) = (accum_ref, phase_t.as_ref()) {
                                a.stream_fetch_seek_ns.fetch_add(pt.fetch_seek_ns, Ordering::Relaxed);
                                a.stream_records_ns.fetch_add(pt.records_ns, Ordering::Relaxed);
                                a.stream_process_read_ns.fetch_add(pt.process_read_ns, Ordering::Relaxed);
                                a.stream_finalize_ns.fetch_add(pt.finalize_ns, Ordering::Relaxed);
                            }
                            if let (Some(a), Some(t)) = (accum_ref, ts) {
                                a.streaming_ns.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
                            }
                            if config.min_aligned_fraction > 0.0 {
                                config.contig_drops_counter.fetch_add(1, Ordering::Relaxed);
                            }
                            return None;
                        }
                        Err(e) => {
                            *stream_error_ref.lock().unwrap()=Some(anyhow::anyhow!("Processing contig {} in {}: {}",ref_name,bam_path.display(),e));
                            return None;
                        }
                    };
                    if let (Some(a), Some(pt)) = (accum_ref, phase_t.as_ref()) {
                        a.stream_fetch_seek_ns.fetch_add(pt.fetch_seek_ns, Ordering::Relaxed);
                        a.stream_records_ns.fetch_add(pt.records_ns, Ordering::Relaxed);
                        a.stream_process_read_ns.fetch_add(pt.process_read_ns, Ordering::Relaxed);
                        a.stream_finalize_ns.fetch_add(pt.finalize_ns, Ordering::Relaxed);
                    }
                    if let (Some(a), Some(t)) = (accum_ref, ts) {
                        a.streaming_ns.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
                    }

                    let coverage_mean = arrays.coverage_mean() as f32;
                    if config.min_coverage_depth > 0.0
                        && (coverage_mean as f64) < config.min_coverage_depth
                    {
                        config.contig_drops_counter.fetch_add(1, Ordering::Relaxed);
                        crate::features::recycle_feature_arrays(arrays);
                        return None;
                    }

                    let ts = accum_ref.map(|_| std::time::Instant::now());
                    let mut feature_blobs: Vec<(String, i64, crate::blob::EncodedBlob)> = Vec::new();
                    let cds_index = if flags.mapping_metrics && needs_codon_annotations(&arrays, config.bar_ratio * 0.01) {
                        cds_indexes.lookup(contig_id)
                    } else { None };
                    let (packaging_info, metrics_info) = add_features_from_arrays(&mut arrays, ref_name, contig_id, config, is_circular, seq_type, flags, primary_count, repeats, cds_index.as_deref(), &mut feature_blobs, accum_ref);
                    let presence = build_presence(&arrays, contig_id, ref_name,
                        coverage_pct, primary_count, coverage_mean);

                    if let (Some(a), Some(t)) = (accum_ref, ts) {
                        a.feature_calc_ns.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
                    }

                    crate::features::recycle_feature_arrays(arrays);
                    Some((feature_blobs, presence, packaging_info, metrics_info, primary_count))
                })
            })
            .collect();

        if let (Some(s), Some(t)) = (st.as_mut(), t_par) {
            s.par_iter_wall = t.elapsed();
            s.n_contigs_processed = results.len();
        }

        let t0 = if time_on { Some(std::time::Instant::now()) } else { None };
        let mut all_blobs: Vec<(String, i64, crate::blob::EncodedBlob)> = Vec::new();
        let mut all_pres = Vec::new();
        let mut all_pkg = Vec::new();
        let mut all_mis = Vec::new();
        let mut all_micro = Vec::new();
        let mut all_side = Vec::new();
        let mut all_topo = Vec::new();
        let mut mapped: u64 = 0;

        for (blobs, presence, packaging, metrics, primary_count) in results {
            all_blobs.extend(blobs);
            all_pres.push(presence);
            mapped += primary_count;
            if let Some(pkg) = packaging {
                all_pkg.push(pkg);
            }
            if let Some((mis, micro, side, topo)) = metrics {
                all_mis.push(mis);
                all_micro.push(micro);
                all_side.push(side);
                all_topo.push(topo);
            }
        }

        if let (Some(s), Some(t)) = (st.as_mut(), t0) {
            s.merge_results = t.elapsed();
        }

        (all_blobs, all_pres, all_pkg, all_mis, all_micro, all_side, all_topo, mapped, vec![])
    };

    for (_,_,blob) in &all_feature_blobs { blob.ensure_valid()?; }
    if let Some(error) = stream_error.into_inner().unwrap() { return Err(error); }
    let mapped_reads = config.primary_reads_seen.load(Ordering::Relaxed);
    let total_reads = mapped_reads + unmapped_reads;

    if let Some(s) = st.as_mut() {
        s.total_reads = total_reads;
        if let Some(a) = accum.as_ref() {
            s.bam_open_ns = a.bam_open_ns.load(Ordering::Relaxed);
            s.streaming_ns = a.streaming_ns.load(Ordering::Relaxed);
            s.feature_calc_ns = a.feature_calc_ns.load(Ordering::Relaxed);
            s.mag_queue_wait_ns = a.mag_queue_wait_ns.load(Ordering::Relaxed);
            s.sparse_encode_ns = a.sparse_encode_ns.load(Ordering::Relaxed);
            s.dense_encode_ns = a.dense_encode_ns.load(Ordering::Relaxed);
            s.stream_fetch_seek_ns = a.stream_fetch_seek_ns.load(Ordering::Relaxed);
            s.stream_records_ns = a.stream_records_ns.load(Ordering::Relaxed);
            s.stream_process_read_ns = a.stream_process_read_ns.load(Ordering::Relaxed);
            s.stream_finalize_ns = a.stream_finalize_ns.load(Ordering::Relaxed);
        }
    }

    if let Some(search) = &config.terminal_repeats {
        search.check_error()?;
        let phases = search.finish_sample(&sample_name);
        if let Some(timing) = st.as_mut() { timing.terminal = phases; }
    }
    cds_indexes.check_error()?;
    Ok(SampleProcessResult {
        feature_blobs: all_feature_blobs,
        presences: all_presences,
        packaging: all_packaging,
        misassembly: all_misassembly,
        microdiversity: all_microdiversity,
        side_misassembly: all_side_misassembly,
        topology: all_topology,
        sample_name,
        seq_type,
        total_reads,
        mapped_reads,
        bai_mapped_reads,
        is_circular,
        timings: st,
        mag_results,
    })
}

/// Run processing on all BAM files.
pub fn run_all_samples(
    genbank_path: &Path,
    assembly_path: &Path,
    bam_files: &[PathBuf],
    output_db: &Path,
    modules: &[String],
    config: &ProcessConfig,
    create_indexes: bool,
    extend_db: &Path,
    command_line: &str,
) -> Result<ProcessResult> {
    pipeline::run(pipeline::RunInputs {
        genbank_path, assembly_path, bam_files, output_db, modules, config,
        create_indexes, extend_db, command_line,
    })
}


fn mag_coverage_fails(af: f64, mean: f64, min_af: f64, min_mean: f64) -> bool {
    (min_af > 0.0 && af < min_af) || (min_mean > 0.0 && mean < min_mean)
}

/// Holds processed sample data ready for database writing.
struct SampleResult {
    sample_name: String,
    sequencing_type: SequencingType,
    total_reads: u64,
    mapped_reads: u64,
    bai_mapped_reads: u64,
    is_circular: bool,
    /// Compressed BLOB data: Vec<(feature_name, contig_name, encoded_blob)>
    feature_blobs: Vec<(String, i64, crate::blob::EncodedBlob)>,
    presences: Vec<PresenceData>,
    packaging: Vec<PackagingData>,
    misassembly: Vec<MisassemblyData>,
    microdiversity: Vec<MicrodiversityData>,
    side_misassembly: Vec<SideMisassemblyData>,
    topology: Vec<TopologyData>,
    timings: Option<SampleTimings>,
    /// MAG-level coverage stats ready to write. Empty in contig mode.
    mag_results: MagResultVec,
}

fn process_samples_parallel(
    bam_files: &[PathBuf],
    contigs: &[ContigInfo],
    flags: ModuleFlags,
    config: &ProcessConfig,
    circularity_map: &HashMap<PathBuf, bool>,
    db_writer: DbWriter,
    repeats: &[RepeatsData],
    annotations: Vec<FeatureAnnotation>,
    output_db: &Path,
    timing_file: Option<fs::File>,
    pre_timings: PreSampleTimings,
    mag_contig_map: &[(String, Vec<String>)],
    run_start: std::time::Instant,
    create_indexes: bool,
) -> Result<ProcessResult> {
    sample_scheduling::process(
        sample_scheduling::RunInputs { bam_files, contigs, flags, config, circularity_map,
            repeats, output_db, mag_contig_map, run_start, create_indexes },
        sample_scheduling::RunData { db_writer, annotations, timing_file, pre_timings },
    )
}

enum MagStreamMessage {
    Start { sample_name: String, seq_type: SequencingType, is_circular: bool },
    Group(MagGroupResult),
}

/// Process samples one at a time. Contig view writes after processing; MAG
/// view overlaps per-MAG work with a bounded database-writing queue.
fn process_samples_sequential(
    bam_files: &[PathBuf],
    contigs: &[ContigInfo],
    flags: ModuleFlags,
    config: &ProcessConfig,
    circularity_map: &HashMap<PathBuf, bool>,
    db_writer: DbWriter,
    is_tty: bool,
    repeats: &[RepeatsData],
    annotations: Vec<FeatureAnnotation>,
    _output_db: &Path,
    timing_file: Option<fs::File>,
    pre_timings: PreSampleTimings,
    mag_contig_map: &[(String, Vec<String>)],
    run_start: std::time::Instant,
    create_indexes: bool,
) -> Result<ProcessResult> {
    sample_sequential::process(
        sample_scheduling::RunInputs { bam_files, contigs, flags, config, circularity_map,
            repeats, output_db: _output_db, mag_contig_map, run_start, create_indexes },
        sample_scheduling::RunData { db_writer, annotations, timing_file, pre_timings },
        is_tty,
    )
}

/// Snapshot after sample-local payloads are released. RSS includes reusable
/// buffers, bounded caches, DuckDB residency, and concurrent work in parallel mode.
#[cfg(test)]
mod mag_processing_tests {
    use crate::gc_content::GCParams;
    use crate::processing_phage_packaging::PhageTerminiConfig;
    use super::*;
    use rust_htslib::bam::{self, header::HeaderRecord};

    #[test]
    fn blast_scopes_parse_and_classify_reference_searches() {
        for (name, mode, general) in [
            ("none", BlastMode::None, false),
            ("termini", BlastMode::Termini, false),
            ("contig", BlastMode::Contig, true),
            ("mag", BlastMode::Mag, true),
            ("all", BlastMode::All, true),
        ] {
            assert_eq!(BlastMode::parse(name).unwrap(), mode);
            assert_eq!(mode.as_str(), name);
            assert_eq!(mode.reference_search(), general);
        }
        assert!(BlastMode::parse("mags").is_err());
    }

    fn config(min_af: f64, min_cov: f64) -> ProcessConfig {
        ProcessConfig {
            threads: 1, min_aligned_fraction: min_af, min_coverage_depth: min_cov,
            bar_ratio: 10.0, sequencing_type: Some(SequencingType::ShortSingle),
            phagetermini_config: PhageTerminiConfig::default(), gc_params: GCParams::default(),
            variation_percentage: 0.0, min_occurrences: 2, enable_timing: true,
            blast: BlastMode::None, sample_name: String::new(), primary_reads_seen: Arc::new(AtomicU64::new(0)), terminal_repeats: None, view_mode: ViewMode::Mag,
            mag_manifest: vec![], contig_drops_counter: Arc::new(AtomicUsize::new(0)),
        }
    }

    fn fixture() -> (tempfile::TempDir, PathBuf, MagJobGroup) {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("reads.bam");
        let mut header = bam::Header::new();
        header.push_record(HeaderRecord::new(b"HD").push_tag(b"SO", "coordinate"));
        for name in ["a", "b", "absent"] {
            header.push_record(HeaderRecord::new(b"SQ").push_tag(b"SN", name).push_tag(b"LN", 100));
        }
        let view = bam::HeaderView::from_header(&header);
        let mut writer = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
        for line in [
            "r1\t0\ta\t1\t60\t10M5N5M\t*\t0\t0\tAAAAAAAAAAAAAAA\t*\tMD:Z:15",
            "sec\t256\ta\t1\t60\t50M\t*\t0\t0\t*\t*\tMD:Z:50",
            "supp\t2048\ta\t1\t60\t50M\t*\t0\t0\t*\t*\tMD:Z:50",
            "r2\t0\tb\t1\t60\t10M2D8M\t*\t0\t0\tAAAAAAAAAAAAAAAAAA\t*\tMD:Z:10^AA8",
        ] {
            writer.write(&bam::Record::from_sam(&view, line.as_bytes()).unwrap()).unwrap();
        }
        drop(writer);
        bam::index::build(&path, None, bam::index::Type::Bai, 1).unwrap();
        let group = MagJobGroup {
            mag_name: "mag".into(), mag_id: 1, mag_length: 300,
            // Absent member has no job, but contributes to the full MAG denominator.
            members: ["a", "b"].iter().enumerate().map(|(tid, name)| MagContigJob {
                tid: tid as u32, contig_id: tid as i64 + 1, ref_name: name.to_string(),
                ref_length: 100, offset_in_mag: tid as u32 * 100,
            }).collect(),
        };
        (directory, path, group)
    }

    #[test]
    fn whole_sample_primary_counts_survive_coverage_filtering() {
        let (_directory,path,_group)=fixture();
        let mut configuration=config(99.0,0.0);configuration.view_mode=ViewMode::Contig;
        let names=HashMap::from([("a",0usize),("b",1usize),("absent",2usize)]);
        let result=process_sample(&path,ModuleFlags::from_modules(&["Coverage".into()]),&configuration,false,&[],&names,&HashMap::new(),None).unwrap();
        assert!(result.presences.is_empty());
        assert_eq!((result.total_reads,result.mapped_reads),(2,2));
        assert_eq!(result.bai_mapped_reads,4);
    }

    #[test]
    fn database_lookup_resolves_actual_ids_independent_of_vector_order() {
        let directory=tempfile::tempdir().unwrap();let path=directory.path().join("ids.db");
        let contigs=vec![ContigInfo{name:"a".into(),aliases:vec![],length:100,sequence:None},ContigInfo{name:"b".into(),aliases:vec![],length:100,sequence:None}];
        let writer=DbWriter::create(&path,&contigs,&[],&[],true,false).unwrap();
        writer.lock_conn().unwrap().execute("UPDATE Contig SET Contig_id=7 WHERE Contig_name='b'",[]).unwrap();drop(writer);
        let writer=DbWriter::open(&path,&[],&[],&[],true).unwrap();
        let reordered=vec![contigs[1].clone(),contigs[0].clone()];
        let lookup=database_contig_lookup(&reordered,&writer).unwrap();
        assert_eq!(lookup.find("a"),Some((1,1)));assert_eq!(lookup.find("b"),Some((0,7)));
    }

    #[test]
    fn accumulator_matches_indexed_reader_when_records_cross_contig_boundaries() {
        use rust_htslib::bam::Read;
        let (_directory, path, group) = fixture();
        let flags = ModuleFlags::from_modules(&["Coverage".into(), "Misalignment".into(), "RNA".into()]);
        let mut sequential = bam::Reader::from_path(&path).unwrap();
        let records = sequential.records().collect::<std::result::Result<Vec<_>, _>>().unwrap();
        let mut indexed = IndexedReader::from_path(&path).unwrap();
        let (mut cigar, mut sequence) = (Vec::new(), Vec::new());
        for tid in 0..3 {
            let mut accumulator = crate::bam_reader::ContigAccumulator::new(100,
                SequencingType::ShortSingle, flags, false, 5, false);
            for record in records.iter().filter(|r| r.tid() == tid) {
                accumulator.consume_record(record, &mut cigar, &mut sequence);
            }
            let actual = accumulator.finish(0.0, &mut None);
            let expected = process_contig_streaming(&mut indexed, tid as u32, "fixture", 100,
                SequencingType::ShortSingle, flags, false, 0.0, 5, &mut None).unwrap();
            match (actual, expected) {
                (Some((mut actual, actual_af, actual_reads)), Some((mut expected, expected_af, expected_reads))) => {
                    assert_eq!((actual_af, actual_reads), (expected_af, expected_reads));
                    let (mut actual_blobs, mut expected_blobs) = (Vec::new(), Vec::new());
                    for (arrays, output) in [(&mut actual, &mut actual_blobs), (&mut expected, &mut expected_blobs)] {
                        add_features_from_arrays(arrays, &group.members[tid as usize].ref_name,
                            tid as i64 + 1, &config(0.0, 0.0), false, SequencingType::ShortSingle,
                            flags, actual_reads, &[], None, output, None);
                    }
                    assert_eq!(actual_blobs.len(), expected_blobs.len());
                    for (a, e) in actual_blobs.iter().zip(&expected_blobs) {
                        assert_eq!((&a.0, a.1, &a.2.zoom, &a.2.chunks), (&e.0, e.1, &e.2.zoom, &e.2.chunks));
                    }
                    crate::features::recycle_feature_arrays(actual);
                    crate::features::recycle_feature_arrays(expected);
                }
                (None, None) => {}
                _ => panic!("Accumulator and indexed reader disagree for reference {tid}"),
            }
        }
    }

    #[test]
    fn selective_recycled_arrays_preserve_encoded_features() {
        for modules in [
            vec!["Coverage"], vec!["Coverage", "Misalignment"], vec!["Coverage", "RNA"],
            vec!["Coverage", "Phage termini"], vec!["Coverage", "Paired-reads"], vec!["Coverage", "Long-reads"],
        ] {
            let flags = ModuleFlags::from_modules(&modules.iter().map(|s| s.to_string()).collect::<Vec<_>>());
            let seq_type = if flags.long_read_metrics { SequencingType::Long }
                else if flags.paired_read_metrics { SequencingType::ShortPaired }
                else { SequencingType::ShortSingle };
            let mut selected = FeatureArrays::for_modules(100, flags);
            for len in [100, 120, 80] {
                selected.reset(len, flags);
                let mut full = FeatureArrays::new(len);
                let cigar = vec![(b'S' as u32, 5), (b'M' as u32, 10), (b'I' as u32, 2),
                    (b'M' as u32, 3), (b'D' as u32, 2), (b'M' as u32, 5), (b'S' as u32, 4)];
                for arrays in [&mut full, &mut selected] {
                    for _ in 0..2 {
                        crate::features::process_read(arrays, 3, 23, 29, 20, true, true, false,
                            false, false, false, false, &cigar, Some(b"13^AA5"), &vec![b'A'; 29],
                            60, seq_type, flags, false, 5);
                    }
                    if flags.phagetermini { arrays.finalize_strands(seq_type); }
                }
                assert_eq!(full.primary_reads, selected.primary_reads);
                assert_eq!(selected.coverage_median_and_trimmed_mean(0.05),
                    (full.coverage_median(), full.coverage_trimmed_mean(0.05)));
                let mut expected = Vec::new();
                let mut actual = Vec::new();
                add_features_from_arrays(&mut full, "a", 1, &config(0.0, 0.0), false,
                    seq_type, flags, 2, &[], None, &mut expected, None);
                add_features_from_arrays(&mut selected, "a", 1, &config(0.0, 0.0), false,
                    seq_type, flags, 2, &[], None, &mut actual, None);
                assert_eq!(actual.len(), expected.len());
                for (actual, expected) in actual.iter().zip(&expected) {
                    assert_eq!((&actual.0, actual.1, &actual.2.zoom, &actual.2.chunks),
                        (&expected.0, expected.1, &expected.2.zoom, &expected.2.chunks));
                }
                if !flags.phagetermini { assert!(selected.reads_starts.is_empty()); }
                if !flags.paired_read_metrics { assert!(selected.sum_insert_sizes.is_empty()); }
            }
        }
    }

    #[test]
    fn failed_mag_sink_is_reported_to_the_sample_caller() {
        let (_directory, path, _group) = fixture();
        let flags = ModuleFlags::from_modules(&["Coverage".into()]);
        let names = HashMap::from([("a", 0), ("b", 1), ("absent", 2)]);
        let lookup = HashMap::from([
            ("a".into(), ("mag".into(), 1, 0, 300)),
            ("b".into(), ("mag".into(), 1, 100, 300)),
        ]);
        let sink = |message| match message {
            MagStreamMessage::Start { .. } => Ok(()),
            MagStreamMessage::Group(_) => anyhow::bail!("injected writer failure"),
        };
        let result = process_sample_with_mag_sink(&path, flags, &config(0.0, 0.0), false,
            &[], &names, &HashMap::new(), Some(&lookup), Some(&sink));
        assert!(result.err().unwrap().to_string().contains("injected writer failure"));
    }

    #[test]
    fn streamed_mag_database_matches_collected_database() {
        for threshold in [0.0, 11.7, 20.0] {
            let (directory, path, _group) = fixture();
            let contigs: Vec<_> = ["a", "b", "absent"].iter().map(|name| ContigInfo {
                name: name.to_string(), aliases: vec![], length: 100, sequence: None,
            }).collect();
            let baseline = DbWriter::create(&directory.path().join("baseline.db"), &contigs, &[], &[], true, true).unwrap();
            let streamed = DbWriter::create(&directory.path().join("streamed.db"), &contigs, &[], &[], true, true).unwrap();
            let mags = vec![("mag".into(), vec!["a".into(), "b".into(), "absent".into()])];
            baseline.write_mags(&mags).unwrap();
            streamed.write_mags(&mags).unwrap();
            let lookup = crate::mag_blob::build_mag_member_lookup(&baseline).unwrap();
            let names = HashMap::from([("a", 0), ("b", 1), ("absent", 2)]);
            let flags = ModuleFlags::from_modules(&["Coverage".into(), "Misalignment".into()]);
            let cfg = config(threshold, 0.0);
            let expected = process_sample(&path, flags, &cfg, false, &[], &names, &HashMap::new(), Some(&lookup)).unwrap();
            let (drop, _) = filter_failing_mags(&expected.presences, &mags, &expected.mag_results, threshold, 0.0);
            let data = apply_mag_filter(&drop, &mags, expected.presences, expected.packaging,
                expected.misassembly, expected.microdiversity, expected.side_misassembly, expected.topology,
                expected.feature_blobs, expected.mag_results);
            let (total,mapped)=(expected.total_reads,expected.mapped_reads);
            let id = baseline.insert_sample(&expected.sample_name, expected.seq_type.as_str(), total, mapped, false).unwrap();
            if !data.0.is_empty() {
                baseline.write_sample_data(&expected.sample_name, &data.0, &data.1, &data.2, &data.3,
                    &data.4, &data.5, &data.6, false).unwrap();
                let conn = baseline.lock_conn().unwrap();
                baseline.write_mag_coverages(&conn, id, &data.7).unwrap();
            }
            let (actual, writes) = process_mag_sample_streamed(&path, flags, &cfg, false, &[],
                &names, &HashMap::new(), &lookup, &streamed).unwrap();
            assert!(actual.presences.is_empty() && actual.feature_blobs.is_empty());
            assert_eq!(writes.coverage_rows, data.0.len());
            for table in ["Sample", "Coverage", "Misassembly", "Microdiversity", "Side_misassembly",
                "Topology", "Feature_blob", "Feature_blob_chunk", "MAG_coverage"] {
                let rows = |writer: &DbWriter| {
                    let conn = writer.lock_conn().unwrap();
                    let mut stmt = conn.prepare(&format!("SELECT CAST(to_json(t) AS VARCHAR) AS row FROM {table} t ORDER BY row")).unwrap();
                    stmt.query_map([], |row| row.get::<_, String>(0)).unwrap()
                        .collect::<duckdb::Result<Vec<_>>>().unwrap()
                };
                assert_eq!(rows(&baseline), rows(&streamed), "table {table}, threshold {threshold}");
            }
        }
    }

    #[test]
    fn bam_order_does_not_change_mag_coordinate_offsets() {
        let (_directory, path, mut group) = fixture();
        group.members[0].offset_in_mag = 100;
        group.members[1].offset_in_mag = 0;
        group.members.sort_by_key(|m| m.offset_in_mag);
        assert_eq!(group.members[0].tid, 1);
        let order = mag_members_in_bam_order(&group);
        assert_eq!((order[0].tid, order[0].offset_in_mag), (0, 100));
        let mut bam = IndexedReader::from_path(&path).unwrap();
        let flags = ModuleFlags::from_modules(&["Coverage".into()]);
        let result = process_mag_group(&mut bam, &group, SequencingType::ShortSingle, flags,
            &config(0.0, 0.0), false, &[], &HashMap::new(), None).unwrap().unwrap();
        assert_eq!(result.mag_cov_stats.aligned_fraction_pct_x10, 117);
        assert_eq!(result.mag_cov_stats.coverage_mean_x10, 1);
    }

    #[test]
    fn mag_thresholds_filter_completed_results_at_scaled_boundary() {
        let (_directory, path, group) = fixture();
        let flags = ModuleFlags::from_modules(&["Coverage".into(), "Misalignment".into()]);
        let mut bam = IndexedReader::from_path(&path).unwrap();
        let baseline = process_mag_group(&mut bam, &group, SequencingType::ShortSingle, flags,
            &config(0.0, 0.0), false, &[], &HashMap::new(), None).unwrap().unwrap();
        assert_eq!(baseline.mag_cov_stats.read_count, 2);
        assert_eq!(baseline.mag_cov_stats.aligned_fraction_pct_x10, 117); // 35/300 bp -> 11.7%
        assert_eq!(baseline.mag_cov_stats.coverage_mean_x10, 1); // 35/300 -> 0.1x after rounding
        assert!(!baseline.contig_blobs.is_empty());
        for (af, cov, rejected) in [(11.7, 0.1, false), (11.71, 0.0, true), (0.0, 0.11, true)] {
            let result = process_mag_group(&mut bam, &group, SequencingType::ShortSingle, flags,
                &config(af, cov), false, &[], &HashMap::new(), None).unwrap().unwrap();
            // Thresholds no longer bypass full processing or encoding.
            assert_eq!(result.mapped_reads, baseline.mapped_reads);
            assert_eq!(result.misassembly.len(), baseline.misassembly.len());
            assert_eq!(result.microdiversity.len(), baseline.microdiversity.len());
            assert_eq!(result.presences.len(), baseline.presences.len());
            assert_eq!(result.contig_blobs.len(), baseline.contig_blobs.len());
            for (actual, expected) in result.contig_blobs.iter().zip(&baseline.contig_blobs) {
                assert_eq!((&actual.0, actual.1, &actual.2.zoom, &actual.2.chunks),
                    (&expected.0, expected.1, &expected.2.zoom, &expected.2.chunks));
            }
            let (drop, count) = filter_failing_mags(&result.presences,
                &[("mag".into(), vec!["a".into(), "b".into(), "absent".into()])],
                &vec![(result.mag_name, result.mag_id, result.mag_cov_stats)], af, cov);
            assert_eq!(count, usize::from(rejected));
            assert_eq!(drop.len(), if rejected { 3 } else { 0 });
        }
    }


}

#[cfg(test)]
mod reader_budget_tests {
    use super::bam_reader_worker_limit;
    #[test]
    fn large_headers_and_low_headroom_bound_reader_count() {
        assert_eq!(bam_reader_worker_limit(20, 7_228_544, 3530, 273 * 1024, 62_589), 20);
        assert_eq!(bam_reader_worker_limit(20, 10_631_709, 4000, 273 * 1024, 72 * 1024), 13);
        assert_eq!(bam_reader_worker_limit(20, 10_631_709, 4000, 136 * 1024, 72 * 1024), 3);
        assert_eq!(bam_reader_worker_limit(20, 10_631_709, 4000, 136 * 1024, 100 * 1024), 1);
        assert_eq!(bam_reader_worker_limit(20, 100, 64, 136 * 1024, 1024), 20);
        assert_eq!(bam_reader_worker_limit(1, 10_631_709, 4000, 136 * 1024, 72 * 1024), 1);
        assert_eq!(bam_reader_worker_limit(20, 100, 64, 1024, 2048), 1);
        assert_eq!(bam_reader_worker_limit(0, 100, 64, 136 * 1024, 1024), 1);
    }
}
