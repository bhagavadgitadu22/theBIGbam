//! Per-contig feature encoding and derived metric calculation.

use super::config::ProcessConfig;
use super::diagnostics::TimingAccum;
use crate::compress::Run;
use crate::features::{CdsIndex, FeatureArrays, ModuleFlags};
use crate::processing_completeness::compute_all_metrics;
use crate::types::{
    MicrodiversityData, MisassemblyData, PackagingData, RepeatsData, SequencingType,
    SideMisassemblyData, TopologyData,
};
use std::sync::atomic::Ordering;

mod packaging;
use packaging::{build_dtr_regions, process_packaging, select_repeat_evidence};

mod encoding;
use encoding::{encode_coverage, encode_long_reads, encode_mapping, encode_paired, encode_rna};

/// Encode features from FeatureArrays into BLOB format and compute metrics.
/// Returns a tuple of:
/// - Optional packaging data for phagetermini module (includes all termini with filtering metadata)
/// - Optional metric structs (misassembly, microdiversity, side_misassembly, topology)
pub(super) fn add_features_from_arrays(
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
) -> (
    Option<PackagingData>,
    Option<(
        MisassemblyData,
        MicrodiversityData,
        SideMisassemblyData,
        TopologyData,
    )>,
) {
    process_features(
        &FeatureInput {
            arrays,
            config,
            contig_name,
            contig_id,
            is_circular,
            seq_type,
            flags,
            primary_count,
            cds_index,
            timing,
        },
        repeats,
        blob_output,
    )
}

fn clipping_statistics(lengths: &[Vec<u32>]) -> LengthStatistics {
    let counts: Vec<f64> = lengths.iter().map(|v| v.len() as f64).collect();
    let means: Vec<f64> = lengths
        .iter()
        .map(|v| {
            if v.is_empty() {
                0.0
            } else {
                v.iter().map(|&x| x as f64).sum::<f64>() / v.len() as f64
            }
        })
        .collect();
    let medians: Vec<f64> = lengths
        .iter()
        .map(|v| {
            if v.is_empty() {
                0.0
            } else {
                let mut s = v.clone();
                s.sort_unstable();
                s[s.len() / 2] as f64
            }
        })
        .collect();
    let stds: Vec<f64> = lengths
        .iter()
        .map(|v| {
            if v.len() <= 1 {
                0.0
            } else {
                let mean = v.iter().map(|&x| x as f64).sum::<f64>() / v.len() as f64;
                let var = v
                    .iter()
                    .map(|&x| {
                        let d = x as f64 - mean;
                        d * d
                    })
                    .sum::<f64>()
                    / v.len() as f64;
                var.sqrt()
            }
        })
        .collect();
    LengthStatistics {
        counts,
        means,
        medians,
        stds,
    }
}

struct FeatureInput<'a> {
    arrays: &'a FeatureArrays,
    config: &'a ProcessConfig,
    contig_name: &'a str,
    contig_id: i64,
    is_circular: bool,
    seq_type: SequencingType,
    flags: ModuleFlags,
    primary_count: u64,
    cds_index: Option<&'a CdsIndex>,
    timing: Option<&'a TimingAccum>,
}

impl FeatureInput<'_> {
    fn encode_dense_blob(
        &self,
        values: &[i32],
        scale: crate::types::ValueScale,
        len: u32,
    ) -> crate::blob::EncodedBlob {
        let started = self.timing.map(|_| std::time::Instant::now());
        let encoded = crate::blob::encode_dense_blob(values, scale, len);
        if let (Some(timing), Some(started)) = (self.timing, started) {
            timing
                .dense_encode_ns
                .fetch_add(started.elapsed().as_nanos() as u64, Ordering::Relaxed);
        }
        encoded
    }
    fn encode_sparse_blob(
        &self,
        positions: &[u32],
        values: &[i32],
        metadata: Option<&[crate::blob::EventMeta]>,
        flags: crate::blob::MetadataFlags,
        scale: crate::types::ValueScale,
        len: u32,
    ) -> crate::blob::EncodedBlob {
        let started = self.timing.map(|_| std::time::Instant::now());
        let encoded =
            crate::blob::encode_sparse_blob(positions, values, metadata, flags, scale, len);
        if let (Some(timing), Some(started)) = (self.timing, started) {
            timing
                .sparse_encode_ns
                .fetch_add(started.elapsed().as_nanos() as u64, Ordering::Relaxed);
        }
        encoded
    }
    fn filter_sparse(&self, counts: &[f64], coverage: &[f64], scale: f64) -> (Vec<u32>, Vec<i32>) {
        let mut positions = Vec::new();
        let mut values = Vec::new();
        let n = counts.len().min(coverage.len());
        for i in 0..n {
            let val = counts[i];
            let cov = coverage[i];
            if val >= cov * (self.config.bar_ratio * 0.01)
                && val >= self.config.min_occurrences as f64
            {
                positions.push(i as u32);
                values.push((val / cov * scale).round() as i32);
            }
        }
        (positions, values)
    }
}

fn process_features(
    input: &FeatureInput<'_>,
    repeats: &[RepeatsData],
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) -> (
    Option<PackagingData>,
    Option<(
        MisassemblyData,
        MicrodiversityData,
        SideMisassemblyData,
        TopologyData,
    )>,
) {
    let evidence = select_repeat_evidence(input, repeats);
    let dtr_regions = build_dtr_regions(input, evidence.as_slice());
    let (left_clip_runs, right_clip_runs) = encode_signals(input, blob_output);
    let packaging = if input.flags.phagetermini {
        process_packaging(input, &dtr_regions, blob_output)
    } else {
        None
    };
    let metrics = compute_metrics(input, &left_clip_runs, &right_clip_runs);
    (packaging, metrics)
}

fn encode_signals(
    input: &FeatureInput<'_>,
    blob_output: &mut Vec<(String, i64, crate::blob::EncodedBlob)>,
) -> (Vec<Run>, Vec<Run>) {
    use crate::types::get_value_scale;
    let arrays = input.arrays;
    let config = input.config;
    let flags = input.flags;
    let seq_type = input.seq_type;
    // Coverage (always compress self-referentially)
    let needs_relative_coverage =
        flags.mapping_metrics || (flags.paired_read_metrics && seq_type.is_short_paired());
    let primary_reads_f64: Vec<f64> = if needs_relative_coverage {
        arrays.primary_reads.iter().map(|&x| x as f64).collect()
    } else {
        Vec::new()
    };
    if flags.coverage {
        encode_coverage(input, blob_output);
    }

    // These summaries/runs belong to Misalignment outputs. Phage inference uses
    // raw clipping and terminal-event lengths directly in packaging.rs.
    let (left_clip_runs, right_clip_runs) = if flags.mapping_metrics {
        let left = clipping_statistics(&arrays.left_clipping_lengths);
        let right = clipping_statistics(&arrays.right_clipping_lengths);
        let runs = (
            left.clip_runs(&primary_reads_f64, "left_clippings", config.bar_ratio),
            right.clip_runs(&primary_reads_f64, "right_clippings", config.bar_ratio),
        );
        encode_mapping(
            input,
            &primary_reads_f64,
            blob_output,
            get_value_scale("mismatches").multiplier(),
            left.as_slices(),
            right.as_slices(),
        );
        runs
    } else {
        (Vec::new(), Vec::new())
    };

    // RNA module
    if flags.rna {
        encode_rna(input, blob_output);
    }

    // Paired-reads module
    if flags.paired_read_metrics && seq_type.is_short_paired() {
        encode_paired(input, &primary_reads_f64, blob_output);
    }

    // Long-reads module
    if flags.long_read_metrics && seq_type.is_long() {
        encode_long_reads(input, blob_output);
    }

    (left_clip_runs, right_clip_runs)
}

fn compute_metrics(
    input: &FeatureInput<'_>,
    left_clip_runs: &[Run],
    right_clip_runs: &[Run],
) -> Option<(
    MisassemblyData,
    MicrodiversityData,
    SideMisassemblyData,
    TopologyData,
)> {
    let arrays = input.arrays;
    let flags = input.flags;
    let contig_name = input.contig_name;
    let contig_id = input.contig_id;
    let contig_length = arrays.ref_length();
    let is_circular = input.is_circular;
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

    metrics_result
}

struct LengthStatistics {
    counts: Vec<f64>,
    means: Vec<f64>,
    medians: Vec<f64>,
    stds: Vec<f64>,
}
impl LengthStatistics {
    fn as_slices(&self) -> (&[f64], &[f64], &[f64], &[f64]) {
        (&self.counts, &self.means, &self.medians, &self.stds)
    }
    fn clip_runs(&self, coverage: &[f64], feature: &str, bar_ratio: f64) -> Vec<Run> {
        crate::compress::compress_signal_with_reference(
            &self.counts,
            Some(coverage),
            crate::types::get_plot_type(feature),
            bar_ratio,
            bar_ratio,
        )
    }
}
