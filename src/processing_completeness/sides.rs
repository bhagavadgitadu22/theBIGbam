//! Clipping at contig ends and misjoint mate summaries.

use super::statistics::compute_median;
use crate::compress::Run;
use crate::types::SideMisassemblyData;

pub(super) fn compute(
    left_clipping_lengths: &[Vec<u32>],
    right_clipping_lengths: &[Vec<u32>],
    primary_reads: &[u64],
    contig_name: &str,
    contig_id: i64,
    contig_length: usize,
    contig_end_mates_mapped_on_another_contig: u64,
    left_clip_runs: &[Run],
    right_clip_runs: &[Run],
) -> SideMisassemblyData {
    // === Side misassembly ===
    // Find left-side clipping events where median clipped length > distance to start AND prevalence ≥ 50%
    let left_result = left_collapse(left_clip_runs, left_clipping_lengths, primary_reads);

    let right_result = right_collapse(
        right_clip_runs,
        right_clipping_lengths,
        primary_reads,
        contig_length,
    );

    let contig_end_misjoint = if contig_end_mates_mapped_on_another_contig > 0 {
        Some(contig_end_mates_mapped_on_another_contig)
    } else {
        None
    };

    let collapse_scale = 100.0
        * crate::types::get_column_scale("Side_misassembly", "Contig_start_collapse_percentage");
    let side = SideMisassemblyData {
        contig_id,
        contig_name: contig_name.to_string(),
        coverage_first_position: primary_reads.first().copied().unwrap_or(0),
        contig_start_collapse_percentage: left_result
            .map(|(p, _, _)| (p * collapse_scale).round() as i32),
        contig_start_collapse_bp: left_result.map(|(_, _, m)| m),
        contig_start_expansion_bp: left_result.map(|(_, d, _)| d),
        coverage_last_position: primary_reads.last().copied().unwrap_or(0),
        contig_end_collapse_percentage: right_result
            .map(|(p, _, _)| (p * collapse_scale).round() as i32),
        contig_end_collapse_bp: right_result.map(|(_, _, m)| m),
        contig_end_expansion_bp: right_result.map(|(_, d, _)| d),
        contig_end_misjoint_mates: contig_end_misjoint,
    };

    side
}

fn left_collapse(
    runs: &[Run],
    lengths: &[Vec<u32>],
    primary_reads: &[u64],
) -> Option<(f64, i32, i32)> {
    runs.iter()
        .filter_map(|run| {
            let pos = (run.start_pos - 1) as usize;
            let distance_to_start = run.start_pos - 1;
            let min_missing = if pos < lengths.len() {
                compute_median(&lengths[pos]) as i32
            } else {
                0
            };
            if min_missing > distance_to_start {
                let clipping_count = run.value as f64;
                let coverage = primary_reads.get(pos).copied().unwrap_or(0) as f64;
                let prevalence = if coverage > 0.0 {
                    clipping_count / coverage
                } else {
                    0.0
                };
                if prevalence >= 0.5 {
                    Some((prevalence, distance_to_start, min_missing))
                } else {
                    None
                }
            } else {
                None
            }
        })
        .max_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal))
}

fn right_collapse(
    runs: &[Run],
    lengths: &[Vec<u32>],
    primary_reads: &[u64],
    contig_length: usize,
) -> Option<(f64, i32, i32)> {
    runs.iter()
        .filter_map(|run| {
            let pos = (run.start_pos - 1) as usize;
            let distance_to_end = contig_length as i32 - run.start_pos;
            let min_missing = if pos < lengths.len() {
                compute_median(&lengths[pos]) as i32
            } else {
                0
            };
            if min_missing > distance_to_end {
                let clipping_count = run.value as f64;
                let coverage = primary_reads.get(pos).copied().unwrap_or(0) as f64;
                let prevalence = if coverage > 0.0 {
                    clipping_count / coverage
                } else {
                    0.0
                };
                if prevalence >= 0.5 {
                    Some((prevalence, distance_to_end, min_missing))
                } else {
                    None
                }
            } else {
                None
            }
        })
        .max_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal))
}
