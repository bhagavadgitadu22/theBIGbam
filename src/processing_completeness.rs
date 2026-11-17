//! Metric computation for assembly quality assessment.
//!
//! Computes Misassembly (≥50% prevalence), Microdiversity (≥10% prevalence),
//! Side misassembly, and Topology data from per-position arrays.

use crate::compress::Run;
use crate::types::{MicrodiversityData, MisassemblyData, SideMisassemblyData, TopologyData};

mod prevalence;
mod sides;
mod statistics;
mod topology;

/// Compute all metrics from raw per-position arrays in a single pass.
///
/// Returns (MisassemblyData, MicrodiversityData, SideMisassemblyData, TopologyData).
pub fn compute_all_metrics(
    left_clipping_lengths: &[Vec<u32>],
    right_clipping_lengths: &[Vec<u32>],
    insertion_lengths: &[Vec<u32>],
    deletion_lengths: &[Vec<u32>],
    primary_reads: &[u64],
    mismatches: &[u64],
    deletions: &[u64],
    contig_name: &str,
    contig_id: i64,
    contig_length: usize,
    // Circularity inputs
    circularising_reads_count: u64,
    circularising_inserts_count: u64,
    circularising_insert_sizes: &[i32],
    all_proper_insert_sizes: &[i32],
    contig_end_mates_mapped_on_another_contig: u64,
    // Circularity gate: at least one read with ≥20bp on both sides of junction
    circularising_confirmed: bool,
    // Min overlaps for each circularising read (for median computation)
    circularising_min_overlaps: &[usize],
    // Whether this sample was mapped in circular mode
    is_circular: bool,
    // Side misassembly: needs clip runs for left/right side detection
    left_clip_runs: &[Run],
    right_clip_runs: &[Run],
) -> (
    MisassemblyData,
    MicrodiversityData,
    SideMisassemblyData,
    TopologyData,
) {
    let prevalence::PrevalenceCounts {
        mis_mm,
        mis_del,
        mis_ins,
        mis_clip,
        collapse_bp,
        expansion_bp,
        micro_mm,
        micro_del,
        micro_ins,
        micro_clip,
        micro_ref_bp,
        micro_reads_bp,
    } = prevalence::compute(
        left_clipping_lengths,
        right_clipping_lengths,
        insertion_lengths,
        deletion_lengths,
        primary_reads,
        mismatches,
        deletions,
        contig_length,
        left_clip_runs,
        right_clip_runs,
    );
    let side = sides::compute(
        left_clipping_lengths,
        right_clipping_lengths,
        primary_reads,
        contig_name,
        contig_id,
        contig_length,
        contig_end_mates_mapped_on_another_contig,
        left_clip_runs,
        right_clip_runs,
    );
    let topology = topology::compute(
        primary_reads,
        contig_name,
        contig_id,
        circularising_reads_count,
        circularising_inserts_count,
        circularising_insert_sizes,
        all_proper_insert_sizes,
        circularising_confirmed,
        circularising_min_overlaps,
        is_circular,
    );
    let misassembly = MisassemblyData {
        contig_id,
        contig_name: contig_name.to_string(),
        mismatches_count: mis_mm,
        deletions_count: mis_del,
        insertions_count: mis_ins,
        clippings_count: mis_clip,
        collapse_bp,
        expansion_bp,
    };

    let microdiversity = MicrodiversityData {
        contig_id,
        contig_name: contig_name.to_string(),
        mismatches_count: micro_mm,
        deletions_count: micro_del,
        insertions_count: micro_ins,
        clippings_count: micro_clip,
        microdiverse_bp_on_reference: micro_ref_bp,
        microdiverse_bp_on_reads: micro_reads_bp,
    };

    (misassembly, microdiversity, side, topology)
}

mod mag;
pub use mag::compute_mag_coverage_stats_from_raw;
