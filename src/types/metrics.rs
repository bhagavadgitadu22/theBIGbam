//! Shared calculation results; database persistence is a consumer of these records.

use crate::gc_content::{GCSkewStats, GCStats};

/// Misassembly data for a contig (≥50% prevalence threshold).
#[derive(Clone, Debug)]
pub struct MisassemblyData {
    pub contig_id: i64,
    pub contig_name: String,
    pub mismatches_count: i64,
    pub deletions_count: i64,
    pub insertions_count: i64,
    pub clippings_count: i64,
    pub collapse_bp: i64,
    pub expansion_bp: i64,
}

/// Microdiversity data for a contig (≥10% prevalence threshold).
#[derive(Clone, Debug)]
pub struct MicrodiversityData {
    pub contig_id: i64,
    pub contig_name: String,
    pub mismatches_count: i64,
    pub deletions_count: i64,
    pub insertions_count: i64,
    pub clippings_count: i64,
    pub microdiverse_bp_on_reference: i64,
    pub microdiverse_bp_on_reads: i64,
}

/// Side misassembly data for a contig (left/right clipping events with ≥50% prevalence).
#[derive(Clone, Debug)]
pub struct SideMisassemblyData {
    pub contig_id: i64,
    pub contig_name: String,
    pub coverage_first_position: u64,
    pub contig_start_collapse_percentage: Option<i32>,
    pub contig_start_collapse_bp: Option<i32>,
    pub contig_start_expansion_bp: Option<i32>,
    pub coverage_last_position: u64,
    pub contig_end_collapse_percentage: Option<i32>,
    pub contig_end_collapse_bp: Option<i32>,
    pub contig_end_expansion_bp: Option<i32>,
    pub contig_end_misjoint_mates: Option<u64>,
}

/// Topology data for a contig (circularisation metrics).
#[derive(Clone, Debug)]
pub struct TopologyData {
    pub contig_id: i64,
    pub contig_name: String,
    pub circularising_reads: Option<u64>,
    pub circularising_reads_percentage: Option<i32>,
    pub median_circularising_len: Option<i64>,
    pub circularising_inserts: Option<u64>,
    pub circularising_insert_size_deviation: Option<i32>,
}

/// GC content data for a contig.
/// Contains per-window GC content and GC skew values with statistics.
#[derive(Clone, Debug)]
pub struct GCContentData {
    pub contig_name: String,
    pub gc_values: Vec<u8>,    // raw GC percentages, one per window
    pub skew_values: Vec<i16>, // raw GC skew × 100, one per window
    pub stats: GCStats,
    pub skew_stats: GCSkewStats,
}

/// Pre-scaled integer fields ready for MAG_coverage INSERT.
/// Scaling matches the per-contig Coverage table so the view can reuse
/// the same /10 and /1_000_000 divisors.
#[derive(Clone)]
pub struct MagCoverageStats {
    pub mag_length: u32,
    pub aligned_fraction_pct_x10: i32,
    pub expected_aligned_fraction_pct_x10: i32,
    pub read_count: u64,
    pub coverage_mean_x10: i32,
    pub coverage_median_x10: i32,
    pub coverage_trimmed_mean_x10: i32,
    pub coverage_cv_x1e6: i32,
    pub coverage_roughness_x1e6: i32,
}
