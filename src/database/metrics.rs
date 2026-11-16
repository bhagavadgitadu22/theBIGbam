//! Per-contig/per-sample metrics, MAG coverage, and their database encodings.
//!
//! Computation remains in the processing layer; these helpers only append rows
//! to the connection already held by DbWriter.

use anyhow::{Context, Result};
use duckdb::{params, Appender, Connection};

use crate::types::PresenceData;

pub(crate) fn write_presences(
    conn: &Connection,
    sample_id: i64,
    presences: &[PresenceData],
) -> Result<()> {
    let mut appender = conn
        .appender("Coverage")
        .context("Failed to create Coverage appender")?;

    use crate::types::get_column_scale;
    let s_af = get_column_scale("Coverage", "Aligned_fraction_percentage");
    let s_eaf = get_column_scale("Coverage", "Expected_aligned_fraction");
    let s_m = get_column_scale("Coverage", "Coverage_mean");
    let s_med = get_column_scale("Coverage", "Coverage_median");
    let s_tm = get_column_scale("Coverage", "Coverage_trimmed_mean");
    for p in presences {
        let cov_pct = (p.coverage_pct as f64 * s_af).round() as i32;
        let expected_af = (p.expected_aligned_fraction as f64 * s_eaf).round() as i32;
        let read_count = p.read_count as i64;
        let cov_mean = (p.coverage_mean as f64 * s_m).round() as i32;
        let cov_median = (p.coverage_median as f64 * s_med).round() as i32;
        let cov_trimmed_mean = (p.coverage_trimmed_mean as f64 * s_tm).round() as i32;
        let cov_sd = p.coverage_coefficient_of_variation.round() as i32;
        let cov_var = p.coverage_relative_coverage_roughness.round() as i32;
        appender.append_row(params![
            p.contig_id,
            sample_id,
            cov_pct,
            expected_af,
            read_count,
            cov_mean,
            cov_median,
            cov_trimmed_mean,
            cov_sd,
            cov_var
        ])?;
    }

    appender
        .flush()
        .context("Failed to flush Coverage appender")?;
    Ok(())
}

pub(crate) fn write_misassembly(
    conn: &Connection,
    sample_id: i64,
    data: &[MisassemblyData],
) -> Result<()> {
    let mut appender = conn
        .appender("Misassembly")
        .context("Failed to create Misassembly appender")?;

    for d in data {
        appender.append_row(params![
            d.contig_id,
            sample_id,
            d.mismatches_count,
            d.deletions_count,
            d.insertions_count,
            d.clippings_count,
            d.collapse_bp,
            d.expansion_bp
        ])?;
    }

    appender
        .flush()
        .context("Failed to flush Misassembly appender")?;
    Ok(())
}

pub(crate) fn write_microdiversity(
    conn: &Connection,
    sample_id: i64,
    data: &[MicrodiversityData],
) -> Result<()> {
    let mut appender = conn
        .appender("Microdiversity")
        .context("Failed to create Microdiversity appender")?;

    for d in data {
        appender.append_row(params![
            d.contig_id,
            sample_id,
            d.mismatches_count,
            d.deletions_count,
            d.insertions_count,
            d.clippings_count,
            d.microdiverse_bp_on_reference,
            d.microdiverse_bp_on_reads
        ])?;
    }

    appender
        .flush()
        .context("Failed to flush Microdiversity appender")?;
    Ok(())
}

pub(crate) fn write_side_misassembly(
    conn: &Connection,
    sample_id: i64,
    data: &[SideMisassemblyData],
) -> Result<()> {
    let mut appender = conn
        .appender("Side_misassembly")
        .context("Failed to create Side_misassembly appender")?;

    for d in data {
        let misjoint = d.contig_end_misjoint_mates.map(|v| v as i64);
        appender.append_row(params![
            d.contig_id,
            sample_id,
            d.coverage_first_position as i64,
            d.contig_start_collapse_percentage,
            d.contig_start_collapse_bp,
            d.contig_start_expansion_bp,
            d.coverage_last_position as i64,
            d.contig_end_collapse_percentage,
            d.contig_end_collapse_bp,
            d.contig_end_expansion_bp,
            misjoint
        ])?;
    }

    appender
        .flush()
        .context("Failed to flush Side_misassembly appender")?;
    Ok(())
}

pub(crate) fn write_topology(
    conn: &Connection,
    sample_id: i64,
    data: &[TopologyData],
) -> Result<()> {
    let mut appender = conn
        .appender("Topology")
        .context("Failed to create Topology appender")?;

    for d in data {
        let circ_reads = d.circularising_reads.map(|v| v as i64);
        let circ_pct = d.circularising_reads_percentage;
        let median_circ_len = d.median_circularising_len;
        let circ_inserts = d.circularising_inserts.map(|v| v as i64);
        let circ_dev = d.circularising_insert_size_deviation;
        appender.append_row(params![
            d.contig_id,
            sample_id,
            circ_reads,
            circ_pct,
            median_circ_len,
            circ_inserts,
            circ_dev
        ])?;
    }

    appender
        .flush()
        .context("Failed to flush Topology appender")?;
    Ok(())
}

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

pub(crate) fn write_mag_coverage(
    conn: &Connection,
    mag_id: i64,
    sample_id: i64,
    s: &crate::mag_blob::MagCoverageStats,
) -> Result<()> {
    let mut appender = conn
        .appender("MAG_coverage")
        .context("Failed to create MAG_coverage appender")?;
    append_mag_coverage(&mut appender, mag_id, sample_id, s)?;
    appender
        .flush()
        .context("Failed to flush MAG_coverage appender")?;
    Ok(())
}

pub(crate) fn write_mag_coverages(
    conn: &Connection,
    sample_id: i64,
    results: &[(String, i64, crate::mag_blob::MagCoverageStats)],
) -> Result<()> {
    if results.is_empty() {
        return Ok(());
    }
    let mut appender = conn.appender("MAG_coverage")?;
    for (_, mag_id, s) in results {
        append_mag_coverage(&mut appender, *mag_id, sample_id, s)?;
    }
    appender.flush()?;
    Ok(())
}

fn append_mag_coverage(
    appender: &mut Appender<'_>,
    mag_id: i64,
    sample_id: i64,
    s: &crate::mag_blob::MagCoverageStats,
) -> Result<()> {
    appender.append_row(params![
        mag_id,
        sample_id,
        s.mag_length as i64,
        s.aligned_fraction_pct_x10,
        s.expected_aligned_fraction_pct_x10,
        s.read_count as i64,
        s.coverage_mean_x10,
        s.coverage_median_x10,
        s.coverage_trimmed_mean_x10,
        s.coverage_cv_x1e6,
        s.coverage_roughness_x1e6,
    ])?;
    Ok(())
}
