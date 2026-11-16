//! Packaging mechanism and terminus writes with shared ID allocation.

use anyhow::{Context, Result};
use duckdb::{params, Appender, Connection};
use std::collections::HashMap;
use std::sync::Mutex;

use crate::types::{PackagingData, TerminusArea};

#[cfg(test)]
mod tests;

pub(crate) struct PackagingWriter<'a> {
    contig_id_to_length: &'a HashMap<i64, i32>,
    terminase_cache: &'a HashMap<i64, Vec<(i32, i32)>>,
    next_packaging_id: &'a Mutex<i64>,
    next_terminus_id: &'a Mutex<i64>,
}

impl<'a> PackagingWriter<'a> {
    pub(crate) fn new(
        contig_id_to_length: &'a HashMap<i64, i32>,
        terminase_cache: &'a HashMap<i64, Vec<(i32, i32)>>,
        next_packaging_id: &'a Mutex<i64>,
        next_terminus_id: &'a Mutex<i64>,
    ) -> Self {
        Self {
            contig_id_to_length,
            terminase_cache,
            next_packaging_id,
            next_terminus_id,
        }
    }

    pub(crate) fn write(
        &self,
        conn: &Connection,
        sample_id: i64,
        packaging: &[PackagingData],
        circular: bool,
    ) -> Result<()> {
        let mut pkg_guard = self
            .next_packaging_id
            .lock()
            .map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))?;
        let mut term_guard = self
            .next_terminus_id
            .lock()
            .map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))?;
        let mut packaging_id = *pkg_guard;
        let mut terminus_id = *term_guard;

        let mut mechanism_appender = conn
            .appender("Phage_mechanisms")
            .context("Failed to create Phage_mechanisms appender")?;
        let mut termini_appender = conn
            .appender("Phage_termini")
            .context("Failed to create Phage_termini appender")?;

        for pkg in packaging {
            self.append_mechanism(
                &mut mechanism_appender,
                sample_id,
                packaging_id,
                pkg,
                circular,
            )?;
            append_termini(&mut termini_appender, packaging_id, &mut terminus_id, pkg)?;
            packaging_id += 1;
        }

        mechanism_appender
            .flush()
            .context("Failed to flush Phage_mechanisms appender")?;
        termini_appender
            .flush()
            .context("Failed to flush Phage_termini appender")?;

        *pkg_guard = packaging_id;
        *term_guard = terminus_id;
        Ok(())
    }
    fn append_mechanism(
        &self,
        appender: &mut Appender<'_>,
        sample_id: i64,
        packaging_id: i64,
        pkg: &PackagingData,
        circular: bool,
    ) -> Result<()> {
        let contig_id = pkg.contig_id;
        let kept_terminus_positions: Vec<i32> = pkg
            .left_termini
            .iter()
            .chain(pkg.right_termini.iter())
            .filter(|t| t.passed_poisson_test && t.passed_clipping_test)
            .map(|t| t.center_pos)
            .collect();

        let genome_length = self
            .contig_id_to_length
            .get(&contig_id)
            .copied()
            .unwrap_or(0);

        let terminase_distance = calculate_terminase_distance_cached(
            self.terminase_cache,
            contig_id,
            &kept_terminus_positions,
            genome_length,
            circular,
        );

        let median_left_str = format_median_clippings(&pkg.median_left_termini_clippings);
        let median_right_str = format_median_clippings(&pkg.median_right_termini_clippings);

        // Insert into Phage_mechanisms
        appender.append_row(params![
            packaging_id,
            contig_id,
            sample_id,
            &pkg.mechanism,
            pkg.duplication,
            pkg.repeat_length,
            terminase_distance,
            &median_left_str,
            &median_right_str
        ])?;
        Ok(())
    }
}

/// Calculate the minimal distance between any kept terminus center position
/// and any terminase gene annotation for a given contig.
/// Returns None if no terminase genes are found or no terminus positions are provided.
/// When circular=true, uses circular distance (min of linear or wrap-around).
fn calculate_terminase_distance_cached(
    cache: &HashMap<i64, Vec<(i32, i32)>>,
    contig_id: i64,
    terminus_positions: &[i32],
    genome_length: i32,
    circular: bool,
) -> Option<i32> {
    if terminus_positions.is_empty() {
        return None;
    }

    let terminase_genes = cache.get(&contig_id)?;
    if terminase_genes.is_empty() {
        return None;
    }

    let mut min_dist = i32::MAX;
    for &term_pos in terminus_positions {
        for &(gene_start, gene_end) in terminase_genes {
            let linear_dist = if term_pos < gene_start {
                gene_start - term_pos
            } else if term_pos > gene_end {
                term_pos - gene_end
            } else {
                0
            };
            let dist = if circular && linear_dist > 0 {
                linear_dist.min(genome_length - linear_dist)
            } else {
                linear_dist
            };
            min_dist = min_dist.min(dist);
        }
    }

    Some(min_dist)
}

/// Compact a p-value into a short text representation with 2 significant digits.
///
/// Examples:
/// - 3.45e-5  → "35e-6"  (3.45 rounded to 35, exponent shifted by -1)
/// - 1.5e-10  → "15e-11"
/// - 1.0      → "10e-1"
/// - 0.0      → "0"
fn compact_pvalue(p: f64) -> String {
    if p == 0.0 {
        return "0".to_string();
    }
    if p.is_nan() || p.is_infinite() {
        return "0".to_string();
    }

    // Get the exponent (floor of log10)
    let log10 = p.log10();
    let exponent = log10.floor() as i32;

    // Get the significand as a 2-digit integer
    // p = significand * 10^exponent, where significand is in [1.0, 10.0)
    // We want a 2-digit integer, so multiply by 10
    let significand = p / 10.0_f64.powi(exponent);
    let two_digits = (significand * 10.0).round() as i32;

    // The effective exponent shifts by -1 since we multiplied significand by 10
    let effective_exponent = exponent - 1;

    format!("{}e{}", two_digits, effective_exponent)
}

fn format_median_clippings(values: &[f64]) -> String {
    values
        .iter()
        .map(|v| format!("{}", v.round() as i32))
        .collect::<Vec<_>>()
        .join(",")
}

fn append_termini(
    appender: &mut Appender<'_>,
    packaging_id: i64,
    terminus_id: &mut i64,
    pkg: &PackagingData,
) -> Result<()> {
    let s_tau = crate::types::get_column_scale("Phage_termini", "Tau");
    let s_cr = crate::types::get_column_scale("Phage_termini", "Clipped_ratio");
    // Preserve left-before-right ordering, including rejected diagnostic areas.
    for (status, termini) in [("start", &pkg.left_termini), ("end", &pkg.right_termini)] {
        for terminus in termini {
            append_terminus(
                appender,
                packaging_id,
                *terminus_id,
                terminus,
                status,
                s_tau,
                s_cr,
            )?;
            *terminus_id += 1;
        }
    }
    Ok(())
}

fn append_terminus(
    appender: &mut Appender<'_>,
    packaging_id: i64,
    terminus_id: i64,
    terminus: &TerminusArea,
    status: &str,
    s_tau: f64,
    s_cr: f64,
) -> Result<()> {
    let tau_int = (terminus.tau * s_tau).round() as i32;
    let size = terminus.size;
    appender.append_row(params![
        terminus_id,
        packaging_id,
        terminus.start_pos,
        terminus.end_pos,
        size,
        terminus.center_pos,
        status,
        terminus.total_spc as i32,
        terminus.median_clippings.round() as i32,
        terminus.coverage as i32,
        tau_int,
        terminus.number_peaks as i32,
        terminus.passed_poisson_test,
        terminus.expected_spc.round() as i64,
        compact_pvalue(terminus.pvalue),
        compact_pvalue(terminus.adjusted_pvalue),
        terminus.passed_clipping_test,
        terminus.sum_clippings as i64,
        (terminus.clipped_ratio * s_cr).round() as i32,
        terminus.expected_clippings.round() as i64
    ])?;
    Ok(())
}
