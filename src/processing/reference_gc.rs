//! Bounded GC sequence batches, parallel computation, and ordered persistence.

use super::diagnostics::get_rss_mb;
use super::reference_processing::has_sequence;
use super::ProcessConfig;
use crate::reference_sequences::SequenceStore;
use crate::db::{DbWriter};
use crate::types::{GCContentData};
use crate::gc_content::compute_gc_content_and_skew;
use crate::types::ContigInfo;
use anyhow::Result;
use rayon::prelude::*;
use std::borrow::Cow;
use std::fs;

#[derive(Default)]
struct GcTimings {
    compute_ns: u64,
    write_blob_ns: u64,
    update_stats_ns: u64,
}

pub(super) fn write_gc(
    db_writer: &DbWriter,
    blast_contigs: &[ContigInfo],
    sequence_store: &mut Option<SequenceStore>,
    config: &ProcessConfig,
    keep_sequences: bool,
    timing_file: &mut Option<fs::File>,
) -> Result<([f64; 4], f64)> {
    let t_gc = if config.enable_timing {
        Some(std::time::Instant::now())
    } else {
        None
    };
    let timings = compute_and_write(db_writer, blast_contigs, sequence_store.as_ref(), config)?;
    // Termini candidates are discovered later, while reading samples. Keep
    // disk-backed DNA until that stage finishes when the module is enabled.
    if !keep_sequences {
        drop(sequence_store.take());
    }
    let gc_secs: [f64; 4] = [
        t_gc.map(|t| t.elapsed().as_secs_f64()).unwrap_or(0.0),
        timings.compute_ns as f64 / 1e9,
        timings.write_blob_ns as f64 / 1e9,
        timings.update_stats_ns as f64 / 1e9,
    ];
    let gc_rss_mb = if config.enable_timing {
        get_rss_mb()
    } else {
        0.0
    };
    if let Some(ref mut f) = timing_file {
        use std::io::Write;
        let _ = writeln!(
            f,
            "  GC content + skew    : {:>10.3} s  [RSS: {:.0} MB]",
            gc_secs[0], gc_rss_mb
        );
        let _ = writeln!(f, "    compute            : {:>10.3} s", gc_secs[1]);
        let _ = writeln!(f, "    write blobs        : {:>10.3} s", gc_secs[2]);
        let _ = writeln!(f, "    update stats       : {:>10.3} s", gc_secs[3]);
        let _ = f.flush();
    }
    Ok((gc_secs, gc_rss_mb))
}

fn compute_and_write(
    db_writer: &DbWriter,
    blast_contigs: &[ContigInfo],
    sequence_store: Option<&SequenceStore>,
    config: &ProcessConfig,
) -> Result<GcTimings> {
    let contigs_with_seq: Vec<usize> = blast_contigs
        .iter()
        .enumerate()
        .filter(|(i, c)| has_sequence(*i, c, sequence_store))
        .map(|(i, _)| i)
        .collect();
    let n_gc_contigs = contigs_with_seq.len();
    if n_gc_contigs > 0 {
        eprintln!();
        eprintln!("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
        eprintln!("### Computing GC content for {} contigs...", n_gc_contigs);
    }
    let mut timings = GcTimings::default();
    let mut batch_start = 0;
    while batch_start < n_gc_contigs {
        let batch_end = gc_batch_end(blast_contigs, &contigs_with_seq, batch_start);
        let batch = &contigs_with_seq[batch_start..batch_end];
        let loaded = load_batch(blast_contigs, batch, sequence_store)?;
        let t0 = std::time::Instant::now();
        let gc_data = compute_batch(&loaded, config);
        timings.compute_ns += t0.elapsed().as_nanos() as u64;
        timings.write_batch(db_writer, &gc_data)?;
        batch_start = batch_end;
    }
    if n_gc_contigs > 0 {
        let start = std::time::Instant::now();
        db_writer.flush_contig_gc_stats()?;
        timings.update_stats_ns += start.elapsed().as_nanos() as u64;
    }
    Ok(timings)
}

/// Bound both record count and bases; process an oversized contig alone.
fn gc_batch_end(
    blast_contigs: &[ContigInfo],
    contigs_with_seq: &[usize],
    batch_start: usize,
) -> usize {
    let n_gc_contigs = contigs_with_seq.len();
    const GC_BATCH: usize = 10_000;
    let mut batch_end = batch_start;
    let mut bases = 0usize;
    while batch_end < n_gc_contigs && batch_end - batch_start < GC_BATCH {
        let len = blast_contigs[contigs_with_seq[batch_end]].length;
        if batch_end > batch_start && bases.saturating_add(len) > 8 * 1024 * 1024 {
            break;
        }
        bases = bases.saturating_add(len);
        batch_end += 1;
    }
    batch_end
}

fn load_batch<'a>(
    blast_contigs: &'a [ContigInfo],
    batch: &[usize],
    sequence_store: Option<&SequenceStore>,
) -> Result<Vec<Cow<'a, ContigInfo>>> {
    let loaded: Vec<std::borrow::Cow<'_, ContigInfo>> = batch
        .iter()
        .map(|&i| match sequence_store {
            Some(store) => store
                .load(i, &blast_contigs[i])
                .map(std::borrow::Cow::Owned),
            None => Ok(std::borrow::Cow::Borrowed(&blast_contigs[i])),
        })
        .collect::<Result<_>>()?;
    Ok(loaded)
}

fn compute_batch(loaded: &[Cow<'_, ContigInfo>], config: &ProcessConfig) -> Vec<GCContentData> {
    let gc_data: Vec<GCContentData> = loaded
        .par_iter()
        .filter_map(|contig| {
            contig.sequence.as_ref().map(|seq| {
                let (gc_values, stats, skew_values, skew_stats) = compute_gc_content_and_skew(
                    seq,
                    config.gc_params.gc_content_window_size,
                    config.gc_params.gc_skew_window_size,
                );
                GCContentData {
                    contig_name: contig.name.clone(),
                    gc_values,
                    skew_values,
                    stats,
                    skew_stats,
                }
            })
        })
        .collect();
    gc_data
}

impl GcTimings {
    fn write_batch(&mut self, db_writer: &DbWriter, gc_data: &[GCContentData]) -> Result<()> {
        if !gc_data.is_empty() {
            let t1 = std::time::Instant::now();
            db_writer.write_gc_content(gc_data)?;
            db_writer.write_gc_skew(gc_data)?;
            self.write_blob_ns += t1.elapsed().as_nanos() as u64;

            let t2 = std::time::Instant::now();
            db_writer.stage_contig_gc_stats(gc_data)?;
            self.update_stats_ns += t2.elapsed().as_nanos() as u64;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;
