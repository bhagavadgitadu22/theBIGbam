//! Single-reader sample preparation and worker-reader memory budgeting.
//! Header/index buffers live until filtering and excluded-read counting finish.

use super::diagnostics::{get_rss_mb, SampleTimings};
use super::{ContigLookup, MagMemberLookup, MagStreamMessage, ProcessConfig};
use crate::bam_reader::detect_sequencing_type;
use crate::types::SequencingType;
use anyhow::{Context, Result};
use rust_htslib::bam::{IndexedReader, Read as BamRead};
use std::path::Path;
use std::sync::atomic::Ordering;

pub(super) type ContigJob = (u32, i64, String, usize);

pub(super) struct SetupInputs<'a> {
    pub(super) bam_path: &'a Path,
    pub(super) config: &'a ProcessConfig,
    pub(super) contig_by_name: &'a dyn ContigLookup,
    pub(super) mag_member_lookup: Option<&'a MagMemberLookup>,
    pub(super) mag_sink: Option<&'a (dyn Fn(MagStreamMessage) -> Result<()> + Sync)>,
    pub(super) sample_name: &'a str,
    pub(super) is_circular: bool,
}

pub(super) struct PreparedSample {
    pub(super) jobs: Vec<ContigJob>,
    pub(super) seq_type: SequencingType,
    pub(super) n_refs: u32,
    pub(super) unmapped_reads: u64,
    pub(super) bai_mapped_reads: u64,
    pub(super) measured_reader_mib: u64,
}

struct HeaderSample {
    temp_bam: IndexedReader,
    n_refs: u32,
    seq_type: SequencingType,
    reader_rss_before: f64,
}

struct IndexCounts {
    idx_stats: Vec<(i64, u64, u64, u64)>,
    mapped_per_tid: Vec<u64>,
    unmapped_reads: u64,
    bai_mapped_reads: u64,
}
impl IndexCounts {
    fn from_stats(idx_stats: Vec<(i64, u64, u64, u64)>, n_refs: u32) -> Self {
        let unmapped_reads: u64 = idx_stats.iter().map(|(_, _, _, unmapped)| *unmapped).sum();
        let mut mapped_per_tid = vec![0u64; n_refs as usize];
        for &(tid, _, mapped, _) in &idx_stats {
            if tid >= 0 {
                if let Some(slot) = mapped_per_tid.get_mut(tid as usize) {
                    *slot = mapped;
                }
            }
        }
        let bai_mapped_reads: u64 = mapped_per_tid.iter().sum();

        Self {
            idx_stats,
            mapped_per_tid,
            unmapped_reads,
            bai_mapped_reads,
        }
    }
}

pub(super) fn prepare(
    inputs: SetupInputs<'_>,
    st: &mut Option<SampleTimings>,
) -> Result<PreparedSample> {
    let mut header = read_header(&inputs, st)?;
    if let Some(sink) = inputs.mag_sink {
        sink(MagStreamMessage::Start {
            sample_name: inputs.sample_name.to_owned(),
            seq_type: header.seq_type,
            is_circular: inputs.is_circular,
        })?;
    }
    let (counts, measured_reader_mib) = read_index(&inputs, &mut header, st)?;
    let t_filter = if inputs.config.enable_timing {
        Some(std::time::Instant::now())
    } else {
        None
    };
    let jobs = select_jobs(
        &header.temp_bam,
        header.n_refs,
        &counts.mapped_per_tid,
        inputs.contig_by_name,
    );
    warn_no_jobs(&jobs, header.n_refs, inputs.sample_name);
    count_excluded_reads(
        &mut header.temp_bam,
        header.n_refs,
        &counts.mapped_per_tid,
        &inputs,
    )?;
    drop(header.temp_bam);
    drop(counts.idx_stats);
    drop(counts.mapped_per_tid);
    if let (Some(s), Some(t)) = (st.as_mut(), t_filter) {
        s.filter_tids = t.elapsed();
    }
    Ok(PreparedSample {
        jobs,
        seq_type: header.seq_type,
        n_refs: header.n_refs,
        unmapped_reads: counts.unmapped_reads,
        bai_mapped_reads: counts.bai_mapped_reads,
        measured_reader_mib,
    })
}

fn read_header(inputs: &SetupInputs<'_>, st: &mut Option<SampleTimings>) -> Result<HeaderSample> {
    let config = inputs.config;
    let bam_path = inputs.bam_path;
    let time_on = config.enable_timing;
    let t0 = if time_on {
        Some(std::time::Instant::now())
    } else {
        None
    };

    // Open the BAM once in the single-threaded prelude. We keep it alive through
    // the pre-filter phase below so the par_iter never needs to re-read the
    // header — a reopen costs ~50-200 ms for BAMs with many references.
    let reader_rss_before = get_rss_mb();
    if let Some(timing) = st.as_mut() {
        timing.rss_before_reader_open_mib = reader_rss_before;
    }
    let temp_bam = IndexedReader::from_path(bam_path)
        .with_context(|| format!("Failed to open indexed BAM: {}", bam_path.display()))?;
    let n_refs = temp_bam.header().target_count();

    // Determine sequencing type: use provided value or auto-detect from this BAM file
    let seq_type = match config.sequencing_type {
        Some(stype) => stype,
        None => detect_sequencing_type(bam_path).with_context(|| {
            format!(
                "Failed to detect sequencing type from {}",
                bam_path.display()
            )
        })?,
    };

    if let (Some(s), Some(t)) = (st.as_mut(), t0) {
        s.header_read = t.elapsed();
        s.n_contigs_in_bam = n_refs as usize;
    }
    Ok(HeaderSample {
        temp_bam,
        n_refs,
        seq_type,
        reader_rss_before,
    })
}

fn read_index(
    inputs: &SetupInputs<'_>,
    header: &mut HeaderSample,
    st: &mut Option<SampleTimings>,
) -> Result<(IndexCounts, u64)> {
    let bam_path = inputs.bam_path;
    let time_on = inputs.config.enable_timing;
    let t0 = if time_on {
        Some(std::time::Instant::now())
    } else {
        None
    };

    // Get per-tid stats from the BAM index in one call (avoids a second BAM open).
    // Each entry: (tid, length, mapped_records, unmapped_records).
    let idx_stats = header
        .temp_bam
        .index_stats()
        .with_context(|| format!("Failed to get index stats from: {}", bam_path.display()))?;
    let counts = IndexCounts::from_stats(idx_stats, header.n_refs);
    let measured_reader_mib = (get_rss_mb() - header.reader_rss_before).max(0.0) as u64;

    if let (Some(s), Some(t)) = (st.as_mut(), t0) {
        s.total_read_count = t.elapsed();
    }
    Ok((counts, measured_reader_mib))
}

fn select_jobs(
    temp_bam: &IndexedReader,
    n_refs: u32,
    mapped_per_tid: &[u64],
    contig_by_name: &dyn ContigLookup,
) -> Vec<ContigJob> {
    let jobs: Vec<(u32, i64, String, usize)> = (0..n_refs)
        .filter_map(|tid| {
            if mapped_per_tid.get(tid as usize).copied().unwrap_or(0) == 0 {
                return None;
            }
            let ref_name = std::str::from_utf8(temp_bam.header().tid2name(tid)).ok()?;
            let (_, contig_id) = contig_by_name.find(ref_name)?;
            let ref_length = temp_bam.header().target_len(tid).unwrap_or(0) as usize;
            Some((tid, contig_id, ref_name.to_string(), ref_length))
        })
        .collect();
    jobs
}

fn warn_no_jobs(jobs: &[ContigJob], n_refs: u32, sample_name: &str) {
    if jobs.is_empty() && n_refs > 0 {
        eprintln!("WARNING: Sample '{}': 0/{} BAM references matched known contigs. \
               Check that contig names in your annotation/assembly files match the BAM reference names.",
              sample_name, n_refs);
    }
}

fn count_excluded_reads(
    temp_bam: &mut IndexedReader,
    n_refs: u32,
    mapped_per_tid: &[u64],
    inputs: &SetupInputs<'_>,
) -> Result<()> {
    let contig_by_name = inputs.contig_by_name;
    let mag_member_lookup = inputs.mag_member_lookup;
    let config = inputs.config;
    for tid in 0..n_refs {
        if mapped_per_tid[tid as usize] == 0 {
            continue;
        }
        let name = std::str::from_utf8(temp_bam.header().tid2name(tid))?;
        if contig_by_name.find(name).is_none()
            || mag_member_lookup.map_or(false, |lookup| !lookup.contains_key(name))
        {
            let length = temp_bam.header().target_len(tid).unwrap_or(0);
            let count = crate::bam_reader::count_reference_primary_reads(temp_bam, tid, length)?;
            config
                .primary_reads_seen
                .fetch_add(count, Ordering::Relaxed);
        }
    }
    Ok(())
}

pub(super) fn reader_workers(
    config: &ProcessConfig,
    n_refs: u32,
    measured_reader_mib: u64,
    sample_name: &str,
    st: &mut Option<SampleTimings>,
) -> usize {
    let (total_gb, _) = crate::db::detect_available_memory_gb();
    let reader_workers = bam_reader_worker_limit(
        config.threads,
        n_refs as u64,
        measured_reader_mib,
        total_gb * 1024,
        get_rss_mb() as u64,
    );
    if let Some(timing) = st.as_mut() {
        timing.bam_reader_workers = reader_workers;
        timing.bam_reader_estimated_mib =
            measured_reader_mib.max((n_refs as u64 * 512).div_ceil(1024 * 1024));
        timing.bam_reader_start_rss_mib = get_rss_mb() as u64;
    }
    {
        eprintln!("Sample '{}': {} BAM readers for {} calculation threads (estimated header/index {} MiB per reader)",
        sample_name, reader_workers, config.threads, measured_reader_mib.max((n_refs as u64 * 512).div_ceil(1024 * 1024)));
    }
    reader_workers
}

/// Bound BAM readers by requested threads and available memory. The reference
/// estimate protects against RSS deltas undercounting reused header allocations.
pub(super) fn bam_reader_worker_limit(
    threads: usize,
    references: u64,
    measured_mib: u64,
    total_mib: u64,
    rss_mib: u64,
) -> usize {
    let reader_mib = measured_mib
        .max((references.saturating_mul(512)).div_ceil(1024 * 1024))
        .max(64);
    let reserve = (total_mib / 5).max(256);
    let available = total_mib.saturating_sub(rss_mib).saturating_sub(reserve) / 2;
    let affordable = (available / reader_mib.saturating_add(256)).max(1) as usize;
    threads.max(1).min(affordable)
}

#[cfg(test)]
mod tests;
