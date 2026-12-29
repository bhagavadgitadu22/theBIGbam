//! Run/sample reports, timing accumulation, memory observations, and log output.

use anyhow::{Context, Result};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::AtomicU64;

use super::annotation_data::DatabaseCdsSource;
use crate::db::FinalizeTimings;

#[cfg(test)]
mod tests;

/// Result of processing all samples.
pub struct ProcessResult {
    pub samples_processed: usize,
    pub samples_failed: usize,
    /// Samples written to DB with zero contig coverage (all contigs failed filters).
    pub samples_no_coverage: usize,
    pub total_time_secs: f64,
    pub processing_time_secs: f64,
    pub writing_time_secs: f64,
}

/// Per-sample timing breakdown populated when ProcessConfig::enable_timing is set.
#[derive(Default, Clone)]
pub struct SampleTimings {
    pub sample_name: String,
    pub bam_path: String,
    pub n_contigs_in_bam: usize,
    pub n_contigs_processed: usize,
    pub total_reads: u64,
    // Single-threaded phases inside process_sample (wall-clock).
    pub header_read: std::time::Duration,
    pub total_read_count: std::time::Duration,
    pub filter_tids: std::time::Duration,
    pub par_iter_wall: std::time::Duration,
    pub merge_results: std::time::Duration,
    // Per-contig sub-phase sums inside par_iter (nanoseconds, summed across threads).
    // bam_open_ns now counts map_init calls (~once per rayon worker chunk),
    // not once per contig.
    pub bam_reader_workers: usize,
    pub bam_reader_estimated_mib: u64,
    pub bam_reader_start_rss_mib: u64,
    pub rss_before_reader_open_mib: f64,
    pub bam_open_ns: u64,
    pub streaming_ns: u64,
    pub feature_calc_ns: u64,
    pub dense_encode_ns: u64,
    pub sparse_encode_ns: u64,
    pub db_detail: crate::db::SampleWriteTimings,
    pub db_overlapped: bool,
    pub mag_queue_wait_ns: u64,
    pub terminal: crate::terminal_repeats::TerminalTimings,
    // Breakdown of streaming_ns (see BamPhaseTimings in bam_reader.rs).
    pub stream_fetch_seek_ns: u64,
    pub stream_records_ns: u64,
    pub stream_process_read_ns: u64,
    pub stream_finalize_ns: u64,
    // Filled by the sample-level caller, not process_sample itself.
    pub db_write: std::time::Duration,
    pub insert_sample_ns: u64,
    pub write_contig_data_ns: u64,
    pub mag_write_ns: u64,
    pub total: std::time::Duration,
}

/// Thread-safe accumulators for per-contig sub-phase timings inside the par_iter.
pub(super) struct TimingAccum {
    pub(super) bam_open_ns: AtomicU64,
    pub(super) streaming_ns: AtomicU64,
    pub(super) feature_calc_ns: AtomicU64,
    pub(super) mag_queue_wait_ns: AtomicU64,
    pub(super) sparse_encode_ns: AtomicU64,
    pub(super) dense_encode_ns: AtomicU64,
    pub(super) stream_fetch_seek_ns: AtomicU64,
    pub(super) stream_records_ns: AtomicU64,
    pub(super) stream_process_read_ns: AtomicU64,
    pub(super) stream_finalize_ns: AtomicU64,
}

impl TimingAccum {
    pub(super) fn new() -> Self {
        Self {
            bam_open_ns: AtomicU64::new(0),
            streaming_ns: AtomicU64::new(0),
            feature_calc_ns: AtomicU64::new(0),
            mag_queue_wait_ns: AtomicU64::new(0),
            sparse_encode_ns: AtomicU64::new(0),
            dense_encode_ns: AtomicU64::new(0),
            stream_fetch_seek_ns: AtomicU64::new(0),
            stream_records_ns: AtomicU64::new(0),
            stream_process_read_ns: AtomicU64::new(0),
            stream_finalize_ns: AtomicU64::new(0),
        }
    }
}

/// Pre-sample phase timings bundled for passing through to finish_timing_log.
#[derive(Default, Clone)]
pub(super) struct PreSampleTimings {
    pub(super) parse_secs: f64,
    pub(super) parse_rss_mb: f64,
    pub(super) db_create_secs: f64,
    pub(super) db_create_rss_mb: f64,
    pub(super) circ_secs: f64,
    pub(super) circ_rss_mb: f64,
    pub(super) autoblast_secs: f64,
    pub(super) autoblast_rss_mb: f64,
    pub(super) gc_secs: [f64; 4],
    pub(super) gc_rss_mb: f64,
    pub(super) repeat_blob_secs: f64,
    pub(super) repeat_rss_mb: f64,
    pub(super) write_mags_secs: f64,
    pub(super) write_mags_rss_mb: f64,
    pub(super) cds_build_secs: f64,
    pub(super) cds_build_rss_mb: f64,
}

pub(super) fn log_cds_cache(
    source: &DatabaseCdsSource,
    sample: &str,
    enabled: bool,
    log: &mut Option<fs::File>,
) {
    if !enabled {
        return;
    }
    let stats = source.diagnostics();
    let mib = 1024.0 * 1024.0;
    let line = format!(
        "[Sample {sample}] CDS cache cumulative: {} SQL loads across {} available blocks, {:.3}s loading, {:.1}/{:.1} MiB resident payload, {:.1} MiB on disk",
        stats.loads,
        stats.blocks,
        stats.load_ns as f64 / 1e9,
        stats.resident_bytes as f64 / mib,
        stats.budget_bytes as f64 / mib,
        stats.spill_bytes as f64 / mib,
    );
    if let Some(file) = log {
        use std::io::Write;
        let _ = writeln!(file, "{line}");
        let _ = file.flush();
    }
}

pub(super) fn log_sample_cleanup(sample: &str, enabled: bool, log: &mut Option<fs::File>) {
    if !enabled {
        return;
    }
    let (rss, peak) = get_rss_and_peak_mb();
    if let Some(file) = log {
        use std::io::Write;
        let _ = writeln!(
            file,
            "  Memory after sample payload cleanup [{}]: RSS {:.0} MiB; process peak {:.0} MiB",
            sample, rss, peak
        );
        let _ = file.flush();
    }
}

pub(super) fn ns_to_s(ns: u64) -> f64 {
    ns as f64 / 1e9
}

pub(super) fn get_rss_mb() -> f64 {
    #[cfg(target_os = "linux")]
    {
        if let Ok(status) = std::fs::read_to_string("/proc/self/status") {
            for line in status.lines() {
                if line.starts_with("VmRSS:") {
                    if let Some(kb_str) = line.split_whitespace().nth(1) {
                        if let Ok(kb) = kb_str.parse::<u64>() {
                            return kb as f64 / 1024.0;
                        }
                    }
                }
            }
        }
        0.0
    }
    #[cfg(not(target_os = "linux"))]
    {
        0.0
    }
}

pub(super) fn get_rss_and_peak_mb() -> (f64, f64) {
    #[cfg(target_os = "linux")]
    {
        let mut rss = 0.0;
        let mut hwm = 0.0;
        if let Ok(status) = std::fs::read_to_string("/proc/self/status") {
            for line in status.lines() {
                if line.starts_with("VmRSS:") {
                    if let Some(kb_str) = line.split_whitespace().nth(1) {
                        if let Ok(kb) = kb_str.parse::<u64>() {
                            rss = kb as f64 / 1024.0;
                        }
                    }
                } else if line.starts_with("VmHWM:") {
                    if let Some(kb_str) = line.split_whitespace().nth(1) {
                        if let Ok(kb) = kb_str.parse::<u64>() {
                            hwm = kb as f64 / 1024.0;
                        }
                    }
                }
            }
        }
        (rss, hwm)
    }
    #[cfg(not(target_os = "linux"))]
    {
        (0.0, 0.0)
    }
}

pub(super) fn timing_log_path(output_db: &Path) -> PathBuf {
    let mut p = output_db.as_os_str().to_owned();
    p.push(".timings.log");
    PathBuf::from(p)
}

/// Open the timing log and write the header. Returns the open file handle
/// so callers can append per-sample sections as they finish.
pub(super) fn open_timing_log(
    output_db: &Path,
    threads: usize,
    n_samples: usize,
    command_line: &str,
) -> Result<fs::File> {
    use std::io::Write;
    let log_path = timing_log_path(output_db);
    let mut f = fs::File::create(&log_path)
        .with_context(|| format!("Failed to create timing log: {}", log_path.display()))?;

    writeln!(f, "Timing log for command: {}", command_line)?;
    writeln!(f)?;
    writeln!(f, "  Output DB    : {}", output_db.display())?;
    writeln!(f, "  Threads      : {}", threads)?;
    writeln!(f, "  Samples      : {}", n_samples)?;
    writeln!(f, "  Memory       : RSS tracked via /proc/self/status")?;
    let (duckdb_mib, detected_gb, mem_source) = crate::db::duckdb_memory_budget()?;
    writeln!(
        f,
        "  DuckDB budget: {} MiB at startup ({} GiB from {}; recalculated on connection open)",
        duckdb_mib, detected_gb, mem_source
    )?;
    let _ = f.flush();

    eprintln!("Timing log: {}", log_path.display());
    Ok(f)
}

/// Append one sample's timing breakdown to an already-open timing log.
pub(super) fn write_sample_timing(
    f: &mut fs::File,
    t: &SampleTimings,
    threads: usize,
) -> Result<()> {
    use std::io::Write;
    write_sample_header(f, t)?;
    write_sample_wall_phases(f, t)?;
    write_sample_reader_phases(f, t, threads)?;
    write_sample_feature_phases(f, t)?;
    write_sample_db_phases(f, t)?;
    let _ = f.flush();
    Ok(())
}

pub(super) fn write_db_detail_timing(
    f: &mut fs::File,
    t: &crate::db::SampleWriteTimings,
) -> Result<()> {
    use std::io::Write;
    for (name, ns) in [
        ("coverage rows", t.coverage_ns),
        ("metric rows", t.metrics_ns),
        ("write checkpoints", t.checkpoint_ns),
        ("blob append", t.blob_append_ns),
        ("zoom flush", t.zoom_flush_ns),
        ("chunk flush", t.chunk_flush_ns),
    ] {
        writeln!(f, "    . {:<19}: {:>10.3} s", name, ns_to_s(ns))?;
    }
    writeln!(f, "  Blobs written        : {} zoom rows, {} chunk rows; {} zoom bytes, {} chunk bytes (encoded payload)",
        t.zoom_rows, t.chunk_rows, t.zoom_bytes, t.chunk_bytes)?;
    Ok(())
}

/// Append grand totals to the timing log and close it.
pub(super) fn finish_timing_log(
    f: &mut fs::File,
    timings: &[SampleTimings],
    total_wall: std::time::Duration,
    pt: &PreSampleTimings,
    run_start: std::time::Instant,
    ft: &FinalizeTimings,
    index_secs: f64,
    finalize_secs: f64,
    rss_before_finalize: f64,
    rss_after_finalize: f64,
) -> Result<()> {
    use std::io::Write;
    writeln!(f)?;
    writeln!(f, "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━")?;
    writeln!(f, "### Grand totals")?;
    writeln!(f)?;
    write_reference_setup_totals(f, pt)?;
    write_reference_feature_totals(f, pt)?;
    write_sample_wall_totals(f, timings, total_wall)?;
    write_reader_worker_totals(f, timings)?;
    write_feature_worker_totals(f, timings)?;
    write_db_worker_totals(f, timings)?;
    write_finalization_totals(
        f,
        ft,
        index_secs,
        finalize_secs,
        rss_before_finalize,
        rss_after_finalize,
    )?;
    write_memory_totals(f)?;
    write_accounting_totals(f, pt, total_wall, run_start)?;
    Ok(())
}

pub(super) fn print_summary(result: &ProcessResult, output_db: &Path) {
    eprintln!();
    eprintln!("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
    eprintln!("### Complete");
    eprintln!();
    eprintln!(
        "  Samples processed: {}/{}",
        result.samples_processed,
        result.samples_processed + result.samples_failed + result.samples_no_coverage
    );
    if result.samples_no_coverage > 0 {
        eprintln!(
            "  Samples with no retained coverage: {} (recorded in DB after filtering)",
            result.samples_no_coverage
        );
    }
    eprintln!("  Total time:        {:.2}s", result.total_time_secs);
    if let Ok(meta) = std::fs::metadata(output_db) {
        eprintln!(
            "  Total DB size:     {:.1} MB",
            meta.len() as f64 / (1024.0 * 1024.0)
        );
    }
    eprintln!();
    eprintln!("  Output: {:?}", output_db);
}

fn write_sample_header(f: &mut fs::File, t: &SampleTimings) -> Result<()> {
    use std::io::Write;

    writeln!(f)?;
    writeln!(f, "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━")?;
    writeln!(
        f,
        "### Sample: {}  [RSS: {:.0} MB]",
        t.sample_name,
        get_rss_mb()
    )?;
    writeln!(f)?;
    writeln!(
        f,
        "  RSS before reader open: {:>10.0} MiB",
        t.rss_before_reader_open_mib
    )?;
    writeln!(f, "  BAM path             : {}", t.bam_path)?;
    writeln!(f, "  Contigs in BAM       : {}", t.n_contigs_in_bam)?;
    writeln!(f, "  Contigs processed    : {}", t.n_contigs_processed)?;
    writeln!(f, "  Total reads          : {}", t.total_reads)?;

    Ok(())
}

fn write_sample_wall_phases(f: &mut fs::File, t: &SampleTimings) -> Result<()> {
    use std::io::Write;
    writeln!(f, "  ---- Wall-clock phases ----")?;
    writeln!(
        f,
        "  Header read          : {:>10.3} s",
        t.header_read.as_secs_f64()
    )?;
    writeln!(
        f,
        "  Total read count     : {:>10.3} s",
        t.total_read_count.as_secs_f64()
    )?;
    writeln!(
        f,
        "  Filter tids (pre-par): {:>10.3} s",
        t.filter_tids.as_secs_f64()
    )?;
    writeln!(
        f,
        "  Par-iter wall        : {:>10.3} s",
        t.par_iter_wall.as_secs_f64()
    )?;
    writeln!(
        f,
        "  Merge contig results : {:>10.3} s",
        t.merge_results.as_secs_f64()
    )?;
    writeln!(
        f,
        "  DB write             : {:>10.3} s",
        t.db_write.as_secs_f64()
    )?;
    writeln!(
        f,
        "  TOTAL per sample     : {:>10.3} s",
        t.total.as_secs_f64()
    )?;
    if t.db_overlapped {
        writeln!(f, "  DB writes overlap processing; DB write is active writer time, not an additional wall phase.")?;
        writeln!(f, "  MAG queue send/wait  : {:>10.3} s (summed worker-seconds, included in par-iter wall)", ns_to_s(t.mag_queue_wait_ns))?;
    }

    Ok(())
}

fn write_sample_reader_phases(f: &mut fs::File, t: &SampleTimings, threads: usize) -> Result<()> {
    use std::io::Write;
    writeln!(
        f,
        "  ---- Par-iter sub-phase sums (worker-seconds; {} readers, {} configured threads) ----",
        t.bam_reader_workers, threads
    )?;
    writeln!(
        f,
        "  BAM reader budget    : {} readers; estimated {} MiB each; start RSS {} MiB",
        t.bam_reader_workers, t.bam_reader_estimated_mib, t.bam_reader_start_rss_mib
    )?;
    writeln!(
        f,
        "  BAM reader open      : {:>10.3} s",
        ns_to_s(t.bam_open_ns)
    )?;
    writeln!(
        f,
        "  process_contig_stream: {:>10.3} s",
        ns_to_s(t.streaming_ns)
    )?;
    writeln!(
        f,
        "    . fetch seek       : {:>10.3} s",
        ns_to_s(t.stream_fetch_seek_ns)
    )?;
    writeln!(
        f,
        "    . record loop (htslib+prep): {:>10.3} s",
        ns_to_s(t.stream_records_ns)
    )?;
    writeln!(
        f,
        "    . process_read     : {:>10.3} s",
        ns_to_s(t.stream_process_read_ns)
    )?;
    writeln!(
        f,
        "    . finalize+cov     : {:>10.3} s",
        ns_to_s(t.stream_finalize_ns)
    )?;

    Ok(())
}

fn write_sample_feature_phases(f: &mut fs::File, t: &SampleTimings) -> Result<()> {
    use std::io::Write;
    writeln!(
        f,
        "  Terminal search      : {:.3} s (worker-seconds, included in feature calculation)",
        ns_to_s(t.terminal.search_ns)
    )?;
    writeln!(
        f,
        "    . DNA loading      : {:.3} s",
        ns_to_s(t.terminal.dna_ns)
    )?;
    writeln!(
        f,
        "    . cache waits      : {:.3} s",
        ns_to_s(t.terminal.wait_ns)
    )?;
    writeln!(
        f,
        "    . stored evidence  : {:.3} s",
        ns_to_s(t.terminal.evidence_ns)
    )?;
    writeln!(
        f,
        "    . output parsing   : {:.3} s",
        ns_to_s(t.terminal.parse_ns)
    )?;
    writeln!(
        f,
        "  Feature calculation  : {:>10.3} s",
        ns_to_s(t.feature_calc_ns)
    )?;
    writeln!(
        f,
        "    . dense encoding   : {:>10.3} s",
        ns_to_s(t.dense_encode_ns)
    )?;
    writeln!(
        f,
        "    . sparse encoding  : {:>10.3} s",
        ns_to_s(t.sparse_encode_ns)
    )?;
    writeln!(
        f,
        "    . preparation + metrics: {:>7.3} s",
        ns_to_s(
            t.feature_calc_ns
                .saturating_sub(t.dense_encode_ns + t.sparse_encode_ns)
        )
    )?;
    let sub_sum_ns = t.bam_open_ns + t.streaming_ns + t.feature_calc_ns;
    writeln!(f, "  (sum of above)       : {:>10.3} worker-seconds (overlapping work; not a wall-time estimate)", ns_to_s(sub_sum_ns))?;

    Ok(())
}

fn write_sample_db_phases(f: &mut fs::File, t: &SampleTimings) -> Result<()> {
    use std::io::Write;
    writeln!(f, "  ---- DB write sub-phases ----")?;
    writeln!(
        f,
        "  Insert sample        : {:>10.3} s",
        ns_to_s(t.insert_sample_ns)
    )?;
    writeln!(
        f,
        "  Write contig data    : {:>10.3} s",
        ns_to_s(t.write_contig_data_ns)
    )?;
    writeln!(
        f,
        "  Write MAG data       : {:>10.3} s",
        ns_to_s(t.mag_write_ns)
    )?;
    write_db_detail_timing(f, &t.db_detail)?;

    Ok(())
}

fn write_reference_setup_totals(f: &mut fs::File, pt: &PreSampleTimings) -> Result<()> {
    use std::io::Write;
    writeln!(f, "  ---- Pre-sample phases ----")?;
    writeln!(
        f,
        "  Annotation+FASTA parse: {:>9.3} s  [RSS: {:.0} MB]",
        pt.parse_secs, pt.parse_rss_mb
    )?;
    writeln!(
        f,
        "  DB create/open       : {:>10.3} s  [RSS: {:.0} MB]",
        pt.db_create_secs, pt.db_create_rss_mb
    )?;
    writeln!(
        f,
        "  Circularity detect   : {:>10.3} s  [RSS: {:.0} MB]",
        pt.circ_secs, pt.circ_rss_mb
    )?;
    writeln!(
        f,
        "  Autoblast            : {:>10.3} s  [RSS: {:.0} MB]",
        pt.autoblast_secs, pt.autoblast_rss_mb
    )?;

    Ok(())
}

fn write_reference_feature_totals(f: &mut fs::File, pt: &PreSampleTimings) -> Result<()> {
    use std::io::Write;
    writeln!(
        f,
        "  GC content + skew    : {:>10.3} s  [RSS: {:.0} MB]",
        pt.gc_secs[0], pt.gc_rss_mb
    )?;
    writeln!(f, "    compute            : {:>10.3} s", pt.gc_secs[1])?;
    writeln!(f, "    write blobs        : {:>10.3} s", pt.gc_secs[2])?;
    writeln!(f, "    update stats       : {:>10.3} s", pt.gc_secs[3])?;
    writeln!(
        f,
        "  Repeat blob conversion: {:>9.3} s  [RSS: {:.0} MB]",
        pt.repeat_blob_secs, pt.repeat_rss_mb
    )?;
    writeln!(
        f,
        "  Write MAGs           : {:>10.3} s  [RSS: {:.0} MB]",
        pt.write_mags_secs, pt.write_mags_rss_mb
    )?;
    writeln!(
        f,
        "  CDS index build      : {:>10.3} s  [RSS: {:.0} MB]",
        pt.cds_build_secs, pt.cds_build_rss_mb
    )?;

    Ok(())
}

fn write_sample_wall_totals(
    f: &mut fs::File,
    timings: &[SampleTimings],
    total_wall: std::time::Duration,
) -> Result<()> {
    use std::io::Write;
    writeln!(f, "  ---- Per-sample phases ----")?;
    writeln!(
        f,
        "  Header read          : {:>10.3} s",
        sum_sample_durations(timings, |t| t.header_read)
    )?;
    writeln!(
        f,
        "  Total read count     : {:>10.3} s",
        sum_sample_durations(timings, |t| t.total_read_count)
    )?;
    writeln!(
        f,
        "  Filter tids (pre-par): {:>10.3} s",
        sum_sample_durations(timings, |t| t.filter_tids)
    )?;
    writeln!(
        f,
        "  Par-iter wall        : {:>10.3} s",
        sum_sample_durations(timings, |t| t.par_iter_wall)
    )?;
    writeln!(
        f,
        "  Merge contig results : {:>10.3} s",
        sum_sample_durations(timings, |t| t.merge_results)
    )?;
    writeln!(
        f,
        "  DB write             : {:>10.3} s",
        sum_sample_durations(timings, |t| t.db_write)
    )?;
    write_sample_wall_relationship(f, timings, total_wall)?;
    Ok(())
}

fn write_reader_worker_totals(f: &mut fs::File, timings: &[SampleTimings]) -> Result<()> {
    use std::io::Write;
    writeln!(f, "  ---- Par-iter sub-phase sums ----")?;
    writeln!(
        f,
        "  BAM reader open      : {:>10.3} s",
        sum_sample_ns(timings, |t| t.bam_open_ns)
    )?;
    writeln!(
        f,
        "  process_contig_stream: {:>10.3} s",
        sum_sample_ns(timings, |t| t.streaming_ns)
    )?;
    writeln!(
        f,
        "    . fetch seek       : {:>10.3} s",
        sum_sample_ns(timings, |t| t.stream_fetch_seek_ns)
    )?;
    writeln!(
        f,
        "    . record loop (htslib+prep): {:>10.3} s",
        sum_sample_ns(timings, |t| t.stream_records_ns)
    )?;
    writeln!(
        f,
        "    . process_read     : {:>10.3} s",
        sum_sample_ns(timings, |t| t.stream_process_read_ns)
    )?;
    writeln!(
        f,
        "    . finalize+cov     : {:>10.3} s",
        sum_sample_ns(timings, |t| t.stream_finalize_ns)
    )?;

    Ok(())
}

fn write_feature_worker_totals(f: &mut fs::File, timings: &[SampleTimings]) -> Result<()> {
    use std::io::Write;
    writeln!(
        f,
        "  Terminal BLAST       : {:.3} worker-seconds",
        ns_to_s(timings.iter().map(|t| t.terminal.search_ns).sum())
    )?;
    writeln!(
        f,
        "  Terminal DNA loading : {:.3} worker-seconds",
        ns_to_s(timings.iter().map(|t| t.terminal.dna_ns).sum())
    )?;
    writeln!(
        f,
        "  Terminal cache waits : {:.3} worker-seconds",
        ns_to_s(timings.iter().map(|t| t.terminal.wait_ns).sum())
    )?;
    writeln!(
        f,
        "  Stored repeat lookup : {:.3} worker-seconds",
        ns_to_s(timings.iter().map(|t| t.terminal.evidence_ns).sum())
    )?;
    writeln!(
        f,
        "  Terminal parsing     : {:.3} worker-seconds",
        ns_to_s(timings.iter().map(|t| t.terminal.parse_ns).sum())
    )?;
    writeln!(
        f,
        "  Feature calculation  : {:>10.3} s",
        sum_sample_ns(timings, |t| t.feature_calc_ns)
    )?;
    writeln!(
        f,
        "    . dense encoding   : {:>10.3} s",
        sum_sample_ns(timings, |t| t.dense_encode_ns)
    )?;
    writeln!(
        f,
        "    . sparse encoding  : {:>10.3} s",
        sum_sample_ns(timings, |t| t.sparse_encode_ns)
    )?;

    Ok(())
}

fn write_db_worker_totals(f: &mut fs::File, timings: &[SampleTimings]) -> Result<()> {
    use std::io::Write;
    writeln!(f, "  ---- DB write sub-phase sums ----")?;
    writeln!(
        f,
        "  Insert sample        : {:>10.3} s",
        sum_sample_ns(timings, |t| t.insert_sample_ns)
    )?;
    writeln!(
        f,
        "  Write contig data    : {:>10.3} s",
        sum_sample_ns(timings, |t| t.write_contig_data_ns)
    )?;
    writeln!(
        f,
        "  Write MAG data       : {:>10.3} s",
        sum_sample_ns(timings, |t| t.mag_write_ns)
    )?;
    let db_total = crate::db::SampleWriteTimings {
        coverage_ns: timings.iter().map(|t| t.db_detail.coverage_ns).sum(),
        metrics_ns: timings.iter().map(|t| t.db_detail.metrics_ns).sum(),
        checkpoint_ns: timings.iter().map(|t| t.db_detail.checkpoint_ns).sum(),
        blob_append_ns: timings.iter().map(|t| t.db_detail.blob_append_ns).sum(),
        zoom_flush_ns: timings.iter().map(|t| t.db_detail.zoom_flush_ns).sum(),
        chunk_flush_ns: timings.iter().map(|t| t.db_detail.chunk_flush_ns).sum(),
        zoom_rows: timings.iter().map(|t| t.db_detail.zoom_rows).sum(),
        chunk_rows: timings.iter().map(|t| t.db_detail.chunk_rows).sum(),
        zoom_bytes: timings.iter().map(|t| t.db_detail.zoom_bytes).sum(),
        chunk_bytes: timings.iter().map(|t| t.db_detail.chunk_bytes).sum(),
    };
    write_db_detail_timing(f, &db_total)?;

    Ok(())
}

fn write_finalization_totals(
    f: &mut fs::File,
    ft: &FinalizeTimings,
    index_secs: f64,
    finalize_secs: f64,
    rss_before_finalize: f64,
    rss_after_finalize: f64,
) -> Result<()> {
    use std::io::Write;
    writeln!(f, "  ---- Post-sample phases ----")?;
    writeln!(
        f,
        "  RSS before finalize  : {:>10.0} MB",
        rss_before_finalize
    )?;
    writeln!(f, "  Build indexes        : {:>10.3} s", index_secs)?;
    writeln!(f, "  DB finalize          : {:>10.3} s", finalize_secs)?;
    writeln!(
        f,
        "    create_views       : {:>10.3} s",
        ft.create_views_secs
    )?;
    writeln!(
        f,
        "    cleanup_vars       : {:>10.3} s",
        ft.cleanup_vars_secs
    )?;
    writeln!(f, "    drop_empty_tables  : {:>10.3} s", ft.drop_empty_secs)?;
    writeln!(
        f,
        "    update_counts      : {:>10.3} s",
        ft.update_counts_secs
    )?;
    writeln!(f, "    CHECKPOINT         : {:>10.3} s", ft.checkpoint_secs)?;
    writeln!(
        f,
        "  RSS after finalize   : {:>10.0} MB",
        rss_after_finalize
    )?;

    Ok(())
}

fn write_memory_totals(f: &mut fs::File) -> Result<()> {
    use std::io::Write;
    writeln!(f, "  ---- Memory ----")?;
    let (current_rss, peak_rss) = get_rss_and_peak_mb();
    writeln!(f, "  Peak RSS (VmHWM)     : {:>10.0} MB", peak_rss)?;
    writeln!(f, "  Current RSS          : {:>10.0} MB", current_rss)?;
    writeln!(f)?;

    Ok(())
}

fn write_accounting_totals(
    f: &mut fs::File,
    pt: &PreSampleTimings,
    total_wall: std::time::Duration,
    run_start: std::time::Instant,
) -> Result<()> {
    use std::io::Write;
    let pre_sample_timed = pt.parse_secs
        + pt.db_create_secs
        + pt.circ_secs
        + pt.autoblast_secs
        + pt.gc_secs[0]
        + pt.repeat_blob_secs
        + pt.write_mags_secs;
    let sample_phase_wall = total_wall.as_secs_f64();
    let total_timed = pre_sample_timed + sample_phase_wall;
    let real_wall_secs = run_start.elapsed().as_secs_f64();
    let untimed = real_wall_secs - total_timed;
    writeln!(f, "  ---- Timed vs real ----")?;
    writeln!(f, "  Pre-sample timed     : {:>10.3} s", pre_sample_timed)?;
    writeln!(
        f,
        "  Sample phase (wall)  : {:>10.3} s  (CDS build + samples + finalize)",
        sample_phase_wall
    )?;
    writeln!(f, "  Total accounted      : {:>10.3} s", total_timed)?;
    writeln!(f, "  Wall-clock real      : {:>10.3} s", real_wall_secs)?;
    writeln!(
        f,
        "  Untimed (gap)        : {:>10.3} s  ({:.1}%)",
        untimed,
        if real_wall_secs > 0.0 {
            untimed / real_wall_secs * 100.0
        } else {
            0.0
        }
    )?;

    Ok(())
}

fn sum_sample_durations(
    timings: &[SampleTimings],
    g: fn(&SampleTimings) -> std::time::Duration,
) -> f64 {
    timings.iter().map(|t| g(t).as_secs_f64()).sum()
}

fn sum_sample_ns(timings: &[SampleTimings], g: fn(&SampleTimings) -> u64) -> f64 {
    timings.iter().map(|t| ns_to_s(g(t))).sum()
}

fn write_sample_wall_relationship(
    f: &mut fs::File,
    timings: &[SampleTimings],
    total_wall: std::time::Duration,
) -> Result<()> {
    use std::io::Write;
    writeln!(
        f,
        "  Total per-sample sum : {:>10.3} s",
        sum_sample_durations(timings, |t| t.total)
    )?;
    writeln!(
        f,
        "  Wall-clock (calc)    : {:>10.3} s",
        total_wall.as_secs_f64()
    )?;
    if timings.iter().any(|t| t.db_overlapped) {
        writeln!(
            f,
            "  Processing and DB write times overlap for streamed MAG samples."
        )?;
        writeln!(
            f,
            "  MAG queue send/wait  : {:>10.3} s (summed worker-seconds)",
            sum_sample_ns(timings, |t| t.mag_queue_wait_ns)
        )?;
    }

    Ok(())
}
