//! Sequential sample orchestration with separate collected-contig and streamed-MAG policies.

use super::database_memory;
use super::diagnostics::{
    finish_timing_log, get_rss_mb, log_cds_cache, log_sample_cleanup, write_sample_timing,
    PreSampleTimings,
};
use super::mag_stream::{process_mag_sample_streamed, MagStreamWrites};
use super::sample_preparation::{self, SampleReferences};
use super::sample_scheduling::{RunData, RunInputs};
use super::writing::{
    self, checkpoint_sample, write_sample_payload, SampleData, SampleIdentity, SampleWriteDetails,
};
use super::{
    mag_coverage_fails, process_sample, ProcessConfig, ProcessResult, SampleProcessResult,
    SampleTimings, ViewMode,
};
use crate::db::{DbWriter, FinalizeTimings};
use anyhow::Result;
use indicatif::ProgressBar;
use std::collections::HashSet;
use std::fs;
use std::path::Path;
use std::time::{Duration, Instant};

#[derive(Default)]
struct Counts {
    processed: usize,
    failed: usize,
    samples_no_coverage: usize,
    mag_drops: usize,
    processing_time_total: Duration,
    writing_time_total: Duration,
    all_timings: Vec<SampleTimings>,
}

#[derive(Debug, PartialEq, Eq)]
enum SampleCompletion {
    ReportDiagnostics,
    Advance,
}

struct SampleContext<'a> {
    bam_path: &'a Path,
    sample_start: Instant,
    sample_memory_name: String,
    sample_circular: bool,
}

struct SequentialRun<'a> {
    inputs: RunInputs<'a>,
    db_writer: DbWriter,
    is_tty: bool,
    start_time: Instant,
    pb: ProgressBar,
    references: SampleReferences<'a>,
    counts: Counts,
    timing_file: Option<fs::File>,
    pre_timings: PreSampleTimings,
}

pub(super) fn process(inputs: RunInputs<'_>, data: RunData, is_tty: bool) -> Result<ProcessResult> {
    let bam_files = inputs.bam_files;
    let start_time = Instant::now();
    let mut run = SequentialRun::new(inputs, data, is_tty, start_time)?;
    for bam_path in bam_files {
        run.process_one(bam_path)?;
    }
    run.finish()
}

impl<'a> SequentialRun<'a> {
    fn new(
        inputs: RunInputs<'a>,
        data: RunData,
        is_tty: bool,
        start_time: Instant,
    ) -> Result<Self> {
        let counts = Counts::default();
        let pb = sample_preparation::progress_bar(
            inputs.bam_files.len(),
            is_tty,
            sample_preparation::ProgressKind::Processing,
            None,
        );
        let RunData {
            db_writer,
            annotations,
            mut timing_file,
            mut pre_timings,
        } = data;
        let references = sample_preparation::prepare_references(
            inputs.contigs,
            &db_writer,
            inputs.config.view_mode == ViewMode::Mag,
            annotations,
            inputs.flags,
            &mut pre_timings,
            &mut timing_file,
        )?;
        Ok(Self {
            inputs,
            db_writer,
            is_tty,
            start_time,
            pb,
            references,
            counts,
            timing_file,
            pre_timings,
        })
    }

    fn process_one(&mut self, bam_path: &Path) -> Result<()> {
        let sample_start = Instant::now();
        let sample_memory_name = bam_path
            .file_stem()
            .unwrap_or_default()
            .to_string_lossy()
            .replace("_with_MD", "");
        let sample_circular = self
            .inputs
            .circularity_map
            .get(bam_path)
            .copied()
            .unwrap_or(false);
        let sample = SampleContext {
            bam_path,
            sample_start,
            sample_memory_name,
            sample_circular,
        };
        match self.run_sample(&sample) {
            Err(error) if database_memory::is_oom(&error) => Err(database_memory::abort(
                &self.db_writer,
                &sample.sample_memory_name,
                &format!("{error:#}"),
                &mut self.timing_file,
            )),
            outcome => {
                database_memory::log(
                    &self.db_writer,
                    &sample.sample_memory_name,
                    &mut self.timing_file,
                );
                outcome
            }
        }
    }

    fn run_sample(&mut self, sample: &SampleContext<'_>) -> Result<()> {
        if let Some(lookup) = self.references.mag_member_lookup.as_ref() {
            let outcome = process_mag_sample_streamed(
                sample.bam_path,
                self.inputs.flags,
                self.inputs.config,
                sample.sample_circular,
                self.inputs.repeats,
                &self.references.contig_by_name,
                &self.references.cds_indexes,
                lookup,
                &self.db_writer,
            );
            self.handle_mag(outcome, sample)?;
            self.report_diagnostics(sample);
            return Ok(());
        }
        if self.process_contig(sample)? == SampleCompletion::ReportDiagnostics {
            self.report_diagnostics(sample);
        }
        Ok(())
    }

    fn report_diagnostics(&mut self, sample: &SampleContext<'_>) {
        log_cds_cache(
            &self.references.cds_indexes,
            &sample.sample_memory_name,
            self.inputs.config.enable_timing,
            &mut self.timing_file,
        );
        log_sample_cleanup(
            &sample.sample_memory_name,
            self.inputs.config.enable_timing,
            &mut self.timing_file,
        );
    }

    fn report(&self, msg: String) {
        self.pb.set_message(msg.clone());
        self.pb.inc(1);
        if !self.is_tty {
            eprintln!("{}", msg);
        }
    }

    fn handle_mag(
        &mut self,
        outcome: Result<(SampleProcessResult, MagStreamWrites)>,
        sample: &SampleContext<'_>,
    ) -> Result<()> {
        match outcome {
            Ok((result, writes)) => self.handle_mag_success(result, writes, sample)?,
            Err(error) if database_memory::is_oom(&error) => return Err(error),
            Err(error) => {
                self.counts.failed += 1;
                self.counts.processing_time_total += sample.sample_start.elapsed();
                self.pb.inc(1);
                self.db_writer
                    .sample_failed(&sample.sample_memory_name, &format!("{error:#}"))?;
                eprintln!(
                    "Error processing {}: {:#}",
                    sample.bam_path.display(),
                    error
                );
            }
        }
        Ok(())
    }

    fn handle_mag_success(
        &mut self,
        mut result: SampleProcessResult,
        writes: MagStreamWrites,
        sample: &SampleContext<'_>,
    ) -> Result<()> {
        self.counts.processing_time_total += sample.sample_start.elapsed();
        self.counts.writing_time_total += writes.write_time;
        self.record_mag_counts(&result, &writes);
        self.record_mag_timing(&mut result.timings, writes, sample)?;
        self.complete_mag_sample(&result.sample_name)?;
        let msg = format!(
            "{} ({:.2}s)",
            result.sample_name,
            sample.sample_start.elapsed().as_secs_f64()
        );
        self.report(msg);
        Ok(())
    }

    fn record_mag_counts(&mut self, result: &SampleProcessResult, writes: &MagStreamWrites) {
        // Absent groups have zero coverage; retain existing drop counts.
        let known: HashSet<&str> = result
            .mag_results
            .iter()
            .map(|(name, _, _)| name.as_str())
            .collect();
        let missing_drops = if mag_coverage_fails(
            0.0,
            0.0,
            self.inputs.config.min_aligned_fraction,
            self.inputs.config.min_coverage_depth,
        ) {
            self.inputs
                .mag_contig_map
                .iter()
                .filter(|(name, _)| !known.contains(name.as_str()))
                .count()
        } else {
            0
        };
        self.counts.mag_drops += writes.mag_drops + missing_drops;
        if writes.coverage_rows == 0 {
            self.counts.samples_no_coverage += 1;
            writing::report_empty_sample(
                &result.sample_name,
                result.bai_mapped_reads,
                true,
                self.inputs.config.min_aligned_fraction,
                self.inputs.config.min_coverage_depth,
            );
        } else {
            self.counts.processed += 1;
        }
    }

    fn record_mag_timing(
        &mut self,
        timings: &mut Option<SampleTimings>,
        writes: MagStreamWrites,
        sample: &SampleContext<'_>,
    ) -> Result<()> {
        if let Some(ref mut t) = timings {
            t.db_overlapped = true;
            t.db_write = writes.write_time;
            t.insert_sample_ns = writes.insert_ns;
            t.write_contig_data_ns = writes.contig_ns;
            t.mag_write_ns = writes.mag_ns;
            t.db_detail = writes.detail;
            t.total = sample.sample_start.elapsed();
            if let Some(ref mut f) = self.timing_file {
                write_sample_timing(f, t, self.inputs.config.threads)?;
            }
            self.counts.all_timings.push(t.clone());
        }
        Ok(())
    }

    fn complete_mag_sample(&mut self, name: &str) -> Result<()> {
        let checkpoint_start = std::time::Instant::now();
        let rss_before = if self.inputs.config.enable_timing {
            get_rss_mb()
        } else {
            0.0
        };
        self.db_writer.checkpoint()?;
        self.db_writer.sample_complete(name)?;
        if self.inputs.config.enable_timing {
            use std::io::Write;
            if let Some(ref mut f) = self.timing_file {
                writeln!(
                    f,
                    "  checkpoint           : {:>10.3} s  [RSS: {:.0} → {:.0} MB]",
                    checkpoint_start.elapsed().as_secs_f64(),
                    rss_before,
                    get_rss_mb()
                )?;
            }
        }
        Ok(())
    }

    fn process_contig(&mut self, sample: &SampleContext<'_>) -> Result<SampleCompletion> {
        match process_sample(
            sample.bam_path,
            self.inputs.flags,
            self.inputs.config,
            sample.sample_circular,
            self.inputs.repeats,
            &self.references.contig_by_name,
            &self.references.cds_indexes,
            self.references.mag_member_lookup.as_ref(),
        ) {
            Ok(r) => self.handle_contig_success(r, sample),
            Err(e) if database_memory::is_oom(&e) => Err(e),
            Err(e) => {
                self.db_writer
                    .sample_failed(&sample.sample_memory_name, &format!("{e:#}"))?;
                eprintln!("\nError processing {}: {:#}", sample.bam_path.display(), e);
                self.counts.failed += 1;
                self.counts.processing_time_total += sample.sample_start.elapsed();
                let msg = "ERR".to_string();
                self.pb.set_message(msg.clone());
                self.pb.inc(1);
                if !self.is_tty {
                    eprintln!("{}", msg);
                }
                Ok(SampleCompletion::ReportDiagnostics)
            }
        }
    }

    fn handle_contig_success(
        &mut self,
        mut r: SampleProcessResult,
        sample: &SampleContext<'_>,
    ) -> Result<SampleCompletion> {
        let process_elapsed = sample.sample_start.elapsed();
        self.counts.processing_time_total += process_elapsed;

        let identity = SampleIdentity {
            name: &r.sample_name,
            sequencing_type: r.seq_type,
            total_reads: r.total_reads,
            mapped_reads: r.mapped_reads,
            bai_mapped_reads: r.bai_mapped_reads,
            circular: r.is_circular,
        };
        let (data, dropped) = SampleData {
            presences: r.presences,
            packaging: r.packaging,
            misassembly: r.misassembly,
            microdiversity: r.microdiversity,
            side_misassembly: r.side_misassembly,
            topology: r.topology,
            feature_blobs: r.feature_blobs,
            mag_results: r.mag_results,
        }
        .filter(
            self.inputs.config.view_mode == ViewMode::Mag,
            self.inputs.mag_contig_map,
            self.inputs.config.min_aligned_fraction,
            self.inputs.config.min_coverage_depth,
        );
        self.counts.mag_drops += dropped;
        if data.presences.is_empty() {
            return self.record_empty(&identity, &mut r.timings, data, sample);
        }
        self.write_contig(&identity, &mut r.timings, data, sample)
    }

    fn record_empty(
        &mut self,
        identity: &SampleIdentity<'_>,
        timings: &mut Option<SampleTimings>,
        data: SampleData,
        sample: &SampleContext<'_>,
    ) -> Result<SampleCompletion> {
        self.counts.samples_no_coverage += 1;
        let write_start = std::time::Instant::now();
        identity.insert(
            &self.db_writer,
            true,
            self.inputs.config.min_aligned_fraction,
            self.inputs.config.min_coverage_depth,
        )?;
        self.db_writer.sample_complete(identity.name)?;
        self.counts.writing_time_total += write_start.elapsed();
        self.record_empty_timing(timings, write_start, sample)?;
        drop(data);
        log_sample_cleanup(
            &sample.sample_memory_name,
            self.inputs.config.enable_timing,
            &mut self.timing_file,
        );
        let msg = format!(
            "{} ({:.2}s)",
            identity.name,
            sample.sample_start.elapsed().as_secs_f64()
        );
        self.pb.set_message(msg.clone());
        self.pb.inc(1);
        if !self.is_tty {
            eprintln!("{}", msg);
        }
        return Ok(SampleCompletion::Advance);
    }

    fn record_empty_timing(
        &mut self,
        timings: &mut Option<SampleTimings>,
        write_start: Instant,
        sample: &SampleContext<'_>,
    ) -> Result<()> {
        if let Some(ref mut t) = timings {
            SampleWriteDetails {
                insert_ns: write_start.elapsed().as_nanos() as u64,
                ..Default::default()
            }
            .apply(t, write_start.elapsed());
            t.total = sample.sample_start.elapsed();
            if let Some(ref mut f) = self.timing_file {
                write_sample_timing(f, t, self.inputs.config.threads)?;
            }
            self.counts.all_timings.push(t.clone());
        }

        Ok(())
    }

    fn write_contig(
        &mut self,
        identity: &SampleIdentity<'_>,
        timings: &mut Option<SampleTimings>,
        data: SampleData,
        sample: &SampleContext<'_>,
    ) -> Result<SampleCompletion> {
        let write_start = std::time::Instant::now();

        // Insert sample
        let t_insert = std::time::Instant::now();
        let sample_id = match identity.insert(
            &self.db_writer,
            false,
            self.inputs.config.min_aligned_fraction,
            self.inputs.config.min_coverage_depth,
        ) {
            Ok(id) => id,
            Err(e) if database_memory::is_oom(&e) => return Err(e),
            Err(e) => {
                eprintln!("\nError inserting sample {}: {:#}", identity.name, e);
                self.counts.failed += 1;
                drop(data);
                log_sample_cleanup(
                    &sample.sample_memory_name,
                    self.inputs.config.enable_timing,
                    &mut self.timing_file,
                );
                self.pb.inc(1);
                return Ok(SampleCompletion::Advance);
            }
        };
        let insert_ns = t_insert.elapsed().as_nanos() as u64;
        self.persist_contig(
            identity,
            timings,
            data,
            sample_id,
            insert_ns,
            write_start,
            sample,
        )
    }

    fn persist_contig(
        &mut self,
        identity: &SampleIdentity<'_>,
        timings: &mut Option<SampleTimings>,
        data: SampleData,
        sample_id: i64,
        insert_ns: u64,
        write_start: Instant,
        sample: &SampleContext<'_>,
    ) -> Result<SampleCompletion> {
        let mut details = SampleWriteDetails {
            insert_ns,
            ..Default::default()
        };
        let write_succeeded =
            self.write_payload_status(identity, sample_id, &data, &mut details)?;
        self.counts.writing_time_total += write_start.elapsed();
        self.record_contig_timing(timings, details, write_start, sample);
        drop(data);
        checkpoint_sample(
            &self.db_writer,
            identity.name,
            self.inputs.config.enable_timing,
            &mut self.timing_file,
        )?;
        if write_succeeded {
            self.db_writer.sample_complete(identity.name)?;
        }
        let total_sample_time = sample.sample_start.elapsed().as_secs_f64();
        let msg = format!("{} ({:.2}s)", identity.name, total_sample_time);
        self.pb.set_message(msg.clone());
        self.pb.inc(1);
        if !self.is_tty {
            eprintln!("{}", msg);
        }
        Ok(SampleCompletion::ReportDiagnostics)
    }

    fn write_payload_status(
        &mut self,
        identity: &SampleIdentity<'_>,
        sample_id: i64,
        data: &SampleData,
        details: &mut SampleWriteDetails,
    ) -> Result<bool> {
        if let Err(e) = write_sample_payload(
            &self.db_writer,
            identity,
            sample_id,
            data,
            self.inputs.config.enable_timing,
            details,
        ) {
            if database_memory::is_oom(&e) {
                return Err(e);
            }
            eprintln!("\nError writing data for {}: {:#}", identity.name, e);
            self.db_writer
                .sample_failed(identity.name, &format!("{e:#}"))?;
            self.counts.failed += 1;
        } else {
            self.counts.processed += 1;
            return Ok(true);
        }
        Ok(false)
    }

    fn record_contig_timing(
        &mut self,
        timings: &mut Option<SampleTimings>,
        details: SampleWriteDetails,
        write_start: Instant,
        sample: &SampleContext<'_>,
    ) {
        if let Some(ref mut t) = timings {
            details.apply(t, write_start.elapsed());
            t.total = sample.sample_start.elapsed();
            if let Some(ref mut f) = self.timing_file {
                let _ = write_sample_timing(f, t, self.inputs.config.threads);
            }
            self.counts.all_timings.push(t.clone());
        }
    }

    fn finish(self) -> Result<ProcessResult> {
        let Self {
            inputs,
            db_writer,
            is_tty,
            start_time,
            pb,
            references: _references,
            counts,
            mut timing_file,
            pre_timings,
        } = self;
        sample_preparation::report_filtering(
            inputs.config,
            counts.samples_no_coverage,
            counts.mag_drops,
        );
        let finalization = finalize_database(db_writer, inputs.config, inputs.create_indexes, counts.failed == 0)?;
        pb.finish_with_message("Done");
        if !is_tty {
            eprintln!("Done ({:.2}s)", start_time.elapsed().as_secs_f64());
        }
        write_totals(
            &inputs,
            &mut timing_file,
            &counts,
            &pre_timings,
            start_time,
            &finalization,
        );
        Ok(ProcessResult {
            samples_processed: counts.processed,
            samples_failed: counts.failed,
            samples_no_coverage: counts.samples_no_coverage,
            total_time_secs: start_time.elapsed().as_secs_f64(),
            processing_time_secs: counts.processing_time_total.as_secs_f64(),
            writing_time_secs: counts.writing_time_total.as_secs_f64(),
        })
    }
}

struct RunFinalization {
    ft: FinalizeTimings,
    index_secs: f64,
    finalize_secs: f64,
    rss_before_finalize: f64,
    rss_after_finalize: f64,
}
fn finalize_database(
    db_writer: DbWriter,
    config: &ProcessConfig,
    create_indexes: bool,
    complete: bool,
) -> Result<RunFinalization> {
    // Build query indexes
    let index_secs = if create_indexes {
        db_writer.create_serve_indexes()?
    } else {
        0.0
    };

    // Finalize database
    let rss_before_finalize = get_rss_mb();
    let t_finalize = std::time::Instant::now();
    if let Some(search) = &config.terminal_repeats {
        search.persist(&db_writer)?;
    }
    db_writer.drop_empty(config.drop_empty, complete)?;
    let ft = db_writer.finalize()?;
    let finalize_secs = t_finalize.elapsed().as_secs_f64();
    sample_preparation::report_zero_coverage(&ft);
    let rss_after_finalize = get_rss_mb();
    Ok(RunFinalization {
        ft,
        index_secs,
        finalize_secs,
        rss_before_finalize,
        rss_after_finalize,
    })
}

fn write_totals(
    inputs: &RunInputs<'_>,
    timing_file: &mut Option<fs::File>,
    counts: &Counts,
    pre_timings: &PreSampleTimings,
    start_time: Instant,
    finalization: &RunFinalization,
) {
    // Append grand totals to the timing log
    if inputs.config.enable_timing && !counts.all_timings.is_empty() {
        if let Some(ref mut f) = timing_file {
            if let Err(e) = finish_timing_log(
                f,
                &counts.all_timings,
                start_time.elapsed(),
                pre_timings,
                inputs.run_start,
                &finalization.ft,
                finalization.index_secs,
                finalization.finalize_secs,
                finalization.rss_before_finalize,
                finalization.rss_after_finalize,
            ) {
                eprintln!("Warning: failed to write timing totals: {}", e);
            }
        }
    }
}

#[cfg(test)]
mod tests;
