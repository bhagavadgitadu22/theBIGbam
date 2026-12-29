//! Sample-mode dispatch and coordination of parallel producers/database consumer.

use super::database_memory::FatalSample;
use super::diagnostics::{finish_timing_log, timing_log_path, PreSampleTimings};
use super::sample_preparation::{self, ProgressKind, SampleReferences};
use super::sample_workers::SampleWorkers;
use super::sample_writer::{self, Settings, WriterOutcome};
use super::{process_samples_sequential, ProcessConfig, ProcessResult, SampleResult, ViewMode};
use crate::db::{DbWriter};
use crate::types::{RepeatsData};
use crate::features::ModuleFlags;
use crate::types::{ContigInfo, FeatureAnnotation};
use anyhow::Result;
use atty::Stream;
use indicatif::{MultiProgress, ProgressBar};
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::{
    atomic::{AtomicUsize, Ordering},
    mpsc::{sync_channel, SyncSender},
};
use std::thread::{self, JoinHandle};
use std::time::{Duration, Instant};

pub(super) struct RunInputs<'a> {
    pub(super) bam_files: &'a [PathBuf],
    pub(super) contigs: &'a [ContigInfo],
    pub(super) flags: ModuleFlags,
    pub(super) config: &'a ProcessConfig,
    pub(super) circularity_map: &'a HashMap<PathBuf, bool>,
    pub(super) repeats: &'a [RepeatsData],
    pub(super) output_db: &'a Path,
    pub(super) mag_contig_map: &'a [(String, Vec<String>)],
    pub(super) run_start: Instant,
    pub(super) create_indexes: bool,
}

pub(super) struct RunData {
    pub(super) db_writer: DbWriter,
    pub(super) annotations: Vec<FeatureAnnotation>,
    pub(super) timing_file: Option<fs::File>,
    pub(super) pre_timings: PreSampleTimings,
}

pub(super) fn process(inputs: RunInputs<'_>, data: RunData) -> Result<ProcessResult> {
    let is_tty = atty::is(Stream::Stderr);
    let start_time = Instant::now();
    if use_sequential(inputs.config.threads, inputs.contigs.len()) {
        return run_sequential(inputs, data, is_tty);
    }
    ParallelRun::new(inputs, data, is_tty, start_time)?.execute()
}

fn use_sequential(threads: usize, contigs: usize) -> bool {
    threads == 1 || contigs >= 500
}

fn run_sequential(inputs: RunInputs<'_>, data: RunData, is_tty: bool) -> Result<ProcessResult> {
    process_samples_sequential(
        inputs.bam_files,
        inputs.contigs,
        inputs.flags,
        inputs.config,
        inputs.circularity_map,
        data.db_writer,
        is_tty,
        inputs.repeats,
        data.annotations,
        inputs.output_db,
        data.timing_file,
        data.pre_timings,
        inputs.mag_contig_map,
        inputs.run_start,
        inputs.create_indexes,
    )
}

struct ParallelProgress {
    group: MultiProgress,
    processing: ProgressBar,
    writing: ProgressBar,
}
impl ParallelProgress {
    fn new(total: usize, is_tty: bool) -> Self {
        let group = MultiProgress::new();
        let processing =
            sample_preparation::progress_bar(total, is_tty, ProgressKind::Processing, Some(&group));
        let writing =
            sample_preparation::progress_bar(total, is_tty, ProgressKind::Writing, Some(&group));
        Self {
            group,
            processing,
            writing,
        }
    }
}

struct ParallelRun<'a> {
    inputs: RunInputs<'a>,
    is_tty: bool,
    start_time: Instant,
    progress: ParallelProgress,
    references: SampleReferences<'a>,
    fatal: FatalSample,
    tx: SyncSender<SampleResult>,
    writer_handle: JoinHandle<Result<WriterOutcome>>,
    completed_count: AtomicUsize,
    failed_count: AtomicUsize,
    pre_timings: PreSampleTimings,
}

impl<'a> ParallelRun<'a> {
    fn new(
        inputs: RunInputs<'a>,
        data: RunData,
        is_tty: bool,
        start_time: Instant,
    ) -> Result<Self> {
        let RunData {
            db_writer,
            annotations,
            mut timing_file,
            mut pre_timings,
        } = data;
        let progress = ParallelProgress::new(inputs.bam_files.len(), is_tty);
        // The >=500-contig case has already dispatched to sequential execution.
        let (tx, rx) = sync_channel::<SampleResult>(inputs.config.threads);
        let completed_count = AtomicUsize::new(0);
        let failed_count = AtomicUsize::new(0);
        let write_pb = progress.writing.clone();
        let settings = writer_settings(&inputs);
        let fatal = settings.fatal.clone();
        let references = sample_preparation::prepare_references(
            inputs.contigs,
            &db_writer,
            settings.is_mag_mode,
            annotations,
            inputs.flags,
            &mut pre_timings,
            &mut timing_file,
        )?;
        let writer_handle = thread::spawn(move || {
            sample_writer::write_samples(db_writer, rx, write_pb, timing_file, settings)
        });
        Ok(Self {
            inputs,
            is_tty,
            start_time,
            progress,
            references,
            fatal,
            tx,
            writer_handle,
            completed_count,
            failed_count,
            pre_timings,
        })
    }

    fn produce(&self) {
        SampleWorkers {
            flags: self.inputs.flags,
            config: self.inputs.config,
            circularity_map: self.inputs.circularity_map,
            repeats: self.inputs.repeats,
            contig_by_name: &self.references.contig_by_name,
            cds_indexes: &self.references.cds_indexes,
            mag_member_lookup: self.references.mag_member_lookup.as_ref(),
            fatal: &self.fatal,
            tx: &self.tx,
            process_pb: &self.progress.processing,
            is_tty: self.is_tty,
            completed_count: &self.completed_count,
            failed_count: &self.failed_count,
        }
        .run(self.inputs.bam_files);
    }

    fn execute(self) -> Result<ProcessResult> {
        self.produce();
        // Retain the lookup/CDS connection through writer finalization.
        let Self {
            inputs,
            start_time,
            progress,
            tx,
            writer_handle,
            failed_count,
            pre_timings,
            references: _references,
            ..
        } = self;
        drop(tx);
        progress.processing.finish();
        let processing_time = start_time.elapsed();
        let outcome = writer_handle
            .join()
            .map_err(|_| anyhow::anyhow!("Writer thread panicked"))??;
        sample_preparation::report_filtering(
            inputs.config,
            outcome.samples_no_coverage,
            outcome.mag_drops,
        );
        sample_preparation::report_zero_coverage(&outcome.ft);
        progress.group.clear().ok();
        let elapsed = start_time.elapsed();
        let failed = failed_count.load(Ordering::SeqCst);
        write_totals(&inputs, &pre_timings, &outcome, elapsed);
        Ok(ProcessResult {
            samples_processed: outcome.written_count,
            samples_failed: failed,
            samples_no_coverage: outcome.samples_no_coverage,
            total_time_secs: elapsed.as_secs_f64(),
            processing_time_secs: processing_time.as_secs_f64(),
            writing_time_secs: outcome.writing_time.as_secs_f64(),
        })
    }
}

fn writer_settings(inputs: &RunInputs<'_>) -> Settings {
    Settings {
        fatal: FatalSample::default(),
        timing_threads: inputs.config.threads,
        drop_empty: inputs.config.drop_empty,
        expected_samples: inputs.bam_files.len(),
        enable_timing_writer: inputs.config.enable_timing,
        terminal_repeats_writer: inputs.config.terminal_repeats.clone(),
        is_mag_mode: inputs.config.view_mode == ViewMode::Mag,
        min_af: inputs.config.min_aligned_fraction,
        min_cov: inputs.config.min_coverage_depth,
        mag_map_owned: inputs.mag_contig_map.to_vec(),
        create_indexes: inputs.create_indexes,
    }
}

fn write_totals(
    inputs: &RunInputs<'_>,
    pre_timings: &PreSampleTimings,
    outcome: &WriterOutcome,
    elapsed: Duration,
) {
    // Append grand totals to the timing log
    if inputs.config.enable_timing && !outcome.all_timings.is_empty() {
        let log_path = timing_log_path(inputs.output_db);
        match fs::OpenOptions::new().append(true).open(&log_path) {
            Ok(mut f) => {
                if let Err(e) = finish_timing_log(
                    &mut f,
                    &outcome.all_timings,
                    elapsed,
                    pre_timings,
                    inputs.run_start,
                    &outcome.ft,
                    outcome.index_secs,
                    outcome.finalize_secs,
                    outcome.rss_before_finalize,
                    outcome.rss_after_finalize,
                ) {
                    eprintln!("Warning: failed to write timing totals: {}", e);
                }
            }
            Err(e) => eprintln!("Warning: could not reopen timing log: {}", e),
        }
    }
}

#[cfg(test)]
mod tests;
