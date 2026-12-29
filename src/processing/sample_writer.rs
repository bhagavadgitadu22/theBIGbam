//! Dedicated sample database consumer for sample-parallel execution.
//! Filtering, write timing, checkpoints, and finalization retain their existing order.

use super::database_memory::{self, FatalSample};
use super::diagnostics::{get_rss_mb, log_sample_cleanup, write_sample_timing};
use super::writing::{
    checkpoint_sample, write_sample_payload, SampleData, SampleIdentity, SampleWriteDetails,
};
use super::{SampleResult, SampleTimings};
use crate::db::{DbWriter, FinalizeTimings};
use crate::terminal_repeats::TerminalRepeatSearch;
use anyhow::Result;
use indicatif::ProgressBar;
use std::fs;
use std::sync::{mpsc::Receiver, Arc};
use std::time::{Duration, Instant};

pub(super) struct Settings {
    pub(super) drop_empty: crate::types::DropEmpty,
    pub(super) expected_samples: usize,
    pub(super) fatal: FatalSample,
    pub(super) timing_threads: usize,
    pub(super) enable_timing_writer: bool,
    pub(super) terminal_repeats_writer: Option<Arc<TerminalRepeatSearch>>,
    pub(super) is_mag_mode: bool,
    pub(super) min_af: f64,
    pub(super) min_cov: f64,
    pub(super) mag_map_owned: Vec<(String, Vec<String>)>,
    pub(super) create_indexes: bool,
}

pub(super) struct WriterOutcome {
    pub(super) written_count: usize,
    pub(super) writing_time: Duration,
    pub(super) all_timings: Vec<SampleTimings>,
    pub(super) mag_drops: usize,
    pub(super) samples_no_coverage: usize,
    pub(super) ft: FinalizeTimings,
    pub(super) index_secs: f64,
    pub(super) finalize_secs: f64,
    pub(super) rss_before_finalize: f64,
    pub(super) rss_after_finalize: f64,
}

#[derive(Default)]
struct Counts {
    written_count: usize,
    mag_drops: usize,
    samples_no_coverage: usize,
    all_timings: Vec<SampleTimings>,
}

struct SampleWriter {
    db_writer: DbWriter,
    progress: ProgressBar,
    settings: Settings,
    timing_file: Option<fs::File>,
    counts: Counts,
}

pub(super) fn write_samples(
    db_writer: DbWriter,
    rx: Receiver<SampleResult>,
    progress: ProgressBar,
    timing_file: Option<fs::File>,
    settings: Settings,
) -> Result<WriterOutcome> {
    let write_start = Instant::now();
    let mut writer = SampleWriter {
        db_writer,
        progress,
        settings,
        timing_file,
        counts: Counts::default(),
    };
    for result in rx {
        writer.check_fatal()?;
        let name = result.sample_name.clone();
        match writer.write_result(result) {
            Err(error) if database_memory::is_oom(&error) => {
                let _ = writer.settings.fatal.set((name, format!("{error:#}")));
                break;
            }
            Err(error) => return Err(error),
            Ok(()) => database_memory::log(&writer.db_writer, &name, &mut writer.timing_file),
        }
    }
    // A failed producer may be the last (or only) sample, with nothing sent.
    writer.check_fatal()?;
    writer.finish(write_start)
}

impl SampleWriter {
    fn check_fatal(&mut self) -> Result<()> {
        if let Some((name, cause)) = self.settings.fatal.get() {
            return Err(database_memory::abort(
                &self.db_writer,
                name,
                cause,
                &mut self.timing_file,
            ));
        }
        Ok(())
    }

    fn write_result(&mut self, result: SampleResult) -> Result<()> {
        let identity = SampleIdentity {
            name: &result.sample_name,
            sequencing_type: result.sequencing_type,
            total_reads: result.total_reads,
            mapped_reads: result.mapped_reads,
            bai_mapped_reads: result.bai_mapped_reads,
            circular: result.is_circular,
        };
        let (data, dropped) = SampleData {
            presences: result.presences,
            packaging: result.packaging,
            misassembly: result.misassembly,
            microdiversity: result.microdiversity,
            side_misassembly: result.side_misassembly,
            topology: result.topology,
            feature_blobs: result.feature_blobs,
            mag_results: result.mag_results,
        }
        .filter(
            self.settings.is_mag_mode,
            &self.settings.mag_map_owned,
            self.settings.min_af,
            self.settings.min_cov,
        );
        self.counts.mag_drops += dropped;
        if data.presences.is_empty() {
            self.record_empty(&identity, result.timings, data)
        } else {
            self.write_payload(&identity, result.timings, data)
        }
    }

    fn record_empty(
        &mut self,
        identity: &SampleIdentity<'_>,
        timings: Option<SampleTimings>,
        data: SampleData,
    ) -> Result<()> {
        self.counts.samples_no_coverage += 1;
        let write_start = std::time::Instant::now();
        identity.insert(
            &self.db_writer,
            true,
            self.settings.min_af,
            self.settings.min_cov,
        )?;
        self.db_writer.sample_complete(identity.name)?;
        if let Some(mut t) = timings {
            SampleWriteDetails {
                insert_ns: write_start.elapsed().as_nanos() as u64,
                ..Default::default()
            }
            .apply(&mut t, write_start.elapsed());
            if let Some(ref mut f) = self.timing_file {
                write_sample_timing(f, &t, self.settings.timing_threads)?;
            }
            self.counts.all_timings.push(t);
        }
        drop(data);
        log_sample_cleanup(
            identity.name,
            self.settings.enable_timing_writer,
            &mut self.timing_file,
        );
        self.progress.inc(1);
        Ok(())
    }

    fn write_payload(
        &mut self,
        identity: &SampleIdentity<'_>,
        timings: Option<SampleTimings>,
        data: SampleData,
    ) -> Result<()> {
        let sample_write_start = std::time::Instant::now();
        let t_insert = std::time::Instant::now();
        let sample_id = identity.insert(
            &self.db_writer,
            false,
            self.settings.min_af,
            self.settings.min_cov,
        )?;
        let insert_ns = t_insert.elapsed().as_nanos() as u64;

        // Write all data for this sample
        let mut details = SampleWriteDetails {
            insert_ns,
            ..Default::default()
        };
        if let Err(error) = write_sample_payload(
            &self.db_writer,
            identity,
            sample_id,
            &data,
            self.settings.enable_timing_writer,
            &mut details,
        ) {
            if !database_memory::is_oom(&error) {
                self.db_writer
                    .sample_failed(identity.name, &format!("{error:#}"))?;
            }
            return Err(error);
        }
        self.counts.written_count += 1;
        self.progress.set_message(identity.name.to_owned());
        self.progress.inc(1);

        // Write per-sample timings incrementally to the log file
        self.record_normal_timing(timings, details, sample_write_start);

        self.complete_sample(identity, data)
    }

    fn complete_sample(&mut self, identity: &SampleIdentity<'_>, data: SampleData) -> Result<()> {
        drop(data);
        checkpoint_sample(
            &self.db_writer,
            identity.name,
            self.settings.enable_timing_writer,
            &mut self.timing_file,
        )?;
        self.db_writer.sample_complete(identity.name)?;
        log_sample_cleanup(
            identity.name,
            self.settings.enable_timing_writer,
            &mut self.timing_file,
        );
        Ok(())
    }

    fn record_normal_timing(
        &mut self,
        timings: Option<SampleTimings>,
        details: SampleWriteDetails,
        sample_write_start: Instant,
    ) {
        if let Some(mut t) = timings {
            details.apply(&mut t, sample_write_start.elapsed());
            if let Some(ref mut f) = self.timing_file {
                let _ = write_sample_timing(f, &t, self.settings.timing_threads);
            }
            self.counts.all_timings.push(t);
        }
    }

    fn finish(self, write_start: Instant) -> Result<WriterOutcome> {
        // Build query indexes
        let index_secs = if self.settings.create_indexes {
            self.db_writer.create_serve_indexes()?
        } else {
            0.0
        };

        // Finalize database
        let rss_before_finalize = get_rss_mb();
        let t_finalize = std::time::Instant::now();
        if let Some(search) = &self.settings.terminal_repeats_writer {
            search.persist(&self.db_writer)?;
        }
        self.db_writer.drop_empty(
            self.settings.drop_empty,
            self.counts.written_count + self.counts.samples_no_coverage == self.settings.expected_samples,
        )?;
        let ft = self.db_writer.finalize()?;
        let finalize_secs = t_finalize.elapsed().as_secs_f64();
        let rss_after_finalize = get_rss_mb();
        self.progress.finish();
        Ok(WriterOutcome {
            written_count: self.counts.written_count,
            writing_time: write_start.elapsed(),
            all_timings: self.counts.all_timings,
            mag_drops: self.counts.mag_drops,
            samples_no_coverage: self.counts.samples_no_coverage,
            ft,
            index_secs,
            finalize_secs,
            rss_before_finalize,
            rss_after_finalize,
        })
    }
}

#[cfg(test)]
mod tests;
