//! Parallel BAM producers: processing, progress, counters, and bounded delivery.

use super::annotation_data::CdsSource;
use super::database_memory::{is_oom, FatalSample};
use super::{
    process_sample, ContigLookup, MagMemberLookup, ProcessConfig, SampleProcessResult, SampleResult,
};
use crate::features::ModuleFlags;
use crate::types::RepeatsData;
use anyhow::Error;
use indicatif::ProgressBar;
use rayon::prelude::*;
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{
    atomic::{AtomicUsize, Ordering},
    mpsc::SyncSender,
};
use std::time::Instant;

pub(super) struct SampleWorkers<'a> {
    pub(super) flags: ModuleFlags,
    pub(super) config: &'a ProcessConfig,
    pub(super) circularity_map: &'a HashMap<PathBuf, bool>,
    pub(super) repeats: &'a [RepeatsData],
    pub(super) contig_by_name: &'a dyn ContigLookup,
    pub(super) cds_indexes: &'a dyn CdsSource,
    pub(super) mag_member_lookup: Option<&'a MagMemberLookup>,
    pub(super) fatal: &'a FatalSample,
    pub(super) tx: &'a SyncSender<SampleResult>,
    pub(super) process_pb: &'a ProgressBar,
    pub(super) is_tty: bool,
    pub(super) completed_count: &'a AtomicUsize,
    pub(super) failed_count: &'a AtomicUsize,
}

impl SampleWorkers<'_> {
    pub(super) fn run(&self, bam_files: &[PathBuf]) {
        // Already running samples can finish computing, but avoid opening any
        // new readers once the database writer or another producer hits OOM.
        let _: Option<()> = bam_files.par_iter().try_for_each(|bam_path| {
            if self.fatal.get().is_some() {
                return None;
            }
            self.process_one(bam_path);
            Some(())
        });
    }

    fn process_one(&self, bam_path: &Path) {
        let sample_start = Instant::now();
        let sample_circular = self.circularity_map.get(bam_path).copied().unwrap_or(false);
        match process_sample(
            bam_path,
            self.flags,
            self.config,
            sample_circular,
            self.repeats,
            self.contig_by_name,
            self.cds_indexes,
            self.mag_member_lookup,
        ) {
            Ok(_) if self.fatal.get().is_some() => (),
            Ok(r) => self.complete_success(r, sample_start),
            Err(e) => self.complete_failure(e, bam_path, sample_start),
        }
    }

    fn complete_success(&self, mut r: SampleProcessResult, sample_start: Instant) {
        let sample_time = sample_start.elapsed().as_secs_f64();
        if let Some(ref mut t) = r.timings {
            t.total = sample_start.elapsed();
        }
        self.completed_count.fetch_add(1, Ordering::SeqCst);
        let msg = format!("{} ({:.2}s)", r.sample_name, sample_time);
        self.report(msg);
        if self.tx.send(r.into()).is_err() {
            self.failed_count.fetch_add(1, Ordering::SeqCst);
        }
    }

    fn complete_failure(&self, e: Error, bam_path: &Path, sample_start: Instant) {
        if is_oom(&e) {
            let name = bam_path
                .file_stem()
                .unwrap_or_default()
                .to_string_lossy()
                .replace("_with_MD", "");
            let _ = self.fatal.set((name, format!("{e:#}")));
            return;
        }
        eprintln!("\nError processing {}: {}", bam_path.display(), e);
        let sample_time = sample_start.elapsed().as_secs_f64();
        self.completed_count.fetch_add(1, Ordering::SeqCst);
        self.failed_count.fetch_add(1, Ordering::SeqCst);
        let msg = format!(
            "{} (failed after {:.2}s)",
            bam_path.file_stem().unwrap_or_default().to_string_lossy(),
            sample_time
        );
        self.report(msg);
    }

    fn report(&self, msg: String) {
        self.process_pb.set_message(msg.clone());
        self.process_pb.inc(1);
        if !self.is_tty {
            eprintln!("{}", msg);
        }
    }
}

impl From<SampleProcessResult> for SampleResult {
    fn from(r: SampleProcessResult) -> Self {
        Self {
            sample_name: r.sample_name,
            sequencing_type: r.seq_type,
            total_reads: r.total_reads,
            mapped_reads: r.mapped_reads,
            bai_mapped_reads: r.bai_mapped_reads,
            is_circular: r.is_circular,
            feature_blobs: r.feature_blobs,
            presences: r.presences,
            packaging: r.packaging,
            misassembly: r.misassembly,
            microdiversity: r.microdiversity,
            side_misassembly: r.side_misassembly,
            topology: r.topology,
            timings: r.timings,
            mag_results: r.mag_results,
        }
    }
}

#[cfg(test)]
mod tests;
