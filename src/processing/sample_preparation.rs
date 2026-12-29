//! Sample reference preparation and shared progress/reporting contracts.
//! These helpers complete before workers start and keep execution policies separate.

use super::annotation_data::DatabaseCdsSource;
use super::diagnostics::{get_rss_mb, PreSampleTimings};
use super::inputs::database_contig_lookup;
use super::{MagMemberLookup, ProcessConfig};
use crate::db::{DbWriter, FinalizeTimings};
use crate::features::ModuleFlags;
use crate::types::{ContigInfo, FeatureAnnotation};
use anyhow::Result;
use indicatif::{MultiProgress, ProgressBar, ProgressStyle};
use std::collections::HashMap;
use std::fs;
use std::sync::atomic::Ordering;

pub(super) struct SampleReferences<'a> {
    pub(super) mag_member_lookup: Option<MagMemberLookup>,
    pub(super) contig_by_name: HashMap<&'a str, (usize, i64)>,
    pub(super) cds_indexes: DatabaseCdsSource,
}

pub(super) fn prepare_references<'a>(
    contigs: &'a [ContigInfo],
    db_writer: &DbWriter,
    is_mag_mode: bool,
    annotations: Vec<FeatureAnnotation>,
    flags: ModuleFlags,
    pre_timings: &mut PreSampleTimings,
    timing_file: &mut Option<fs::File>,
) -> Result<SampleReferences<'a>> {
    let mag_member_lookup: Option<MagMemberLookup> = if is_mag_mode {
        Some(crate::database::mag_lookup::build_mag_member_lookup(db_writer)?)
    } else {
        None
    };

    // Build shared lookups once — avoids rebuilding per sample (critical for 2M+ contigs).
    let contig_by_name = database_contig_lookup(contigs, db_writer)?;
    let t_cds = std::time::Instant::now();
    drop(annotations);
    let cds_indexes = DatabaseCdsSource::from_connection(
        db_writer.lock_conn()?.try_clone()?,
        flags.mapping_metrics,
    )?;
    pre_timings.cds_build_secs = t_cds.elapsed().as_secs_f64();
    pre_timings.cds_build_rss_mb = get_rss_mb();
    log_preparation(timing_file, pre_timings);
    super::database_memory::log(db_writer, "before samples", timing_file);

    Ok(SampleReferences {
        mag_member_lookup,
        contig_by_name,
        cds_indexes,
    })
}

fn log_preparation(timing_file: &mut Option<fs::File>, pre_timings: &PreSampleTimings) {
    if let Some(ref mut f) = timing_file {
        use std::io::Write;
        let _ = writeln!(
            f,
            "  CDS index build      : {:>10.3} s  [RSS: {:.0} MB]",
            pre_timings.cds_build_secs, pre_timings.cds_build_rss_mb
        );
        let total_pre = pre_timings.parse_secs
            + pre_timings.db_create_secs
            + pre_timings.circ_secs
            + pre_timings.autoblast_secs
            + pre_timings.gc_secs[0]
            + pre_timings.repeat_blob_secs
            + pre_timings.write_mags_secs
            + pre_timings.cds_build_secs;
        let _ = writeln!(
            f,
            "  TOTAL pre-sample     : {:>10.3} s  [RSS: {:.0} MB]",
            total_pre,
            get_rss_mb()
        );
        let _ = f.flush();
    }
}

pub(super) enum ProgressKind {
    Processing,
    Writing,
}
impl ProgressKind {
    fn template(&self) -> &'static str {
        match self {
            Self::Processing => "{spinner:.green} Processing:  [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} {msg}",
            Self::Writing => "{spinner:.yellow} Writing:     [{elapsed_precise}] [{bar:40.yellow/red}] {pos}/{len} {msg}",
        }
    }
}

pub(super) fn progress_bar(
    total: usize,
    is_tty: bool,
    kind: ProgressKind,
    group: Option<&MultiProgress>,
) -> ProgressBar {
    let bar = if is_tty {
        ProgressBar::new(total as u64)
    } else {
        ProgressBar::hidden()
    };
    let bar = if let Some(group) = group {
        group.add(bar)
    } else {
        bar
    };
    if is_tty {
        bar.set_style(
            ProgressStyle::with_template(kind.template())
                .unwrap()
                .progress_chars("=>-"),
        );
        bar.enable_steady_tick(std::time::Duration::from_millis(100));
    }
    bar
}

pub(super) fn report_filtering(
    config: &ProcessConfig,
    samples_no_coverage: usize,
    mag_drops: usize,
) {
    if samples_no_coverage > 0 {
        eprintln!(
            "{} samples recorded with no coverage results retained after filtering",
            samples_no_coverage
        );
    }
    let dropped_contigs = config.contig_drops_counter.load(Ordering::Relaxed);
    if dropped_contigs > 0 {
        eprintln!(
            "{} contig/sample pairs failed coverage thresholds",
            dropped_contigs
        );
    }
    if mag_drops > 0 {
        eprintln!("{} MAG/sample pairs failed coverage thresholds", mag_drops);
    }
}

pub(super) fn report_zero_coverage(ft: &FinalizeTimings) {
    if ft.zero_coverage_contigs > 0 {
        eprintln!("INFO: {} contigs had no coverage in any sample (Contig rows retained, Number_of_samples=0)", ft.zero_coverage_contigs);
    }
    if ft.zero_coverage_mags > 0 {
        eprintln!(
            "INFO: {} MAGs had no coverage in any sample (MAG rows retained, Number_of_samples=0)",
            ft.zero_coverage_mags
        );
    }
}
