//! Calculate pipeline orchestration: validate, prepare references/database, then execute.
//! Data stays explicit at the transitions between preparation and sample work.

use super::diagnostics::{get_rss_mb, open_timing_log, print_summary, PreSampleTimings};
use super::inputs::{read_mapping_headers, validate_inputs};
use super::reference_processing::{self, ReferenceProcessing, ReferenceProcessor};
use super::references::{self, PreparedReferences};
use super::{
    database_setup, finalization, process_samples_parallel, runtime, BlastMode, ProcessConfig,
    ProcessResult, ViewMode,
};
use crate::reference_sequences::SequenceStore;
use crate::db::{DbWriter};
use crate::types::{RepeatsData};
use crate::features::ModuleFlags;
use crate::types::{ContigInfo, FeatureAnnotation};
use anyhow::{Context, Result};
use rust_htslib::htslib;
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Clone, Copy)]
pub(super) struct RunInputs<'a> {
    pub(super) genbank_path: &'a Path,
    pub(super) assembly_path: &'a Path,
    pub(super) bam_files: &'a [PathBuf],
    pub(super) output_db: &'a Path,
    pub(super) modules: &'a [String],
    pub(super) config: &'a ProcessConfig,
    pub(super) create_indexes: bool,
    pub(super) extend_db: &'a Path,
    pub(super) command_line: &'a str,
}

/// Database-backed references after transient annotation payloads have been released.
struct PreparedRun {
    contigs: Vec<ContigInfo>,
    annotations: Vec<FeatureAnnotation>,
    mag_contig_map: Vec<(String, Vec<String>)>,
    sequence_store: Option<SequenceStore>,
    db_writer: DbWriter,
    new_contigs_for_blast: Option<Vec<ContigInfo>>,
    repeats_from_db: Vec<RepeatsData>,
    persisted_annotation_count: usize,
}

/// Run-scoped inputs and diagnostics; biological work stays in focused modules.
struct Pipeline<'a> {
    inputs: RunInputs<'a>,
    timing_file: Option<fs::File>,
    pre_timings: PreSampleTimings,
    run_start: Instant,
}

pub(super) fn run(inputs: RunInputs<'_>) -> Result<ProcessResult> {
    let run_start = initialize(&inputs)?;
    let mut pipeline = Pipeline::new(inputs, run_start);
    let references = pipeline.parse_references()?;
    let mut prepared = pipeline.open_database(references)?;
    let circularity_map = pipeline.detect_circularity(&mut prepared.db_writer)?;
    let evidence = pipeline.prepare_evidence(&mut prepared)?;
    if inputs.bam_files.is_empty() {
        return finalization::finish_annotations(
            prepared.db_writer,
            prepared.contigs.len(),
            prepared.persisted_annotation_count,
            inputs.create_indexes,
            inputs.config.enable_timing,
            &mut pipeline.timing_file,
        );
    }
    pipeline.process_samples(prepared, circularity_map, evidence)
}

fn initialize(inputs: &RunInputs<'_>) -> Result<Instant> {
    let RunInputs {
        config,
        bam_files,
        modules,
        ..
    } = *inputs;
    anyhow::ensure!(
        config.blast != BlastMode::Mag || config.view_mode == ViewMode::Mag,
        "--blast mag requires --view mag"
    );
    unsafe {
        htslib::hts_set_log_level(htslib::htsLogLevel_HTS_LOG_ERROR);
    }

    rayon::ThreadPoolBuilder::new()
        .num_threads(config.threads)
        .build_global()
        .ok();

    let t_run_start = std::time::Instant::now();

    // 1. Strict upfront validation — fail early with actionable errors
    if !bam_files.is_empty() {
        validate_inputs(bam_files, modules)?;
    }
    Ok(t_run_start)
}

impl<'a> Pipeline<'a> {
    fn new(inputs: RunInputs<'a>, run_start: Instant) -> Self {
        let RunInputs {
            config,
            output_db,
            bam_files,
            command_line,
            ..
        } = inputs;
        let timing_file: Option<fs::File> = if config.enable_timing {
            match open_timing_log(output_db, config.threads, bam_files.len(), command_line) {
                Ok(f) => Some(f),
                Err(e) => {
                    eprintln!("Warning: could not open timing log: {}", e);
                    None
                }
            }
        } else {
            None
        };
        Self {
            inputs,
            timing_file,
            pre_timings: PreSampleTimings::default(),
            run_start,
        }
    }

    fn parse_references(&mut self) -> Result<PreparedReferences> {
        let inputs = self.inputs;
        let config = inputs.config;
        eprintln!();
        eprintln!("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
        eprintln!("### Parsing input files...");
        eprintln!();
        let t_parse = if config.enable_timing {
            Some(std::time::Instant::now())
        } else {
            None
        };
        let prepared = references::prepare_references(
            inputs.genbank_path,
            inputs.assembly_path,
            inputs.bam_files,
            inputs.output_db,
            config,
            !inputs.extend_db.as_os_str().is_empty(),
            &mut self.timing_file,
        )?;
        self.pre_timings.parse_secs = t_parse.map(|t| t.elapsed().as_secs_f64()).unwrap_or(0.0);
        self.pre_timings.parse_rss_mb = if config.enable_timing {
            get_rss_mb()
        } else {
            0.0
        };
        self.log_parsing();
        Ok(prepared)
    }

    fn log_parsing(&mut self) {
        let PreSampleTimings {
            parse_secs,
            parse_rss_mb,
            ..
        } = self.pre_timings;
        let timing_file = &mut self.timing_file;
        if let Some(ref mut f) = timing_file {
            use std::io::Write;
            let _ = writeln!(f);
            let _ = writeln!(f, "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
            let _ = writeln!(f, "### Pre-sample phases");
            let _ = writeln!(f);
            let _ = writeln!(
                f,
                "  Annotation+FASTA parse: {:>9.3} s  [RSS: {:.0} MB]",
                parse_secs, parse_rss_mb
            );
            let _ = f.flush();
        }
    }

    fn open_database(&mut self, mut references: PreparedReferences) -> Result<PreparedRun> {
        let inputs = self.inputs;
        let config = inputs.config;
        let output_db = inputs.output_db;
        if let Some(parent) = output_db.parent() {
            fs::create_dir_all(parent).context("Failed to create output directory")?;
        }

        std::thread::sleep(std::time::Duration::from_millis(50));
        let t_db_create = if config.enable_timing {
            Some(Instant::now())
        } else {
            None
        };
        let (db_writer, new_contigs, repeats) = database_setup::prepare_database(
            &mut references,
            output_db,
            inputs.extend_db,
            inputs.modules,
            config,
            !inputs.bam_files.is_empty(),
            !inputs.genbank_path.as_os_str().is_empty(),
        )?;
        let mut prepared = release_import_data(references, db_writer, new_contigs, repeats);
        prepared
            .db_writer
            .prepare_terminase_cache(ModuleFlags::from_modules(inputs.modules).phagetermini)?;
        prepared.db_writer.write_blast_mode(config.blast.as_str())?;
        self.pre_timings.db_create_secs = t_db_create
            .map(|t| t.elapsed().as_secs_f64())
            .unwrap_or(0.0);
        self.pre_timings.db_create_rss_mb = if config.enable_timing {
            get_rss_mb()
        } else {
            0.0
        };
        self.log_database_setup();
        Ok(prepared)
    }

    fn log_database_setup(&mut self) {
        let PreSampleTimings {
            db_create_secs,
            db_create_rss_mb,
            ..
        } = self.pre_timings;
        let timing_file = &mut self.timing_file;
        if let Some(ref mut f) = timing_file {
            use std::io::Write;
            let _ = writeln!(
                f,
                "  DB create/open       : {:>10.3} s  [RSS: {:.0} MB]",
                db_create_secs, db_create_rss_mb
            );
            let _ = f.flush();
        }
    }

    fn detect_circularity(&mut self, writer: &mut DbWriter) -> Result<HashMap<PathBuf, bool>> {
        let inputs = self.inputs;
        let config = inputs.config;
        let t_circ = if config.enable_timing {
            Some(Instant::now())
        } else {
            None
        };
        let circularity_map = if !inputs.bam_files.is_empty() {
            read_mapping_headers(inputs.bam_files, writer)?
        } else {
            HashMap::new()
        };
        self.pre_timings.circ_secs = t_circ.map(|t| t.elapsed().as_secs_f64()).unwrap_or(0.0);
        self.pre_timings.circ_rss_mb = if config.enable_timing {
            get_rss_mb()
        } else {
            0.0
        };
        self.log_circularity(&circularity_map);
        Ok(circularity_map)
    }

    fn log_circularity(&mut self, circularity_map: &HashMap<PathBuf, bool>) {
        let PreSampleTimings {
            circ_secs,
            circ_rss_mb,
            ..
        } = self.pre_timings;
        let bam_files = self.inputs.bam_files;
        let timing_file = &mut self.timing_file;
        if let Some(ref mut f) = timing_file {
            use std::io::Write;
            let _ = writeln!(
                f,
                "  Circularity detect   : {:>10.3} s  [RSS: {:.0} MB]",
                circ_secs, circ_rss_mb
            );
            for bam_path in bam_files {
                let sample = bam_path
                    .file_stem()
                    .unwrap_or_default()
                    .to_string_lossy()
                    .replace("_with_MD", "");
                let _ = writeln!(
                    f,
                    "  Sample '{}': circular={}",
                    sample,
                    circularity_map.get(bam_path).copied().unwrap_or(false)
                );
            }
            let _ = f.flush();
        }
    }

    fn prepare_evidence(&mut self, prepared: &mut PreparedRun) -> Result<ReferenceProcessing> {
        let inputs = self.inputs;
        reference_processing::spool_sequences(
            &mut prepared.contigs,
            &mut prepared.new_contigs_for_blast,
            &mut prepared.sequence_store,
            inputs.output_db,
        )?;
        ReferenceProcessor {
            writer: &prepared.db_writer,
            config: inputs.config,
            timing_file: &mut self.timing_file,
        }
        .process(
            &prepared.contigs,
            prepared
                .new_contigs_for_blast
                .as_deref()
                .unwrap_or(&prepared.contigs),
            &mut prepared.sequence_store,
            &prepared.mag_contig_map,
            ModuleFlags::from_modules(inputs.modules).phagetermini,
            !inputs.extend_db.as_os_str().is_empty(),
            std::mem::take(&mut prepared.repeats_from_db),
        )
    }

    fn process_samples(
        mut self,
        mut prepared: PreparedRun,
        circularity_map: HashMap<PathBuf, bool>,
        evidence: ReferenceProcessing,
    ) -> Result<ProcessResult> {
        let inputs = self.inputs;
        let RunInputs {
            bam_files,
            modules,
            config,
            ..
        } = inputs;
        eprintln!();
        eprintln!("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
        eprintln!(
            "### Processing {} samples with {} threads",
            bam_files.len(),
            config.threads
        );
        eprintln!();
        eprintln!("Modules: {}", modules.join(", "));
        let flags = ModuleFlags::from_modules(modules);
        let runtime_config = runtime::prepare_runtime(
            config,
            flags,
            &prepared.contigs,
            &prepared.db_writer,
            &mut prepared.sequence_store,
            inputs.output_db,
            &evidence.general_assessed_ids,
        )?;
        self.record_reference_timings(&evidence);
        self.execute_samples(prepared, flags, &runtime_config, circularity_map, evidence)
    }

    fn record_reference_timings(&mut self, evidence: &ReferenceProcessing) {
        self.pre_timings.autoblast_secs = evidence.autoblast_secs;
        self.pre_timings.autoblast_rss_mb = evidence.autoblast_rss_mb;
        self.pre_timings.gc_secs = evidence.gc_secs;
        self.pre_timings.gc_rss_mb = evidence.gc_rss_mb;
        self.pre_timings.repeat_blob_secs = evidence.repeat_blob_secs;
        self.pre_timings.repeat_rss_mb = evidence.repeat_rss_mb;
        self.pre_timings.write_mags_secs = evidence.write_mags_secs;
        self.pre_timings.write_mags_rss_mb = evidence.write_mags_rss_mb;
    }

    fn execute_samples(
        self,
        mut prepared: PreparedRun,
        flags: ModuleFlags,
        runtime_config: &ProcessConfig,
        circularity_map: HashMap<PathBuf, bool>,
        evidence: ReferenceProcessing,
    ) -> Result<ProcessResult> {
        let inputs = self.inputs;
        let processing_database = if !inputs.extend_db.as_os_str().is_empty() {
            inputs.extend_db
        } else {
            inputs.output_db
        };
        drop(prepared.new_contigs_for_blast);
        for c in &mut prepared.contigs {
            c.sequence = None;
        }
        let result = process_samples_parallel(
            inputs.bam_files,
            &prepared.contigs,
            flags,
            runtime_config,
            &circularity_map,
            prepared.db_writer,
            &evidence.repeats,
            prepared.annotations,
            processing_database,
            self.timing_file,
            self.pre_timings,
            &prepared.mag_contig_map,
            self.run_start,
            inputs.create_indexes,
        )?;
        if let Some(search) = &runtime_config.terminal_repeats {
            search.check_error()?;
        }
        print_summary(&result, inputs.output_db);
        Ok(result)
    }
}

fn release_import_data(
    references: PreparedReferences,
    db_writer: DbWriter,
    new_contigs_for_blast: Option<Vec<ContigInfo>>,
    repeats_from_db: Vec<RepeatsData>,
) -> PreparedRun {
    let PreparedReferences {
        contigs,
        mut annotations,
        contig_qualifiers,
        mag_contig_map,
        sequence_store,
        streamed_annotation_count,
        ..
    } = references;
    let persisted_annotation_count = streamed_annotation_count.unwrap_or(annotations.len());
    annotations = Vec::new();
    drop(contig_qualifiers);
    PreparedRun {
        contigs,
        annotations,
        mag_contig_map,
        sequence_store,
        db_writer,
        new_contigs_for_blast,
        repeats_from_db,
        persisted_annotation_count,
    }
}

#[cfg(test)]
mod tests;
