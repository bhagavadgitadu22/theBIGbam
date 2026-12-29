//! Parallel BAM file processing and feature calculation.
//!
//! Orchestrates parallel processing of BAM files:
//! 1. Each BAM file processed by separate thread (rayon)
//! 2. Results collected in memory
//! 3. Written to DuckDB sequentially (DuckDB is single-writer)
//!
//! `pipeline` owns run preparation/finalization. `sample_scheduling` dispatches
//! samples; `sample_workers` and `sample_writer` own the producer/consumer pair.
//! `sample_execution` owns work within one BAM. `mag_computation` accumulates
//! MAG coordinates; `mag_stream` transfers payloads through the bounded writer.
//! `feature_processing` encodes derived features; `sample_results` merges payloads.
//! Whole-sample primary counts include filtered contigs and remain separate from
//! counts retained in collected payloads.

use anyhow::Result;
#[cfg(test)]
use rust_htslib::bam::IndexedReader;
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
#[cfg(test)]
use std::sync::atomic::{AtomicU64, AtomicUsize};
#[cfg(test)]
use std::sync::Arc;

#[cfg(test)]
use crate::bam_reader::process_contig_streaming;
use crate::db::DbWriter;
use crate::features::ModuleFlags;
#[cfg(test)]
use crate::features::FeatureArrays;
use crate::types::{
    ContigInfo, FeatureAnnotation, MicrodiversityData, MisassemblyData, PackagingData,
    PresenceData, RepeatsData, SequencingType, SideMisassemblyData, TopologyData,
};

mod config;
mod diagnostics;
mod database_memory;
mod inputs;
mod references;
mod database_setup;
mod reference_processing;
mod reference_gc;
mod finalization;
mod runtime;
mod pipeline;
mod mag_stream;
mod sample_preparation;
mod sample_writer;
mod sample_workers;
mod sample_scheduling;
mod sample_sequential;
mod sample_setup;
mod sample_execution;
use sample_execution::run as process_sample_with_mag_sink;
mod mag_computation;
#[cfg(test)]
use mag_computation::process_mag_group;
#[cfg(test)]
use mag_computation::mag_members_in_bam_order;
mod feature_processing;
#[cfg(test)]
use feature_processing::add_features_from_arrays;
mod worker_runtime;
mod sample_results;
#[cfg(test)]
use sample_setup::bam_reader_worker_limit;
#[cfg(test)]
use mag_stream::process_mag_sample_streamed;

pub use config::{BlastMode, MagInput, MagMemberLookup, ProcessConfig, ViewMode};
pub(crate) use config::{BLAST_ARGS, BLAST_PARAMETERS};
pub use diagnostics::{ProcessResult, SampleTimings};
pub use inputs::ContigLookup;
use diagnostics::PreSampleTimings;
#[cfg(test)]
use inputs::database_contig_lookup;

pub mod annotation_data;
use annotation_data::CdsSource;
mod reference_blast;
mod contig;
mod writing;
use writing::MagResultVec;
#[cfg(test)]
use writing::{filter_failing_mags, apply_mag_filter};

/// A group of contigs belonging to one MAG, ready for batch processing.
struct MagJobGroup {
    mag_name: String,
    mag_id: i64,
    mag_length: u32,
    members: Vec<MagContigJob>,
}

/// One contig within a MAG job group.
struct MagContigJob {
    tid: u32,
    contig_id: i64,
    ref_name: String,
    ref_length: usize,
    offset_in_mag: u32,
}

/// Result of processing one MAG group (all member contigs + MAG-level stats).
struct MagGroupResult {
    mag_name: String,
    mag_id: i64,
    contig_blobs: Vec<(String, i64, crate::blob::EncodedBlob)>,
    mag_cov_stats: crate::types::MagCoverageStats,
    presences: Vec<PresenceData>,
    packaging: Vec<PackagingData>,
    misassembly: Vec<MisassemblyData>,
    microdiversity: Vec<MicrodiversityData>,
    side_misassembly: Vec<SideMisassemblyData>,
    topology: Vec<TopologyData>,
    mapped_reads: u64,
}

/// Process one BAM file using streaming (single-pass, optimized).
/// Parallelizes at the contig level for samples with many contigs.
/// Returns (feature_blobs, presences, packaging, misassembly, microdiversity, side_misassembly, topology, sample_name, seq_type, total_reads, mapped_reads)
/// Per-sample result including optional MAG-level blobs.
pub struct SampleProcessResult {
    pub feature_blobs: Vec<(String, i64, crate::blob::EncodedBlob)>,
    pub presences: Vec<PresenceData>,
    pub packaging: Vec<PackagingData>,
    pub misassembly: Vec<MisassemblyData>,
    pub microdiversity: Vec<MicrodiversityData>,
    pub side_misassembly: Vec<SideMisassemblyData>,
    pub topology: Vec<TopologyData>,
    pub sample_name: String,
    pub seq_type: SequencingType,
    pub total_reads: u64,
    /// Primary reads from processed contigs (MAG filtering occurs separately).
    pub mapped_reads: u64,
    /// Total mapped reads from BAI index — non-zero even when all contigs are filtered out.
    pub bai_mapped_reads: u64,
    pub is_circular: bool,
    pub timings: Option<SampleTimings>,
    /// MAG-level coverage stats, ready to write. Empty in contig mode.
    pub mag_results: Vec<(String, i64, crate::types::MagCoverageStats)>,
}

pub fn process_sample(
    bam_path: &Path,
    flags: ModuleFlags,
    config: &ProcessConfig,
    is_circular: bool,
    repeats: &[RepeatsData],
    contig_by_name: &dyn ContigLookup,
    cds_indexes: &dyn CdsSource,
    mag_member_lookup: Option<&MagMemberLookup>,
) -> Result<SampleProcessResult> {
    process_sample_with_mag_sink(bam_path, flags, config, is_circular, repeats,
        contig_by_name, cds_indexes, mag_member_lookup, None)
}



/// Run processing on all BAM files.
pub fn run_all_samples(
    genbank_path: &Path,
    assembly_path: &Path,
    bam_files: &[PathBuf],
    output_db: &Path,
    modules: &[String],
    config: &ProcessConfig,
    create_indexes: bool,
    extend_db: &Path,
    command_line: &str,
) -> Result<ProcessResult> {
    pipeline::run(pipeline::RunInputs {
        genbank_path, assembly_path, bam_files, output_db, modules, config,
        create_indexes, extend_db, command_line,
    })
}


fn mag_coverage_fails(af: f64, mean: f64, min_af: f64, min_mean: f64) -> bool {
    (min_af > 0.0 && af < min_af) || (min_mean > 0.0 && mean < min_mean)
}

/// Holds processed sample data ready for database writing.
struct SampleResult {
    sample_name: String,
    sequencing_type: SequencingType,
    total_reads: u64,
    mapped_reads: u64,
    bai_mapped_reads: u64,
    is_circular: bool,
    /// Compressed BLOB data: Vec<(feature_name, contig_name, encoded_blob)>
    feature_blobs: Vec<(String, i64, crate::blob::EncodedBlob)>,
    presences: Vec<PresenceData>,
    packaging: Vec<PackagingData>,
    misassembly: Vec<MisassemblyData>,
    microdiversity: Vec<MicrodiversityData>,
    side_misassembly: Vec<SideMisassemblyData>,
    topology: Vec<TopologyData>,
    timings: Option<SampleTimings>,
    /// MAG-level coverage stats ready to write. Empty in contig mode.
    mag_results: MagResultVec,
}

fn process_samples_parallel(
    bam_files: &[PathBuf],
    contigs: &[ContigInfo],
    flags: ModuleFlags,
    config: &ProcessConfig,
    circularity_map: &HashMap<PathBuf, bool>,
    db_writer: DbWriter,
    repeats: &[RepeatsData],
    annotations: Vec<FeatureAnnotation>,
    output_db: &Path,
    timing_file: Option<fs::File>,
    pre_timings: PreSampleTimings,
    mag_contig_map: &[(String, Vec<String>)],
    run_start: std::time::Instant,
    create_indexes: bool,
) -> Result<ProcessResult> {
    sample_scheduling::process(
        sample_scheduling::RunInputs { bam_files, contigs, flags, config, circularity_map,
            repeats, output_db, mag_contig_map, run_start, create_indexes },
        sample_scheduling::RunData { db_writer, annotations, timing_file, pre_timings },
    )
}

enum MagStreamMessage {
    Start { sample_name: String, seq_type: SequencingType, is_circular: bool },
    Group(MagGroupResult),
}

/// Process samples one at a time. Contig view writes after processing; MAG
/// view overlaps per-MAG work with a bounded database-writing queue.
fn process_samples_sequential(
    bam_files: &[PathBuf],
    contigs: &[ContigInfo],
    flags: ModuleFlags,
    config: &ProcessConfig,
    circularity_map: &HashMap<PathBuf, bool>,
    db_writer: DbWriter,
    is_tty: bool,
    repeats: &[RepeatsData],
    annotations: Vec<FeatureAnnotation>,
    _output_db: &Path,
    timing_file: Option<fs::File>,
    pre_timings: PreSampleTimings,
    mag_contig_map: &[(String, Vec<String>)],
    run_start: std::time::Instant,
    create_indexes: bool,
) -> Result<ProcessResult> {
    sample_sequential::process(
        sample_scheduling::RunInputs { bam_files, contigs, flags, config, circularity_map,
            repeats, output_db: _output_db, mag_contig_map, run_start, create_indexes },
        sample_scheduling::RunData { db_writer, annotations, timing_file, pre_timings },
        is_tty,
    )
}

/// Snapshot after sample-local payloads are released. RSS includes reusable
/// buffers, bounded caches, DuckDB residency, and concurrent work in parallel mode.
#[cfg(test)]
mod mag_processing_tests {
    use crate::gc_content::GCParams;
    use crate::processing_phage_packaging::PhageTerminiConfig;
    use super::*;
    use rust_htslib::bam::{self, header::HeaderRecord};

    #[test]
    fn blast_scopes_parse_and_classify_reference_searches() {
        for (name, mode, general) in [
            ("none", BlastMode::None, false),
            ("termini", BlastMode::Termini, false),
            ("contig", BlastMode::Contig, true),
            ("mag", BlastMode::Mag, true),
            ("all", BlastMode::All, true),
        ] {
            assert_eq!(BlastMode::parse(name).unwrap(), mode);
            assert_eq!(mode.as_str(), name);
            assert_eq!(mode.reference_search(), general);
        }
        assert!(BlastMode::parse("mags").is_err());
    }

    fn config(min_af: f64, min_cov: f64) -> ProcessConfig {
        ProcessConfig {
            threads: 1, min_aligned_fraction: min_af, min_coverage_depth: min_cov,
            bar_ratio: 10.0, sequencing_type: Some(SequencingType::ShortSingle),
            phagetermini_config: PhageTerminiConfig::default(), gc_params: GCParams::default(),
            variation_percentage: 0.0, min_occurrences: 2, enable_timing: true,
            blast: BlastMode::None, sample_name: String::new(), primary_reads_seen: Arc::new(AtomicU64::new(0)), terminal_repeats: None, view_mode: ViewMode::Mag,
            drop_empty: Default::default(),
            mag_manifest: vec![], contig_drops_counter: Arc::new(AtomicUsize::new(0)),
        }
    }

    fn fixture() -> (tempfile::TempDir, PathBuf, MagJobGroup) {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("reads.bam");
        let mut header = bam::Header::new();
        header.push_record(HeaderRecord::new(b"HD").push_tag(b"SO", "coordinate"));
        for name in ["a", "b", "absent"] {
            header.push_record(HeaderRecord::new(b"SQ").push_tag(b"SN", name).push_tag(b"LN", 100));
        }
        let view = bam::HeaderView::from_header(&header);
        let mut writer = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
        for line in [
            "r1\t0\ta\t1\t60\t10M5N5M\t*\t0\t0\tAAAAAAAAAAAAAAA\t*\tMD:Z:15",
            "sec\t256\ta\t1\t60\t50M\t*\t0\t0\t*\t*\tMD:Z:50",
            "supp\t2048\ta\t1\t60\t50M\t*\t0\t0\t*\t*\tMD:Z:50",
            "r2\t0\tb\t1\t60\t10M2D8M\t*\t0\t0\tAAAAAAAAAAAAAAAAAA\t*\tMD:Z:10^AA8",
        ] {
            writer.write(&bam::Record::from_sam(&view, line.as_bytes()).unwrap()).unwrap();
        }
        drop(writer);
        bam::index::build(&path, None, bam::index::Type::Bai, 1).unwrap();
        let group = MagJobGroup {
            mag_name: "mag".into(), mag_id: 1, mag_length: 300,
            // Absent member has no job, but contributes to the full MAG denominator.
            members: ["a", "b"].iter().enumerate().map(|(tid, name)| MagContigJob {
                tid: tid as u32, contig_id: tid as i64 + 1, ref_name: name.to_string(),
                ref_length: 100, offset_in_mag: tid as u32 * 100,
            }).collect(),
        };
        (directory, path, group)
    }

    #[test]
    fn whole_sample_primary_counts_survive_coverage_filtering() {
        let (_directory,path,_group)=fixture();
        let mut configuration=config(99.0,0.0);configuration.view_mode=ViewMode::Contig;
        let names=HashMap::from([("a",0usize),("b",1usize),("absent",2usize)]);
        let result=process_sample(&path,ModuleFlags::from_modules(&["Coverage".into()]),&configuration,false,&[],&names,&HashMap::new(),None).unwrap();
        assert!(result.presences.is_empty());
        assert_eq!((result.total_reads,result.mapped_reads),(2,2));
        assert_eq!(result.bai_mapped_reads,4);
    }

    #[test]
    fn database_lookup_resolves_actual_ids_independent_of_vector_order() {
        let directory=tempfile::tempdir().unwrap();let path=directory.path().join("ids.db");
        let contigs=vec![ContigInfo{name:"a".into(),aliases:vec![],length:100,sequence:None},ContigInfo{name:"b".into(),aliases:vec![],length:100,sequence:None}];
        let writer=DbWriter::create(&path,&contigs,&[],&[],true,false).unwrap();
        writer.lock_conn().unwrap().execute("UPDATE Contig SET Contig_id=7 WHERE Contig_name='b'",[]).unwrap();drop(writer);
        let writer=DbWriter::open(&path,&[],&[],&[],true).unwrap();
        let reordered=vec![contigs[1].clone(),contigs[0].clone()];
        let lookup=database_contig_lookup(&reordered,&writer).unwrap();
        assert_eq!(lookup.find("a"),Some((1,1)));assert_eq!(lookup.find("b"),Some((0,7)));
    }

    #[test]
    fn accumulator_matches_indexed_reader_when_records_cross_contig_boundaries() {
        use rust_htslib::bam::Read;
        let (_directory, path, group) = fixture();
        let flags = ModuleFlags::from_modules(&["Coverage".into(), "Misalignment".into(), "RNA".into()]);
        let mut sequential = bam::Reader::from_path(&path).unwrap();
        let records = sequential.records().collect::<std::result::Result<Vec<_>, _>>().unwrap();
        let mut indexed = IndexedReader::from_path(&path).unwrap();
        let (mut cigar, mut sequence) = (Vec::new(), Vec::new());
        for tid in 0..3 {
            let mut accumulator = crate::bam_reader::ContigAccumulator::new(100,
                SequencingType::ShortSingle, flags, false, 5, false);
            for record in records.iter().filter(|r| r.tid() == tid) {
                accumulator.consume_record(record, &mut cigar, &mut sequence);
            }
            let actual = accumulator.finish(0.0, &mut None);
            let expected = process_contig_streaming(&mut indexed, tid as u32, "fixture", 100,
                SequencingType::ShortSingle, flags, false, 0.0, 5, &mut None).unwrap();
            match (actual, expected) {
                (Some((mut actual, actual_af, actual_reads)), Some((mut expected, expected_af, expected_reads))) => {
                    assert_eq!((actual_af, actual_reads), (expected_af, expected_reads));
                    let (mut actual_blobs, mut expected_blobs) = (Vec::new(), Vec::new());
                    for (arrays, output) in [(&mut actual, &mut actual_blobs), (&mut expected, &mut expected_blobs)] {
                        add_features_from_arrays(arrays, &group.members[tid as usize].ref_name,
                            tid as i64 + 1, &config(0.0, 0.0), false, SequencingType::ShortSingle,
                            flags, actual_reads, &[], None, output, None);
                    }
                    assert_eq!(actual_blobs.len(), expected_blobs.len());
                    for (a, e) in actual_blobs.iter().zip(&expected_blobs) {
                        assert_eq!((&a.0, a.1, &a.2.zoom, &a.2.chunks), (&e.0, e.1, &e.2.zoom, &e.2.chunks));
                    }
                    crate::features::recycle_feature_arrays(actual);
                    crate::features::recycle_feature_arrays(expected);
                }
                (None, None) => {}
                _ => panic!("Accumulator and indexed reader disagree for reference {tid}"),
            }
        }
    }

    #[test]
    fn selective_recycled_arrays_preserve_encoded_features() {
        for modules in [
            vec!["Coverage"], vec!["Coverage", "Misalignment"], vec!["Coverage", "RNA"],
            vec!["Coverage", "Phage termini"], vec!["Coverage", "Paired-reads"], vec!["Coverage", "Long-reads"],
        ] {
            let flags = ModuleFlags::from_modules(&modules.iter().map(|s| s.to_string()).collect::<Vec<_>>());
            let seq_type = if flags.long_read_metrics { SequencingType::Long }
                else if flags.paired_read_metrics { SequencingType::ShortPaired }
                else { SequencingType::ShortSingle };
            let mut selected = FeatureArrays::for_modules(100, flags);
            for len in [100, 120, 80] {
                selected.reset(len, flags);
                let mut full = FeatureArrays::new(len);
                let cigar = vec![(b'S' as u32, 5), (b'M' as u32, 10), (b'I' as u32, 2),
                    (b'M' as u32, 3), (b'D' as u32, 2), (b'M' as u32, 5), (b'S' as u32, 4)];
                for arrays in [&mut full, &mut selected] {
                    for _ in 0..2 {
                        crate::features::process_read(arrays, 3, 23, 29, 20, true, true, false,
                            false, false, false, false, &cigar, Some(b"13^AA5"), &vec![b'A'; 29],
                            60, seq_type, flags, false, 5);
                    }
                    if flags.phagetermini { arrays.finalize_strands(seq_type); }
                }
                assert_eq!(full.primary_reads, selected.primary_reads);
                assert_eq!(selected.coverage_median_and_trimmed_mean(0.05),
                    (full.coverage_median(), full.coverage_trimmed_mean(0.05)));
                let mut expected = Vec::new();
                let mut actual = Vec::new();
                add_features_from_arrays(&mut full, "a", 1, &config(0.0, 0.0), false,
                    seq_type, flags, 2, &[], None, &mut expected, None);
                add_features_from_arrays(&mut selected, "a", 1, &config(0.0, 0.0), false,
                    seq_type, flags, 2, &[], None, &mut actual, None);
                assert_eq!(actual.len(), expected.len());
                for (actual, expected) in actual.iter().zip(&expected) {
                    assert_eq!((&actual.0, actual.1, &actual.2.zoom, &actual.2.chunks),
                        (&expected.0, expected.1, &expected.2.zoom, &expected.2.chunks));
                }
                if !flags.phagetermini { assert!(selected.reads_starts.is_empty()); }
                if !flags.paired_read_metrics { assert!(selected.sum_insert_sizes.is_empty()); }
            }
        }
    }

    #[test]
    fn failed_mag_sink_is_reported_to_the_sample_caller() {
        let (_directory, path, _group) = fixture();
        let flags = ModuleFlags::from_modules(&["Coverage".into()]);
        let names = HashMap::from([("a", 0), ("b", 1), ("absent", 2)]);
        let lookup = HashMap::from([
            ("a".into(), ("mag".into(), 1, 0, 300)),
            ("b".into(), ("mag".into(), 1, 100, 300)),
        ]);
        let sink = |message| match message {
            MagStreamMessage::Start { .. } => Ok(()),
            MagStreamMessage::Group(_) => anyhow::bail!("injected writer failure"),
        };
        let result = process_sample_with_mag_sink(&path, flags, &config(0.0, 0.0), false,
            &[], &names, &HashMap::new(), Some(&lookup), Some(&sink));
        assert!(result.err().unwrap().to_string().contains("injected writer failure"));
    }

    // The fixture covers 35 of 300 bases at depth one, including the absent
    // member in the denominator. Filtering uses the stored, rounded values.
    fn fixture_coverage() -> (i32, i32) {
        let fraction = 35.0 / 300.0;
        let af = crate::types::get_column_scale("Coverage", "Aligned_fraction_percentage");
        let mean = crate::types::get_column_scale("Coverage", "Coverage_mean");
        ((100.0 * fraction * af).round() as i32, (fraction * mean).round() as i32)
    }

    #[test]
    fn streamed_mag_oom_aborts_before_the_next_bam() {
        use super::sample_scheduling::{process, RunData, RunInputs};
        let (directory, path, _) = fixture();
        let output = directory.path().join("streamed.db");
        let contigs: Vec<_> = ["a", "b", "absent"].iter().map(|name| ContigInfo {
            name: name.to_string(), aliases: vec![], length: 100, sequence: None,
        }).collect();
        let writer = DbWriter::create(&output, &contigs, &[], &[], true, true).unwrap();
        let mags = vec![("mag".into(), vec!["a".into(), "b".into(), "absent".into()])];
        writer.write_mags(&mags).unwrap();
        // Fail the streamed writer at sample start. Its original error must
        // survive the disconnection of the producer's bounded channel.
        writer.lock_conn().unwrap().execute_batch(
            "DROP TABLE Sample_processing;
             CREATE TABLE Sample_processing (
                Sample_id INTEGER PRIMARY KEY, State VARCHAR NOT NULL, Error VARCHAR,
                CHECK (CASE WHEN State='processing'
                    THEN error('Out of Memory Error: simulated MAG failure') ELSE true END)
             )"
        ).unwrap();
        let log = directory.path().join("streamed.log");
        let inputs = RunInputs {
            bam_files: &[path, directory.path().join("next_mag_fixture.bam")],
            contigs: &contigs,
            flags: ModuleFlags::from_modules(&["Coverage".into()]),
            config: &config(0.0, 0.0),
            circularity_map: &HashMap::new(),
            repeats: &[],
            output_db: &output,
            mag_contig_map: &mags,
            run_start: std::time::Instant::now(),
            create_indexes: true,
        };
        let data = RunData {
            db_writer: writer,
            annotations: vec![],
            timing_file: Some(fs::File::create(&log).unwrap()),
            pre_timings: Default::default(),
        };
        let error = process(inputs, data).err().unwrap().to_string();
        for expected in ["sample 'reads'", "Starting MAG sample", "simulated MAG failure", "--extend"] {
            assert!(error.contains(expected), "{error}");
        }
        let timing = fs::read_to_string(log).unwrap();
        assert!(timing.contains("DuckDB memory [before samples]"));
        assert!(timing.contains("simulated MAG failure"));
        assert!(!timing.contains("next_mag_fixture"), "{timing}");
    }

    #[test]
    fn streamed_mag_database_matches_collected_database() {
        for threshold in [0.0, 11.6667, 11.6668, 20.0] {
            let (directory, path, _group) = fixture();
            let contigs: Vec<_> = ["a", "b", "absent"].iter().map(|name| ContigInfo {
                name: name.to_string(), aliases: vec![], length: 100, sequence: None,
            }).collect();
            let baseline = DbWriter::create(&directory.path().join("baseline.db"), &contigs, &[], &[], true, true).unwrap();
            let streamed = DbWriter::create(&directory.path().join("streamed.db"), &contigs, &[], &[], true, true).unwrap();
            let mags = vec![("mag".into(), vec!["a".into(), "b".into(), "absent".into()])];
            baseline.write_mags(&mags).unwrap();
            streamed.write_mags(&mags).unwrap();
            let lookup = crate::mag_blob::build_mag_member_lookup(&baseline).unwrap();
            let names = HashMap::from([("a", 0), ("b", 1), ("absent", 2)]);
            let flags = ModuleFlags::from_modules(&["Coverage".into(), "Misalignment".into()]);
            let cfg = config(threshold, 0.0);
            let expected = process_sample(&path, flags, &cfg, false, &[], &names, &HashMap::new(), Some(&lookup)).unwrap();
            let (drop, _) = filter_failing_mags(&expected.presences, &mags, &expected.mag_results, threshold, 0.0);
            let data = apply_mag_filter(&drop, &mags, expected.presences, expected.packaging,
                expected.misassembly, expected.microdiversity, expected.side_misassembly, expected.topology,
                expected.feature_blobs, expected.mag_results);
            let (total,mapped)=(expected.total_reads,expected.mapped_reads);
            let id = baseline.insert_sample(&expected.sample_name, expected.seq_type.as_str(), total, mapped, false).unwrap();
            if !data.0.is_empty() {
                baseline.write_sample_data(&expected.sample_name, &data.0, &data.1, &data.2, &data.3,
                    &data.4, &data.5, &data.6, false).unwrap();
                let conn = baseline.lock_conn().unwrap();
                baseline.write_mag_coverages(&conn, id, &data.7).unwrap();
            }
            let (actual, writes) = process_mag_sample_streamed(&path, flags, &cfg, false, &[],
                &names, &HashMap::new(), &lookup, &streamed).unwrap();
            assert!(actual.presences.is_empty() && actual.feature_blobs.is_empty());
            assert_eq!(writes.coverage_rows, data.0.len());
            for table in ["Sample", "Coverage", "Misassembly", "Microdiversity", "Side_misassembly",
                "Topology", "Feature_blob", "Feature_blob_chunk", "MAG_coverage"] {
                assert_eq!(crate::db::table_rows(&baseline, table), crate::db::table_rows(&streamed, table),
                    "table {table}, threshold {threshold}");
            }
        }
    }

    #[test]
    fn bam_order_does_not_change_mag_coordinate_offsets() {
        let (_directory, path, mut group) = fixture();
        group.members[0].offset_in_mag = 100;
        group.members[1].offset_in_mag = 0;
        group.members.sort_by_key(|m| m.offset_in_mag);
        assert_eq!(group.members[0].tid, 1);
        let order = mag_members_in_bam_order(&group);
        assert_eq!((order[0].tid, order[0].offset_in_mag), (0, 100));
        let mut bam = IndexedReader::from_path(&path).unwrap();
        let flags = ModuleFlags::from_modules(&["Coverage".into()]);
        let result = process_mag_group(&mut bam, &group, SequencingType::ShortSingle, flags,
            &config(0.0, 0.0), false, &[], &HashMap::new(), None).unwrap().unwrap();
        assert_eq!((result.mag_cov_stats.aligned_fraction_pct_x10, result.mag_cov_stats.coverage_mean_x10),
            fixture_coverage());
    }

    #[test]
    fn mag_thresholds_filter_completed_results_at_scaled_boundary() {
        let (_directory, path, group) = fixture();
        let flags = ModuleFlags::from_modules(&["Coverage".into(), "Misalignment".into()]);
        let mut bam = IndexedReader::from_path(&path).unwrap();
        let baseline = process_mag_group(&mut bam, &group, SequencingType::ShortSingle, flags,
            &config(0.0, 0.0), false, &[], &HashMap::new(), None).unwrap().unwrap();
        assert_eq!(baseline.mag_cov_stats.read_count, 2);
        assert_eq!((baseline.mag_cov_stats.aligned_fraction_pct_x10, baseline.mag_cov_stats.coverage_mean_x10),
            fixture_coverage());
        assert!(!baseline.contig_blobs.is_empty());
        for (af, cov, rejected) in [
            (11.6667, 0.1167, false),
            (11.6668, 0.0, true),
            (0.0, 0.1168, true),
        ] {
            let result = process_mag_group(&mut bam, &group, SequencingType::ShortSingle, flags,
                &config(af, cov), false, &[], &HashMap::new(), None).unwrap().unwrap();
            // Thresholds no longer bypass full processing or encoding.
            assert_eq!(result.mapped_reads, baseline.mapped_reads);
            assert_eq!(result.misassembly.len(), baseline.misassembly.len());
            assert_eq!(result.microdiversity.len(), baseline.microdiversity.len());
            assert_eq!(result.presences.len(), baseline.presences.len());
            assert_eq!(result.contig_blobs.len(), baseline.contig_blobs.len());
            for (actual, expected) in result.contig_blobs.iter().zip(&baseline.contig_blobs) {
                assert_eq!((&actual.0, actual.1, &actual.2.zoom, &actual.2.chunks),
                    (&expected.0, expected.1, &expected.2.zoom, &expected.2.chunks));
            }
            let (drop, count) = filter_failing_mags(&result.presences,
                &[("mag".into(), vec!["a".into(), "b".into(), "absent".into()])],
                &vec![(result.mag_name, result.mag_id, result.mag_cov_stats)], af, cov);
            assert_eq!(count, usize::from(rejected));
            assert_eq!(drop.len(), if rejected { 3 } else { 0 });
        }
    }


}

#[cfg(test)]
mod reader_budget_tests {
    use super::bam_reader_worker_limit;
    #[test]
    fn large_headers_and_low_headroom_bound_reader_count() {
        assert_eq!(bam_reader_worker_limit(20, 7_228_544, 3530, 273 * 1024, 62_589), 20);
        assert_eq!(bam_reader_worker_limit(20, 10_631_709, 4000, 273 * 1024, 72 * 1024), 13);
        assert_eq!(bam_reader_worker_limit(20, 10_631_709, 4000, 136 * 1024, 72 * 1024), 3);
        assert_eq!(bam_reader_worker_limit(20, 10_631_709, 4000, 136 * 1024, 100 * 1024), 1);
        assert_eq!(bam_reader_worker_limit(20, 100, 64, 136 * 1024, 1024), 20);
        assert_eq!(bam_reader_worker_limit(1, 10_631_709, 4000, 136 * 1024, 72 * 1024), 1);
        assert_eq!(bam_reader_worker_limit(20, 100, 64, 1024, 2048), 1);
        assert_eq!(bam_reader_worker_limit(0, 100, 64, 136 * 1024, 1024), 1);
    }
}
