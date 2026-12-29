use super::super::config::test_config;
use super::*;
use crate::features::ModuleFlags;
use crate::types::{ContigInfo, PresenceData, SequencingType};
use std::collections::HashMap;

fn context(name: &str) -> SampleContext<'static> {
    SampleContext {
        bam_path: Path::new("fixture.bam"),
        sample_start: Instant::now(),
        sample_memory_name: name.into(),
        sample_circular: false,
    }
}

fn result(name: &str, coverage: bool) -> SampleProcessResult {
    SampleProcessResult {
        sample_name: name.into(),
        seq_type: SequencingType::ShortSingle,
        total_reads: 10,
        mapped_reads: 6,
        bai_mapped_reads: 7,
        is_circular: false,
        feature_blobs: vec![],
        packaging: vec![],
        misassembly: vec![],
        microdiversity: vec![],
        side_misassembly: vec![],
        topology: vec![],
        mag_results: vec![],
        timings: Some(SampleTimings {
            sample_name: name.into(),
            ..Default::default()
        }),
        presences: if coverage {
            vec![PresenceData {
                contig_id: 1,
                contig_name: "one".into(),
                coverage_pct: 50.0,
                expected_aligned_fraction: 50.0,
                read_count: 6,
                coverage_relative_coverage_roughness: 0.0,
                coverage_coefficient_of_variation: 0.0,
                coverage_mean: 1.0,
                coverage_median: 1.0,
                coverage_trimmed_mean: 1.0,
            }]
        } else {
            vec![]
        },
    }
}

fn with_run(timing_file: Option<fs::File>, action: impl FnOnce(SequentialRun<'_>)) {
    let directory = tempfile::tempdir().unwrap();
    let output = directory.path().join("sequential.db");
    let config = test_config();
    let contigs = [ContigInfo {
        name: "one".into(),
        aliases: vec![],
        length: 100,
        sequence: None,
    }];
    let writer = DbWriter::create(&output, &contigs, &[], &[], true, false).unwrap();
    let circularity = HashMap::new();
    let inputs = RunInputs {
        bam_files: &[],
        contigs: &contigs,
        flags: ModuleFlags::from_modules(&["Coverage".into()]),
        config: &config,
        circularity_map: &circularity,
        repeats: &[],
        output_db: &output,
        mag_contig_map: &[],
        run_start: Instant::now(),
        create_indexes: false,
    };
    let data = RunData {
        db_writer: writer,
        annotations: vec![],
        timing_file,
        pre_timings: PreSampleTimings::default(),
    };
    action(SequentialRun::new(inputs, data, false, Instant::now()).unwrap());
}

#[test]
fn empty_and_retained_results_preserve_counts_and_diagnostic_routing() {
    with_run(None, |mut run| {
        assert_eq!(
            run.handle_contig_success(result("empty", false), &context("empty"))
                .unwrap(),
            SampleCompletion::Advance
        );
        assert_eq!(
            run.handle_contig_success(result("covered", true), &context("covered"))
                .unwrap(),
            SampleCompletion::ReportDiagnostics
        );
        assert_eq!(run.counts.processed, 1);
        assert_eq!(run.counts.samples_no_coverage, 1);
        assert_eq!(run.counts.failed, 0);
        assert_eq!(run.counts.all_timings.len(), 2);
        let count: i64 = run
            .db_writer
            .lock_conn()
            .unwrap()
            .query_row(
                "SELECT COUNT(*) FROM Sample_processing WHERE State='complete'",
                [],
                |r| r.get(0),
            )
            .unwrap();
        assert_eq!(count, 2);
    });
}

#[test]
fn payload_failure_is_recorded_and_does_not_prevent_processing_the_next_sample() {
    with_run(None, |mut run| {
        run.db_writer
            .lock_conn()
            .unwrap()
            .execute_batch("DROP TABLE Coverage")
            .unwrap();
        assert_eq!(
            run.handle_contig_success(result("broken", true), &context("broken"))
                .unwrap(),
            SampleCompletion::ReportDiagnostics
        );
        assert_eq!(run.counts.failed, 1);
        assert_eq!(run.counts.processed, 0);
        let state: String = run.db_writer.lock_conn().unwrap().query_row("SELECT State FROM Sample_processing p JOIN Sample s USING(Sample_id) WHERE s.Sample_name='broken'", [], |r| r.get(0)).unwrap();
        assert_eq!(state, "failed");
        assert_eq!(
            run.handle_contig_success(result("next", false), &context("next"))
                .unwrap(),
            SampleCompletion::Advance
        );
        assert_eq!(run.counts.samples_no_coverage, 1);
    });
}

#[test]
fn timing_log_failure_remains_fatal_only_for_the_empty_result_timing_path() {
    let directory = tempfile::tempdir().unwrap();
    let log = directory.path().join("readonly.log");
    fs::write(&log, "").unwrap();
    with_run(Some(fs::File::open(&log).unwrap()), |mut run| {
        assert!(run
            .handle_contig_success(result("empty", false), &context("empty"))
            .is_err());
        assert_eq!(run.counts.samples_no_coverage, 1);
        assert!(run.counts.all_timings.is_empty());
    });
    with_run(Some(fs::File::open(&log).unwrap()), |mut run| {
        assert_eq!(
            run.handle_contig_success(result("covered", true), &context("covered"))
                .unwrap(),
            SampleCompletion::ReportDiagnostics
        );
        assert_eq!(run.counts.processed, 1);
        assert_eq!(run.counts.all_timings.len(), 1);
    });
}

#[test]
fn insertion_failure_skips_payload_writes_and_final_diagnostics() {
    with_run(None, |mut run| {
        run.db_writer
            .lock_conn()
            .unwrap()
            .execute_batch("DROP TABLE Sample_processing")
            .unwrap();
        assert_eq!(
            run.handle_contig_success(result("broken", true), &context("broken"))
                .unwrap(),
            SampleCompletion::Advance
        );
        assert_eq!(run.counts.failed, 1);
        assert_eq!(run.counts.processed, 0);
        assert!(run.counts.all_timings.is_empty());
        assert_eq!(run.counts.writing_time_total, Duration::ZERO);
    });
}

#[test]
fn mag_oom_propagates_without_counting_a_recoverable_bam_failure() {
    with_run(None, |mut run| {
        let db = duckdb::Connection::open_in_memory().unwrap();
        db.execute_batch("SET threads=1; SET memory_limit='1MiB'")
            .unwrap();
        let error = db
            .query_row(
                "SELECT count(DISTINCT i) FROM range(1000000) t(i)",
                [],
                |row| row.get::<_, i64>(0),
            )
            .unwrap_err();
        let error = anyhow::Error::from(error).context("Writing MAG results");
        assert!(database_memory::is_oom(&error), "{error:#}");
        let propagated = run.handle_mag(Err(error), &context("broken")).unwrap_err();
        assert!(database_memory::is_oom(&propagated));
        assert_eq!(run.counts.failed, 0);
        assert_eq!(run.pb.position(), 0);
    });
}
