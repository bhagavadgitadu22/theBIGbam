use super::*;
use crate::types::{ContigInfo, PresenceData, SequencingType};
use std::path::Path;
use std::sync::mpsc::sync_channel;

fn settings() -> Settings {
    Settings {
        fatal: FatalSample::default(),
        timing_threads: 2,
        drop_empty: Default::default(),
        expected_samples: 1,
        enable_timing_writer: false,
        terminal_repeats_writer: None,
        is_mag_mode: false,
        min_af: 0.0,
        min_cov: 0.0,
        mag_map_owned: vec![],
        create_indexes: false,
    }
}

fn writer(path: &Path) -> DbWriter {
    let contig = ContigInfo {
        name: "one".into(),
        aliases: vec![],
        length: 100,
        sequence: None,
    };
    DbWriter::create(path, &[contig], &[], &[], true, false).unwrap()
}

fn result(name: &str, coverage: bool) -> SampleResult {
    SampleResult {
        sample_name: name.into(),
        sequencing_type: SequencingType::ShortSingle,
        total_reads: 10,
        mapped_reads: 6,
        bai_mapped_reads: 7,
        is_circular: false,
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
        feature_blobs: vec![],
        packaging: vec![],
        misassembly: vec![],
        microdiversity: vec![],
        side_misassembly: vec![],
        topology: vec![],
        timings: None,
        mag_results: vec![],
    }
}

#[test]
fn consumer_records_empty_samples_and_completes_retained_samples_before_finalization() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("consumer.db");
    let writer = writer(&path);
    let (tx, rx) = sync_channel(2);
    assert!(tx.send(result("empty", false)).is_ok());
    assert!(tx.send(result("covered", true)).is_ok());
    drop(tx);
    let summary = write_samples(writer, rx, ProgressBar::hidden(), None, settings()).unwrap();
    assert_eq!(summary.written_count, 1);
    assert_eq!(summary.samples_no_coverage, 1);
    assert_eq!(summary.mag_drops, 0);
    let conn = duckdb::Connection::open(path).unwrap();
    let count: i64 = conn
        .query_row(
            "SELECT COUNT(*) FROM Sample_processing WHERE State='complete'",
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert_eq!(count, 2);
    let count: i64 = conn
        .query_row("SELECT COUNT(*) FROM Coverage", [], |r| r.get(0))
        .unwrap();
    assert_eq!(count, 1);
    let count: i64 = conn
        .query_row(
            "SELECT COUNT(*) FROM Sample WHERE Number_of_reads=10 AND Number_of_mapped_reads=6",
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert_eq!(count, 2);
}

#[test]
fn sample_timing_write_error_policies_remain_distinct() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("timing.log");
    fs::write(&path, "").unwrap();
    let mut consumer = SampleWriter {
        db_writer: writer(&directory.path().join("timing.db")),
        progress: ProgressBar::hidden(),
        settings: settings(),
        timing_file: Some(fs::File::open(&path).unwrap()),
        counts: Counts::default(),
    };
    let mut sample = result("empty", false);
    sample.timings = Some(SampleTimings {
        sample_name: "empty".into(),
        ..Default::default()
    });
    assert!(consumer.write_result(sample).is_err());
    assert_eq!(consumer.counts.samples_no_coverage, 1);
    assert!(consumer.counts.all_timings.is_empty());
    consumer.record_normal_timing(
        Some(SampleTimings::default()),
        SampleWriteDetails::default(),
        Instant::now(),
    );
    assert_eq!(consumer.counts.all_timings.len(), 1);
}

#[test]
fn payload_failure_marks_the_sample_failed_and_returns_the_write_error() {
    let directory = tempfile::tempdir().unwrap();
    let writer = writer(&directory.path().join("failure.db"));
    writer
        .lock_conn()
        .unwrap()
        .execute_batch("DROP TABLE Coverage")
        .unwrap();
    let mut consumer = SampleWriter {
        db_writer: writer,
        progress: ProgressBar::hidden(),
        settings: settings(),
        timing_file: None,
        counts: Counts::default(),
    };
    assert!(consumer.write_result(result("broken", true)).is_err());
    assert_eq!(consumer.counts.written_count, 0);
    let state: String = consumer.db_writer.lock_conn().unwrap().query_row("SELECT State FROM Sample_processing p JOIN Sample s USING(Sample_id) WHERE s.Sample_name='broken'", [], |r| r.get(0)).unwrap();
    assert_eq!(state, "failed");
}

#[test]
fn oom_stops_queued_samples_preserves_completed_data_and_skips_indexes() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("abort.db");
    let log = directory.path().join("diagnostics.log");
    let writer = writer(&path);
    // Inject the failure only when completing sample 2, after its coverage was written.
    writer
        .lock_conn()
        .unwrap()
        .execute_batch(
            "DROP TABLE Sample_processing;
         CREATE TABLE Sample_processing (
            Sample_id INTEGER PRIMARY KEY, State VARCHAR NOT NULL, Error VARCHAR,
            CHECK (CASE WHEN Sample_id=2 AND State='complete'
                THEN error('Out of Memory Error: injected block failure') ELSE true END)
         );
         CREATE TABLE IF NOT EXISTS Phage_termini (Packaging_id INTEGER)",
        )
        .unwrap();
    let (tx, rx) = sync_channel(3);
    for name in ["done", "broken", "later"] {
        assert!(tx.send(result(name, true)).is_ok());
    }
    drop(tx);
    let mut options = settings();
    options.create_indexes = true;
    let fatal = options.fatal.clone();
    let error = write_samples(
        writer,
        rx,
        ProgressBar::hidden(),
        Some(fs::File::create(&log).unwrap()),
        options,
    )
    .err()
    .unwrap()
    .to_string();
    assert_eq!(fatal.get().unwrap().0, "broken");
    for expected in [
        "broken",
        "Marking sample complete",
        "injected block failure",
        "--extend",
    ] {
        assert!(error.contains(expected), "{error}");
    }
    let timing = fs::read_to_string(log).unwrap();
    for expected in [
        "DuckDB memory [done]",
        "ART_INDEX=",
        "BASE_TABLE=",
        "temporary storage",
        "injected block failure",
    ] {
        assert!(timing.contains(expected), "{timing}");
    }
    let conn = duckdb::Connection::open(&path).unwrap();
    let states: String = conn
        .query_row(
            "SELECT string_agg(Sample_name || '=' || State, ',' ORDER BY Sample_id)
         FROM Sample JOIN Sample_processing USING(Sample_id)",
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert_eq!(states, "done=complete,broken=failed");
    let count: i64 = conn
        .query_row(
            "SELECT COUNT(*) FROM Coverage JOIN Sample USING(Sample_id) WHERE Sample_name='done'",
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert_eq!(count, 1);
    let indexes: i64 = conn
        .query_row(
            "SELECT COUNT(*) FROM duckdb_indexes() WHERE index_name='idx_phage_termini_pkg'",
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert_eq!(indexes, 0);
    drop(conn);

    // Reopening for --extend must reuse the interrupted ID and remove just its rows.
    let retry = DbWriter::open(&path, &[], &[], &[], true).unwrap();
    let id = retry
        .insert_sample("broken", "single-short", 10, 6, false)
        .unwrap();
    assert_eq!(id, 2);
    let remaining: Vec<i64> = retry
        .lock_conn()
        .unwrap()
        .prepare("SELECT Sample_id FROM Coverage")
        .unwrap()
        .query_map([], |r| r.get(0))
        .unwrap()
        .collect::<duckdb::Result<_>>()
        .unwrap();
    assert_eq!(remaining, vec![1]);
}
