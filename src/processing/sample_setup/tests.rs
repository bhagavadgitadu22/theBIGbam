use super::super::config::test_config;
use super::*;
use rust_htslib::bam::{self, header::HeaderRecord};
use std::collections::HashMap;
use std::sync::Mutex;

fn fixture() -> (tempfile::TempDir, std::path::PathBuf) {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("setup.bam");
    let mut header = bam::Header::new();
    header.push_record(HeaderRecord::new(b"HD").push_tag(b"SO", "coordinate"));
    for name in ["known", "unknown", "excluded", "empty"] {
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", name)
                .push_tag(b"LN", 100),
        );
    }
    let view = bam::HeaderView::from_header(&header);
    let mut writer = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
    for line in [
        "a\t0\tknown\t1\t60\t5M\t*\t0\t0\tAAAAA\t*",
        "b\t0\tunknown\t1\t60\t5M\t*\t0\t0\tAAAAA\t*",
        "s\t256\tunknown\t1\t60\t5M\t*\t0\t0\t*\t*",
        "p\t2048\tunknown\t1\t60\t5M\t*\t0\t0\t*\t*",
        "c\t0\texcluded\t1\t60\t5M\t*\t0\t0\tAAAAA\t*",
        "u\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*",
    ] {
        writer
            .write(&bam::Record::from_sam(&view, line.as_bytes()).unwrap())
            .unwrap();
    }
    drop(writer);
    bam::index::build(&path, None, bam::index::Type::Bai, 1).unwrap();
    (directory, path)
}

#[test]
fn index_counts_ignore_unmapped_and_out_of_range_tids_for_mapped_totals() {
    let stats = vec![
        (0, 100, 2, 1),
        (2, 100, 3, 0),
        (-1, 0, 99, 4),
        (9, 100, 7, 5),
        (0, 100, 6, 0),
    ];
    let counts = IndexCounts::from_stats(stats.clone(), 3);
    assert_eq!(counts.mapped_per_tid, vec![6, 0, 3]);
    assert_eq!(counts.bai_mapped_reads, 9);
    assert_eq!(counts.unmapped_reads, 10);
    assert_eq!(counts.idx_stats, stats);
}

#[test]
fn preparation_preserves_header_order_actual_ids_and_excluded_primary_read_counts() {
    let (_directory, path) = fixture();
    let config = ProcessConfig {
        sequencing_type: Some(SequencingType::ShortSingle),
        enable_timing: true,
        ..test_config()
    };
    let lookup = HashMap::from([
        ("known", (3usize, 17i64)),
        ("excluded", (8, 42)),
        ("empty", (7, 99)),
    ]);
    let mags = MagMemberLookup::from([("known".into(), ("mag".into(), 5, 0, 100))]);
    let starts = Mutex::new(Vec::new());
    let sink = |message| {
        if let MagStreamMessage::Start {
            sample_name,
            seq_type,
            is_circular,
        } = message
        {
            starts
                .lock()
                .unwrap()
                .push((sample_name, seq_type, is_circular));
        } else {
            panic!("setup must not emit MAG payloads");
        }
        Ok(())
    };
    let mut timing = Some(SampleTimings::default());
    let prepared = prepare(
        SetupInputs {
            bam_path: &path,
            config: &config,
            contig_by_name: &lookup,
            mag_member_lookup: Some(&mags),
            mag_sink: Some(&sink),
            sample_name: "fixture",
            is_circular: true,
        },
        &mut timing,
    )
    .unwrap();
    assert_preparation(&prepared, &config, &timing.unwrap(), &starts);
}

#[test]
fn zero_mapped_records_produce_no_jobs_even_when_reference_names_match() {
    let (_directory, path) = fixture();
    let reader = IndexedReader::from_path(path).unwrap();
    let lookup = HashMap::from([("known", (0usize, 17i64))]);
    assert!(select_jobs(&reader, 4, &[0, 0, 0, 0], &lookup).is_empty());
    assert_eq!(
        select_jobs(&reader, 4, &[1, 0, 0, 0], &lookup),
        vec![(0, 17, "known".into(), 100)]
    );
}

#[test]
fn failing_start_sink_stops_preparation_before_index_and_excluded_read_work() {
    let (_directory, path) = fixture();
    let config = ProcessConfig {
        sequencing_type: Some(SequencingType::ShortSingle),
        enable_timing: true,
        ..test_config()
    };
    let lookup = HashMap::<&str, usize>::new();
    let sink = |_| -> Result<()> { anyhow::bail!("fixture sink stopped") };
    let mut timing = Some(SampleTimings::default());
    let error = prepare(
        SetupInputs {
            bam_path: &path,
            config: &config,
            contig_by_name: &lookup,
            mag_member_lookup: None,
            mag_sink: Some(&sink),
            sample_name: "fixture",
            is_circular: false,
        },
        &mut timing,
    )
    .err()
    .unwrap();
    assert_eq!(error.to_string(), "fixture sink stopped");
    assert_eq!(config.primary_reads_seen.load(Ordering::Relaxed), 0);
    assert_eq!(timing.unwrap().total_read_count, std::time::Duration::ZERO);
}

fn assert_preparation(
    prepared: &PreparedSample,
    config: &ProcessConfig,
    timing: &SampleTimings,
    starts: &Mutex<Vec<(String, SequencingType, bool)>>,
) {
    assert_eq!(
        prepared.jobs,
        vec![
            (0, 17, "known".into(), 100),
            (2, 42, "excluded".into(), 100)
        ]
    );
    assert_eq!(
        (
            prepared.n_refs,
            prepared.bai_mapped_reads,
            prepared.unmapped_reads
        ),
        (4, 5, 1)
    );
    assert_eq!(config.primary_reads_seen.load(Ordering::Relaxed), 2);
    assert_eq!(timing.n_contigs_in_bam, 4);
    let starts = starts.lock().unwrap();
    assert_eq!(starts.len(), 1);
    assert_eq!(starts[0].0, "fixture");
    assert!(matches!(starts[0].1, SequencingType::ShortSingle));
    assert!(starts[0].2);
}
