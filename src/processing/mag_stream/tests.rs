use super::super::config::test_config;
use super::*;

fn group() -> MagGroupResult {
    MagGroupResult {
        mag_name: "mag".into(),
        mag_id: 1,
        mag_cov_stats: crate::mag_blob::compute_mag_coverage_stats_from_raw(
            &[0; 100],
            100,
            &[100],
            0,
        ),
        contig_blobs: vec![],
        presences: vec![],
        packaging: vec![],
        misassembly: vec![],
        microdiversity: vec![],
        side_misassembly: vec![],
        topology: vec![],
        mapped_reads: 0,
    }
}

#[test]
fn closed_empty_stream_has_no_sample_and_start_only_stream_records_mapping_mode() {
    let directory = tempfile::tempdir().unwrap();
    let writer = DbWriter::create(
        &directory.path().join("stream.db"),
        &[],
        &[],
        &[],
        true,
        true,
    )
    .unwrap();
    let config = test_config();
    let (tx, rx) = sync_channel(2);
    drop(tx);
    let writes = StreamWriter::new(&writer, &config, false)
        .unwrap()
        .run(rx)
        .unwrap();
    assert!(writes.sample_id.is_none());
    let (tx, rx) = sync_channel(2);
    tx.send(MagStreamMessage::Start {
        sample_name: "one".into(),
        seq_type: SequencingType::ShortSingle,
        is_circular: true,
    })
    .unwrap();
    drop(tx);
    let writes = StreamWriter::new(&writer, &config, false)
        .unwrap()
        .run(rx)
        .unwrap();
    assert!(writes.sample_id.is_some());
    assert_eq!(writes.coverage_rows, 0);
    let circular: bool = writer
        .lock_conn()
        .unwrap()
        .query_row(
            "SELECT Circular_mapping FROM Sample WHERE Sample_name='one'",
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert!(circular);
}

#[test]
fn mag_threshold_rejection_is_counted_before_empty_presence_filtering() {
    let directory = tempfile::tempdir().unwrap();
    let writer = DbWriter::create(
        &directory.path().join("filter.db"),
        &[],
        &[],
        &[],
        true,
        true,
    )
    .unwrap();
    let mut config = test_config();
    config.min_aligned_fraction = 1.0;
    let mut stream = StreamWriter::new(&writer, &config, false).unwrap();
    stream.push_group(group()).unwrap();
    assert_eq!(stream.writes.mag_drops, 1);
    assert!(stream.batch.mags.is_empty());
    let config = test_config();
    let mut stream = StreamWriter::new(&writer, &config, false).unwrap();
    stream.push_group(group()).unwrap();
    assert_eq!(stream.writes.mag_drops, 0);
    assert!(stream.batch.mags.is_empty());
}

#[test]
fn mag_batch_limits_accept_exact_group_and_byte_boundaries() {
    let mut batch = MagWriteBatch::default();
    for _ in 0..63 {
        batch.push(group());
    }
    assert!(!batch.is_full());
    batch.push(group());
    assert!(batch.is_full());
    let mut batch = MagWriteBatch::default();
    batch.payload_bytes = 128 * 1024 * 1024 - 1;
    assert!(!batch.is_full());
    batch.payload_bytes += 1;
    assert!(batch.is_full());
}
