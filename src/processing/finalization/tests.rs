use super::*;
use crate::types::ContigInfo;

#[test]
fn annotation_only_finalization_handles_optional_indexes_and_timing_without_samples() {
    for create_indexes in [false, true] {
        for enable_timing in [false, true] {
            check_annotation_finalization(create_indexes, enable_timing);
        }
    }
}

fn check_annotation_finalization(create_indexes: bool, enable_timing: bool) {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("annotations.db");
    let contig = ContigInfo {
        name: "one".into(),
        aliases: vec![],
        length: 3,
        sequence: None,
    };
    let writer = DbWriter::create(&path, &[contig], &[], &[], false, false).unwrap();
    let log = directory.path().join("timing.log");
    let mut file = Some(fs::File::create(&log).unwrap());
    let result =
        finish_annotations(writer, 1, 0, create_indexes, enable_timing, &mut file).unwrap();
    assert_eq!(
        (
            result.samples_processed,
            result.samples_failed,
            result.samples_no_coverage
        ),
        (0, 0, 0)
    );
    assert_eq!(
        (
            result.total_time_secs,
            result.processing_time_secs,
            result.writing_time_secs
        ),
        (0.0, 0.0, 0.0)
    );
    let connection = duckdb::Connection::open(&path).unwrap();
    let count: i64 = connection
        .query_row("SELECT COUNT(*) FROM Contig", [], |r| r.get(0))
        .unwrap();
    assert_eq!(count, 1);
    let text = fs::read_to_string(log).unwrap();
    if enable_timing {
        assert_finalization_log(&text);
    } else {
        assert!(text.is_empty());
    }
}

fn assert_finalization_log(text: &str) {
    let expected = [
        "### Post-sample phases",
        "  Build indexes",
        "  DB finalize",
        "    create_views",
        "    cleanup_vars",
        "    drop_empty_tables",
        "    update_counts",
        "    CHECKPOINT",
    ];
    let offsets: Vec<_> = expected
        .iter()
        .map(|section| text.find(section).unwrap())
        .collect();
    assert!(offsets.windows(2).all(|pair| pair[0] < pair[1]));
}
