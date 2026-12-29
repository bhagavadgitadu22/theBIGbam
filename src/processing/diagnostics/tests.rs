use super::*;

#[test]
fn timing_output_retains_section_order_overlap_notes_and_aggregate_values() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("timings.log");
    let mut file = fs::File::create(&path).unwrap();
    let mut timing = SampleTimings::default();
    timing.sample_name = "sample".into();
    timing.header_read = std::time::Duration::from_secs(1);
    timing.db_overlapped = true;
    timing.terminal.evidence_ns = 250_000_000;
    timing.terminal.parse_ns = 100_000_000;
    timing.db_detail.zoom_rows = 1;
    timing.db_detail.chunk_rows = 2;
    timing.db_detail.zoom_bytes = 3;
    timing.db_detail.chunk_bytes = 4;
    write_sample_timing(&mut file, &timing, 4).unwrap();
    finish_timing_log(
        &mut file,
        &[timing.clone(), timing],
        std::time::Duration::from_secs(2),
        &PreSampleTimings::default(),
        std::time::Instant::now(),
        &finalize_timings(),
        0.0,
        0.0,
        0.0,
        0.0,
    )
    .unwrap();
    let text = fs::read_to_string(path).unwrap();
    assert!(text.contains("### Sample: sample"));
    assert!(text.contains("DB writes overlap processing"));
    let totals = text.split("### Grand totals").nth(1).unwrap();
    assert_totals_order(totals);
    assert!(text.contains("stored evidence  : 0.250 s"));
    assert!(text.contains("output parsing   : 0.100 s"));
    assert!(totals.contains("Stored repeat lookup : 0.500 worker-seconds"));
    assert!(totals.contains("Terminal parsing     : 0.200 worker-seconds"));
    let header = totals
        .lines()
        .find(|line| line.contains("Header read"))
        .unwrap();
    assert!(header.ends_with("2.000 s"));
    assert!(totals.contains("Processing and DB write times overlap"));
    assert!(totals.contains("2 zoom rows, 4 chunk rows; 6 zoom bytes, 8 chunk bytes"));
}

fn assert_totals_order(totals: &str) {
    let mut previous = 0;
    for section in [
        "---- Pre-sample phases ----",
        "---- Per-sample phases ----",
        "---- Par-iter sub-phase sums ----",
        "---- DB write sub-phase sums ----",
        "---- Post-sample phases ----",
        "---- Memory ----",
        "---- Timed vs real ----",
    ] {
        let position = totals.find(section).unwrap();
        assert!(position > previous);
        previous = position;
    }
}

fn finalize_timings() -> FinalizeTimings {
    FinalizeTimings {
        create_views_secs: 0.0,
        cleanup_vars_secs: 0.0,
        drop_empty_secs: 0.0,
        update_counts_secs: 0.0,
        checkpoint_secs: 0.0,
        zero_coverage_contigs: 0,
        zero_coverage_mags: 0,
    }
}
