use super::super::config::test_config;
use super::*;

fn contig(name: &str) -> ContigInfo {
    ContigInfo {
        name: name.into(),
        aliases: vec![],
        length: 100,
        sequence: None,
    }
}

#[test]
fn failed_sample_processing_finishes_the_writer_in_both_execution_modes() {
    for threads in [1, 2] {
        let directory = tempfile::tempdir().unwrap();
        let output = directory.path().join("failure.db");
        let contigs = [contig("one")];
        let writer = DbWriter::create(&output, &contigs, &[], &[], true, false).unwrap();
        let bams = [directory.path().join("missing.bam")];
        let config = ProcessConfig {
            threads,
            ..test_config()
        };
        let circularity = HashMap::new();
        let inputs = RunInputs {
            bam_files: &bams,
            contigs: &contigs,
            flags: ModuleFlags::from_modules(&[]),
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
            timing_file: None,
            pre_timings: PreSampleTimings::default(),
        };
        let result = process(inputs, data).unwrap();
        assert_eq!(result.samples_processed, 0);
        assert_eq!(result.samples_failed, 1);
        assert_eq!(result.samples_no_coverage, 0);
        let connection = duckdb::Connection::open(output).unwrap();
        let count: i64 = connection
            .query_row("SELECT COUNT(*) FROM Sample", [], |row| row.get(0))
            .unwrap();
        assert_eq!(count, 0);
    }
}

#[test]
fn lookup_failure_returns_before_starting_the_parallel_database_consumer() {
    let directory = tempfile::tempdir().unwrap();
    let output = directory.path().join("lookup.db");
    let writer = DbWriter::create(&output, &[contig("known")], &[], &[], true, false).unwrap();
    let contigs = [contig("unknown")];
    let config = test_config();
    let circularity = HashMap::new();
    let inputs = RunInputs {
        bam_files: &[],
        contigs: &contigs,
        flags: ModuleFlags::from_modules(&[]),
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
        timing_file: None,
        pre_timings: PreSampleTimings::default(),
    };
    let error = process(inputs, data).err().unwrap();
    assert_eq!(error.to_string(), "Missing DB contig ID for 'unknown'");
}
