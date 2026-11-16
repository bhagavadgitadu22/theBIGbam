use super::super::{config::test_config, diagnostics::timing_log_path};
use super::*;

fn inputs<'a>(config: &'a ProcessConfig, output: &'a Path) -> RunInputs<'a> {
    RunInputs {
        genbank_path: Path::new(""),
        assembly_path: Path::new(""),
        bam_files: &[],
        output_db: output,
        modules: &[],
        config,
        create_indexes: false,
        extend_db: Path::new(""),
        command_line: "pipeline regression",
    }
}

#[test]
fn invalid_blast_view_combination_fails_before_creating_output_or_timing_log() {
    let directory = tempfile::tempdir().unwrap();
    let output = directory.path().join("output.db");
    let mut config = test_config();
    config.blast = BlastMode::Mag;
    config.enable_timing = true;
    let error = run(inputs(&config, &output)).err().unwrap();
    assert_eq!(error.to_string(), "--blast mag requires --view mag");
    assert!(!output.exists());
    assert!(!timing_log_path(&output).exists());
}

#[test]
fn bam_index_validation_precedes_annotation_loading_and_timing_log_creation() {
    let directory = tempfile::tempdir().unwrap();
    let output = directory.path().join("output.db");
    let missing_annotation = directory.path().join("missing.gff");
    let bam_files = [
        directory.path().join("first.bam"),
        directory.path().join("second.bam"),
    ];
    let modules = ["Coverage".into()];
    let mut config = test_config();
    config.enable_timing = true;
    let mut run_inputs = inputs(&config, &output);
    run_inputs.bam_files = &bam_files;
    run_inputs.modules = &modules;
    run_inputs.genbank_path = &missing_annotation;
    let error = run(run_inputs).err().unwrap().to_string();
    assert!(error.contains("Validation failed with 2 error(s)"));
    assert!(error.find("Sample 'first'").unwrap() < error.find("Sample 'second'").unwrap());
    assert!(!output.exists());
    assert!(!timing_log_path(&output).exists());
}

#[test]
fn annotation_only_pipeline_preserves_data_and_phase_order_for_both_import_paths() {
    for streaming in [false, true] {
        let directory = tempfile::tempdir().unwrap();
        let annotation = directory.path().join("one.gff");
        fs::write(&annotation, "##gff-version 3\n##sequence-region one 1 9\none\ttest\tCDS\t1\t9\t.\t+\t0\tID=one_cds\n##FASTA\n>one\nATGAAATAA\n").unwrap();
        let output = directory.path().join("output.db");
        let mut config = test_config();
        config.enable_timing = true;
        let mut run_inputs = inputs(&config, &output);
        run_inputs.genbank_path = if streaming {
            directory.path()
        } else {
            &annotation
        };
        let result = run(run_inputs).unwrap();
        assert_eq!(
            (
                result.samples_processed,
                result.samples_failed,
                result.samples_no_coverage
            ),
            (0, 0, 0)
        );
        assert_eq!(result.total_time_secs, 0.0);
        assert_completed_database(&output);
        assert_phase_order(&fs::read_to_string(timing_log_path(&output)).unwrap());
        assert!(fs::read_dir(directory.path()).unwrap().all(|entry| !entry
            .unwrap()
            .file_name()
            .to_string_lossy()
            .starts_with(".thebigbam-sequences-")));
    }
}

fn assert_completed_database(output: &Path) {
    let connection = duckdb::Connection::open(output).unwrap();
    let count: i64 = connection
        .query_row("SELECT COUNT(*) FROM Contig_annotation", [], |r| r.get(0))
        .unwrap();
    assert_eq!(count, 1);
    let count: i64 = connection
        .query_row(
            "SELECT COUNT(*) FROM Contig WHERE Contig_name='one'",
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert_eq!(count, 1);
}

fn assert_phase_order(log: &str) {
    let phases = [
        "Annotation+FASTA parse",
        "DB create/open",
        "Circularity detect",
        "Autoblast",
        "GC content + skew",
        "checkpoint (post-GC)",
        "Repeat blob conversion",
        "checkpoint (post-rep)",
        "Write MAGs",
        "### Post-sample phases",
        "DB finalize",
    ];
    let offsets: Vec<_> = phases
        .iter()
        .map(|phase| log.find(phase).unwrap())
        .collect();
    assert!(offsets.windows(2).all(|pair| pair[0] < pair[1]));
}
