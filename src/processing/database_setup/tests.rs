use super::super::config::test_config as config;
use super::*;

fn contig(name: &str) -> ContigInfo {
    ContigInfo {
        name: name.into(),
        aliases: vec![],
        length: 9,
        sequence: None,
    }
}

fn references() -> PreparedReferences {
    PreparedReferences {
        contigs: vec![contig("old"), contig("new")],
        annotations: Vec::new(),
        contig_qualifiers: Vec::new(),
        mag_contig_map: Vec::new(),
        streamed_writer: None,
        sequence_store: None,
        streamed_annotation_count: None,
    }
}

fn annotation(contig_id: i64) -> FeatureAnnotation {
    FeatureAnnotation {
        contig_id,
        start: 1,
        end: 9,
        strand: 1,
        feature_type: "CDS".into(),
        qualifiers: HashMap::new(),
        nucleotide_sequence: None,
        protein_sequence: None,
        segments: Vec::new(),
        parent_key: None,
        self_key: None,
    }
}

#[test]
fn annotated_extension_filters_existing_and_unknown_ids_and_remaps_both_payloads() {
    let mut input = references();
    input.contigs.push(contig("another"));
    input.annotations = vec![annotation(3), annotation(1), annotation(2), annotation(99)];
    let qualifier = HashMap::from([("source".into(), "input".into())]);
    input.contig_qualifiers = vec![
        (1, qualifier.clone()),
        (3, qualifier.clone()),
        (99, qualifier.clone()),
        (2, qualifier.clone()),
    ];
    let new = select_new_references(&mut input, &HashSet::from(["old".into()]), true, true);
    assert_eq!(
        new.contigs
            .iter()
            .map(|c| c.name.as_str())
            .collect::<Vec<_>>(),
        vec!["new", "another"]
    );
    assert_eq!(
        new.annotations
            .iter()
            .map(|a| a.contig_id)
            .collect::<Vec<_>>(),
        vec![2, 1]
    );
    assert_eq!(new.qualifiers, vec![(2, qualifier.clone()), (1, qualifier)]);
    assert!(input.contigs.is_empty());
    assert!(input.annotations.is_empty());
    assert!(input.contig_qualifiers.is_empty());
}

#[test]
fn bam_only_extension_adds_contigs_only_for_unannotated_databases() {
    for annotated_database in [false, true] {
        let mut input = references();
        let new = select_new_references(
            &mut input,
            &HashSet::from(["old".into()]),
            annotated_database,
            false,
        );
        let names: Vec<_> = new.contigs.iter().map(|c| c.name.as_str()).collect();
        assert_eq!(
            names,
            if annotated_database {
                vec![]
            } else {
                vec!["new"]
            }
        );
        assert!(new.annotations.is_empty());
        assert!(new.qualifiers.is_empty());
    }
}

#[test]
fn existing_mag_rejects_new_members_before_filtering_the_manifest() {
    let mut mags = vec![
        ("existing".into(), vec!["old".into(), "new".into()]),
        ("new_mag".into(), vec!["another".into()]),
    ];
    let original = mags.clone();
    let error = validate_new_mag_members(
        &[contig("new")],
        &mut mags,
        &HashSet::from(["existing".into()]),
    )
    .unwrap_err();
    assert!(error
        .to_string()
        .contains("Cannot add contigs to existing MAG 'existing': [\"new\"]"));
    assert_eq!(mags, original);
    validate_new_mag_members(
        &[contig("another")],
        &mut mags,
        &HashSet::from(["existing".into()]),
    )
    .unwrap();
    assert_eq!(mags, vec![("new_mag".into(), vec!["another".into()])]);
}

#[test]
fn view_mode_defaults_to_contig_and_rejects_cross_mode_extension() {
    let connection = duckdb::Connection::open_in_memory().unwrap();
    validate_view_mode(&connection, ViewMode::Contig).unwrap();
    assert!(validate_view_mode(&connection, ViewMode::Mag)
        .unwrap_err()
        .to_string()
        .contains("cannot switch a contig-mode database"));
    connection.execute_batch("CREATE TABLE Database_metadata (Key VARCHAR, Value VARCHAR); INSERT INTO Database_metadata VALUES ('View_mode', 'mag');").unwrap();
    validate_view_mode(&connection, ViewMode::Mag).unwrap();
    assert_eq!(
        validate_view_mode(&connection, ViewMode::Contig)
            .unwrap_err()
            .to_string(),
        "existing database was built in MAG mode; --extend requires --view mag"
    );
}

#[test]
fn repeat_loading_uses_database_ids_scales_identity_and_skips_unknown_contigs() {
    let connection = duckdb::Connection::open_in_memory().unwrap();
    connection.execute_batch("CREATE TABLE Contig (Contig_id BIGINT, Contig_name VARCHAR, Contig_length BIGINT); INSERT INTO Contig VALUES (17, 'known', 100);").unwrap();
    assert!(read_repeats(&connection).unwrap().is_empty());
    connection.execute_batch("CREATE TABLE Contig_directRepeats (Contig_id BIGINT, Position1 INTEGER, Position2 INTEGER, Position1prime INTEGER, Position2prime INTEGER, Pident INTEGER); INSERT INTO Contig_directRepeats VALUES (17, 1, 2, 3, 4, 975000), (99, 5, 6, 7, 8, 900000);").unwrap();
    connection.execute_batch("CREATE TABLE Contig_invertedRepeats AS SELECT * FROM Contig_directRepeats WHERE Contig_id=17;").unwrap();
    let repeats = read_repeats(&connection).unwrap();
    assert_eq!(repeats.len(), 2);
    for (index, repeat) in repeats.iter().enumerate() {
        assert_eq!(repeat.contig_name, "known");
        assert_eq!(
            (
                repeat.position1,
                repeat.position2,
                repeat.position1prime,
                repeat.position2prime
            ),
            (1, 2, 3, 4)
        );
        assert_eq!(repeat.pident, 97.5);
        assert_eq!(repeat.is_direct, index == 0);
    }
    let (names, contigs) = read_contigs(&connection).unwrap();
    assert_eq!(names, HashSet::from(["known".into()]));
    assert_eq!(contigs[0].length, 100);
    assert!(contigs[0].sequence.is_none());
}

#[test]
fn mag_name_loading_accepts_legacy_database_without_mag_table() {
    let connection = duckdb::Connection::open_in_memory().unwrap();
    assert!(read_mag_names(&connection).unwrap().is_empty());
    connection
        .execute_batch(
            "CREATE TABLE MAG (MAG_name VARCHAR); INSERT INTO MAG VALUES ('first'), ('second');",
        )
        .unwrap();
    assert_eq!(
        read_mag_names(&connection).unwrap(),
        HashSet::from(["first".into(), "second".into()])
    );
}

#[test]
fn database_setup_preserves_imported_annotation_counts_for_streamed_and_collected_inputs() {
    for streaming in [true, false] {
        let directory = tempfile::tempdir().unwrap();
        let config = config();
        let (mut input, output) = import_fixture(directory.path(), &config, streaming);
        assert_eq!(input.streamed_annotation_count, streaming.then_some(1));
        assert_eq!(
            input
                .streamed_annotation_count
                .unwrap_or(input.annotations.len()),
            1
        );
        let (writer, new_contigs, repeats) = prepare_database(
            &mut input,
            &output,
            Path::new(""),
            &[],
            &config,
            false,
            true,
        )
        .unwrap();
        assert!(new_contigs.is_none());
        assert!(repeats.is_empty());
        assert!(input.streamed_writer.is_none());
        assert_eq!(
            input
                .streamed_annotation_count
                .unwrap_or(input.annotations.len()),
            1
        );
        let count: i64 = writer
            .lock_conn()
            .unwrap()
            .query_row("SELECT COUNT(*) FROM Contig_annotation", [], |row| {
                row.get(0)
            })
            .unwrap();
        assert_eq!(count, 1);
    }
}

fn import_fixture(
    directory: &Path,
    config: &ProcessConfig,
    streaming: bool,
) -> (PreparedReferences, std::path::PathBuf) {
    let annotation = directory.join("one.gff");
    std::fs::write(&annotation, "##gff-version 3\n##sequence-region one 1 9\none\ttest\tCDS\t1\t9\t.\t+\t0\tID=one_cds\n##FASTA\n>one\nATGAAATAA\n").unwrap();
    let output = directory.join("output.db");
    let genbank = if streaming {
        directory
    } else {
        annotation.as_path()
    };
    let input = super::super::references::prepare_references(
        genbank,
        Path::new(""),
        &[],
        &output,
        config,
        false,
        &mut None,
    )
    .unwrap();
    (input, output)
}
