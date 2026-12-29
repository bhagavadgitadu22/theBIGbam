use super::*;

fn fixture(directory: &Path) -> Connection {
    let conn = Connection::open(directory.join("cds.db")).unwrap();
    conn.execute_batch(
        r#"CREATE TABLE Contig (Contig_id INTEGER);
           CREATE TABLE Contig_annotation_core (Annotation_id INTEGER, Contig_id INTEGER,
               "Start" INTEGER, "End" INTEGER, Strand INTEGER, "Type" VARCHAR);
           CREATE TABLE Annotation_sequence (Annotation_id INTEGER, Nucleotide_sequence VARCHAR);
           INSERT INTO Contig_annotation_core VALUES
             (1,1,1,6,-1,'CDS'),(2,1,8,10,1,'gene'),(3,257,1,3,1,'CDS'),
             (5,256,2,4,1,'CDS'),(4,256,2,4,-1,'CDS'),(6,256,1,6,1,'CDS'),
             (7,513,1,3,1,'CDS'),(8,514,2,3,1,'CDS');
           INSERT INTO Annotation_sequence VALUES
             (1,'ATGAAA'),(2,'AAA'),(3,'ATG'),(4,'AAA'),(5,'CCC'),(6,'TTTTTT'),(7,NULL)"#,
    )
    .unwrap();
    conn
}

fn with_budget(conn: Connection, bytes: u64) -> DatabaseCdsSource {
    let source = DatabaseCdsSource::from_connection(conn, true).unwrap();
    source
        .loader
        .as_ref()
        .unwrap()
        .lock()
        .unwrap()
        .stats
        .budget_bytes = bytes;
    source
}

#[test]
fn resident_and_spilled_indexes_preserve_order_filtering_and_negative_lookups() {
    for budget in [0, 128, MIB] {
        let directory = tempfile::tempdir().unwrap();
        let source = with_budget(fixture(directory.path()), budget);
        assert_eq!(source.diagnostics().loads, 0);
        assert!(source.lookup(100_000).is_none());
        assert_eq!(source.diagnostics().loads, 0);
        for _ in 0..3 {
            let first = source.lookup(1).unwrap();
            let actual = first.find_cds(3).unwrap();
            assert_eq!(
                (
                    actual.start,
                    actual.end,
                    actual.strand,
                    actual.nucleotide_sequence.as_str()
                ),
                (1, 6, -1, "ATGAAA")
            );
            if budget == MIB {
                let repeated = source.lookup(1).unwrap();
                assert!(std::ptr::eq(&*first, &*repeated));
            }
            assert!(first.find_cds(9).is_none());
            assert!(source.lookup(2).is_none());
            // Last annotation ID wins for equal starts. A longer interval
            // with an earlier start still covers positions outside that tie.
            let overlap = source.lookup(256).unwrap();
            assert_eq!(overlap.find_cds(3).unwrap().nucleotide_sequence, "CCC");
            assert_eq!(overlap.find_cds(6).unwrap().nucleotide_sequence, "TTTTTT");
            assert_eq!(
                source
                    .lookup(257)
                    .unwrap()
                    .find_cds(2)
                    .unwrap()
                    .nucleotide_sequence,
                "ATG"
            );
            assert!(source.lookup(513).is_none());
            assert!(source.lookup(514).is_none());
            source.check_error().unwrap();
        }
        let stats = source.diagnostics();
        assert_eq!(stats.blocks, 3);
        assert_eq!(stats.loads, 3);
        assert!(stats.resident_bytes <= budget);
        assert_eq!(stats.resident_bytes > 0, budget > 0);
        assert_eq!(stats.spill_bytes > 0, budget < MIB);
        if let Some(file) = source.file.get() {
            let path = file.path().to_owned();
            assert_eq!(path.parent().unwrap(), directory.path());
            assert_eq!(file.as_file().metadata().unwrap().len(), stats.spill_bytes);
            drop(source);
            assert!(!path.exists());
        }
    }
}

#[test]
fn concurrent_revisits_beyond_old_fifo_capacity_load_each_block_once() {
    let directory = tempfile::tempdir().unwrap();
    let conn = fixture(directory.path());
    conn.execute_batch(
        "INSERT INTO Contig_annotation_core
             SELECT i, i*256+1, 1, 3, 1, 'CDS' FROM range(10, 90) t(i);
         INSERT INTO Annotation_sequence SELECT i, 'GAT' FROM range(10, 90) t(i)",
    )
    .unwrap();
    let source = with_budget(conn, 1024);
    std::thread::scope(|scope| {
        for worker in 0..8 {
            let source = &source;
            scope.spawn(move || {
                for pass in 0..3 {
                    for n in 0..80 {
                        let block = 10 + (n + worker * pass) % 80;
                        let cds = source.lookup(block * 256 + 1).unwrap();
                        assert_eq!(cds.find_cds(1).unwrap().nucleotide_sequence, "GAT");
                    }
                }
            });
        }
    });
    source.check_error().unwrap();
    assert_eq!(source.diagnostics().loads, 80);
    assert!(source.diagnostics().spill_bytes > 0);
}

#[test]
fn disabled_or_absent_sequences_skip_the_index() {
    for enabled in [false, true] {
        let conn = Connection::open_in_memory().unwrap();
        if !enabled {
            conn.execute_batch("CREATE TABLE Annotation_sequence (Annotation_id INTEGER)")
                .unwrap();
        }
        let source = DatabaseCdsSource::from_connection(conn, enabled).unwrap();
        assert!(source.loader.is_none());
        assert!(source.lookup(1).is_none());
        source.check_error().unwrap();
    }
}

#[test]
fn failed_load_is_reported_instead_of_silently_omitting_codon_annotations() {
    let directory = tempfile::tempdir().unwrap();
    let conn = fixture(directory.path());
    conn.execute_batch("ALTER TABLE Annotation_sequence DROP COLUMN Nucleotide_sequence")
        .unwrap();
    let source = with_budget(conn, MIB);
    assert!(source.lookup(1).is_none());
    assert!(source.check_error().is_err());
    assert!(source.lookup(257).is_none());
    assert_eq!(source.diagnostics().loads, 1);
}

#[test]
fn failed_spill_read_is_reported() {
    let directory = tempfile::tempdir().unwrap();
    let source = with_budget(fixture(directory.path()), 0);
    assert!(source.lookup(1).is_some());
    source.file.get().unwrap().as_file().set_len(0).unwrap();
    assert!(source.lookup(1).is_none());
    assert!(source
        .check_error()
        .unwrap_err()
        .to_string()
        .contains("contig 1"));
}
