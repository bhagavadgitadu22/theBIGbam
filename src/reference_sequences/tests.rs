use super::*;
#[test]
fn candidate_dna_is_loaded_by_id_without_retaining_assembly_sequences() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("sequences.db");
    let conn = duckdb::Connection::open(&path).unwrap();
    conn.execute_batch("CREATE TABLE Contig (Contig_id BIGINT, Contig_length BIGINT); INSERT INTO Contig VALUES (7,6),(9,0); CREATE TABLE Contig_sequence (Contig_id BIGINT, Sequence VARCHAR);
            INSERT INTO Contig_sequence VALUES (7,'ATGCAA'),(9,NULL)").unwrap();
    let store =
        SequenceStore::from_connection(directory.path(), conn.try_clone().unwrap(), vec![7, 9, 10])
            .unwrap();
    assert!(store.entries.is_empty());
    assert_eq!(store.reference_length(0).unwrap(), 6);
    assert_eq!(store.load_sequence(0).unwrap(), Some(b"ATGCAA".to_vec()));
    assert_eq!(store.load_sequence(1).unwrap(), None);
    assert_eq!(store.load_sequence(2).unwrap(), None);
}
#[test]
fn shared_reader_sees_live_writer_catalog_without_reopening_a_file() {
    let directory = tempfile::tempdir().unwrap();
    let writer = duckdb::Connection::open_in_memory().unwrap();
    writer
        .execute_batch(
            "CREATE TABLE Contig (Contig_id BIGINT, Contig_length BIGINT);
            CREATE TABLE Contig_sequence (Contig_id BIGINT, Sequence VARCHAR);
            INSERT INTO Contig VALUES (7,6); INSERT INTO Contig_sequence VALUES (7,'ATGCAA')",
        )
        .unwrap();
    let store =
        SequenceStore::from_connection(directory.path(), writer.try_clone().unwrap(), vec![7])
            .unwrap();
    assert_eq!(store.reference_length(0).unwrap(), 6);
    assert_eq!(store.load_sequence(0).unwrap(), Some(b"ATGCAA".to_vec()));
    writer
        .execute("UPDATE Contig SET Contig_length=9 WHERE Contig_id=7", [])
        .unwrap();
    assert_eq!(store.reference_length(0).unwrap(), 9);
}
