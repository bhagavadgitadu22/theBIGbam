use super::*;
use crate::types::ContigInfo;

#[test]
fn export_skips_missing_dna_and_splits_after_512_sequences_across_database_batches() {
    let directory = tempfile::tempdir().unwrap();
    let contigs: Vec<_> = (0..515)
        .map(|index| ContigInfo {
            name: format!("c{index}"),
            aliases: vec![],
            length: 3,
            sequence: (index != 1 && index != 2).then(|| b"ATG".to_vec()),
        })
        .collect();
    let writer = DbWriter::create(
        &directory.path().join("export.db"),
        &contigs,
        &[],
        &[],
        false,
        false,
    )
    .unwrap();
    let exported = export_references(&writer).unwrap();
    assert_eq!(exported.ids.len(), 513);
    assert_eq!(exported.ids[0], 1);
    assert_eq!(exported.ids[1], 4);
    assert_eq!(exported.ids.last(), Some(&515));
    assert_eq!(exported.query_files.len(), 2);
    let first = std::fs::read_to_string(&exported.query_files[0]).unwrap();
    let second = std::fs::read_to_string(&exported.query_files[1]).unwrap();
    assert_eq!(
        first.lines().filter(|line| line.starts_with('>')).count(),
        512
    );
    assert_eq!(second, ">c515\nATG\n");
    assert_eq!(
        std::fs::read_to_string(&exported.subject).unwrap(),
        first + &second
    );
    let temporary_path = exported.temporary.path().to_path_buf();
    drop(exported);
    assert!(!temporary_path.exists());
}

#[test]
fn shard_rotation_uses_prior_base_count_and_keeps_eighty_base_lines() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("subject.fa");
    let mut export = FastaExport {
        directory: directory.path(),
        database_fasta: BufWriter::new(File::create(&path).unwrap()),
        query_files: Vec::new(),
        query: None,
        query_bases: 0,
        query_count: 0,
        ids: Vec::new(),
    };
    export.write_sequence(7, &"A".repeat(81)).unwrap();
    export.query_bases = 32 * 1024 * 1024;
    export.write_sequence(19, "CCC").unwrap();
    export.write_sequence(20, "").unwrap();
    let (queries, ids) = export.finish().unwrap();
    assert_eq!(ids, vec![7, 19]);
    assert_eq!(queries.len(), 2);
    assert_eq!(
        std::fs::read_to_string(&queries[0]).unwrap(),
        format!(">c7\n{}\nA\n", "A".repeat(80))
    );
    assert_eq!(std::fs::read_to_string(&queries[1]).unwrap(), ">c19\nCCC\n");
}

#[test]
fn missing_reference_dna_is_rejected_before_subprocess_execution() {
    let directory = tempfile::tempdir().unwrap();
    let writer = DbWriter::create(
        &directory.path().join("empty.db"),
        &[],
        &[],
        &[],
        false,
        false,
    )
    .unwrap();
    let error = export_references(&writer).err().unwrap();
    assert!(error
        .to_string()
        .starts_with("--blast all requires reference DNA"));
}
