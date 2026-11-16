use super::*;

fn contig(name: &str, sequence: &[u8]) -> ContigInfo {
    ContigInfo {
        name: name.into(),
        aliases: vec![],
        length: sequence.len(),
        sequence: Some(sequence.to_vec()),
    }
}

#[test]
fn extension_spools_only_new_contigs_with_store_indices_local_to_the_new_list() {
    let directory = tempfile::tempdir().unwrap();
    let new = contig("new", b"GCC");
    let mut all = vec![contig("old", b"AAA"), new.clone()];
    let mut added = Some(vec![new]);
    let mut store = None;
    spool_sequences(
        &mut all,
        &mut added,
        &mut store,
        &directory.path().join("output.db"),
    )
    .unwrap();
    assert!(all.iter().all(|c| c.sequence.is_none()));
    let added = added.unwrap();
    assert!(added[0].sequence.is_none());
    assert!(has_sequence(0, &added[0], store.as_ref()));
    let loaded = store.as_ref().unwrap().load(0, &added[0]).unwrap();
    assert_eq!(loaded.name, "new");
    assert_eq!(loaded.sequence.as_deref(), Some(b"GCC".as_slice()));
}

#[test]
fn spooling_keeps_missing_sequence_slots_and_reuses_an_existing_store() {
    let directory = tempfile::tempdir().unwrap();
    let mut contigs = vec![contig("one", b"ATG"), contig("missing", b"")];
    contigs[1].sequence = None;
    let mut store = None;
    spool_sequences(
        &mut contigs,
        &mut None,
        &mut store,
        &directory.path().join("output.db"),
    )
    .unwrap();
    assert!(has_sequence(0, &contigs[0], store.as_ref()));
    assert!(!has_sequence(1, &contigs[1], store.as_ref()));
    contigs[0].sequence = Some(b"CCC".to_vec());
    spool_sequences(
        &mut contigs,
        &mut None,
        &mut store,
        &directory.path().join("output.db"),
    )
    .unwrap();
    assert_eq!(contigs[0].sequence.as_deref(), Some(b"CCC".as_slice()));
    assert_eq!(
        store
            .as_ref()
            .unwrap()
            .load(0, &contigs[0])
            .unwrap()
            .sequence
            .as_deref(),
        Some(b"ATG".as_slice())
    );
}

#[test]
fn manifest_filtering_keeps_mag_and_member_order_and_drops_empty_mags() {
    let contigs = [contig("new_b", b"G"), contig("new_a", b"C")];
    let manifest = vec![
        (
            "first".into(),
            vec!["old".into(), "new_a".into(), "new_b".into(), "new_a".into()],
        ),
        ("empty".into(), vec!["old".into()]),
        ("last".into(), vec!["new_b".into()]),
    ];
    assert_eq!(
        filtered_mag_manifest(&contigs, &manifest),
        vec![
            (
                "first".into(),
                vec!["new_a".into(), "new_b".into(), "new_a".into()]
            ),
            ("last".into(), vec!["new_b".into()]),
        ]
    );
}
