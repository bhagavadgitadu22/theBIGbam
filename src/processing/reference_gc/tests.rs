use super::*;

fn contig(length: usize) -> ContigInfo {
    ContigInfo {
        name: "fixture".into(),
        aliases: vec![],
        length,
        sequence: None,
    }
}

#[test]
fn gc_batches_accept_exact_base_limit_and_process_oversized_contigs_alone() {
    let limit = 8 * 1024 * 1024;
    let contigs = [
        contig(limit / 2),
        contig(limit / 2),
        contig(limit + 1),
        contig(1),
    ];
    let indices = [0, 1, 2, 3];
    assert_eq!(gc_batch_end(&contigs, &indices, 0), 2);
    assert_eq!(gc_batch_end(&contigs, &indices, 2), 3);
    assert_eq!(gc_batch_end(&contigs, &indices, 3), 4);
}

#[test]
fn gc_batches_bound_zero_length_records_and_saturate_base_sums() {
    let contigs = vec![contig(0); 10_001];
    let indices: Vec<_> = (0..contigs.len()).collect();
    assert_eq!(gc_batch_end(&contigs, &indices, 0), 10_000);
    assert_eq!(gc_batch_end(&contigs, &indices, 10_000), 10_001);
    let contigs = [contig(usize::MAX), contig(1)];
    assert_eq!(gc_batch_end(&contigs, &[0, 1], 0), 1);
}

#[test]
fn gc_batch_limits_follow_selected_indices_and_loading_preserves_order() {
    let mut contigs = [contig(8 * 1024 * 1024 + 1), contig(3), contig(2)];
    assert_eq!(gc_batch_end(&contigs, &[2, 1], 0), 2);
    contigs[1].sequence = Some(b"GCC".to_vec());
    contigs[2].sequence = Some(b"AT".to_vec());
    let borrowed = load_batch(&contigs, &[2, 1], None).unwrap();
    assert!(matches!(&borrowed[0], Cow::Borrowed(_)));
    assert_eq!(borrowed[0].sequence.as_deref(), Some(b"AT".as_slice()));
    assert_eq!(borrowed[1].sequence.as_deref(), Some(b"GCC".as_slice()));
    drop(borrowed);
    let directory = tempfile::tempdir().unwrap();
    let mut store = SequenceStore::new(directory.path()).unwrap();
    store.push_batch(&mut contigs).unwrap();
    let loaded = load_batch(&contigs, &[2, 1], Some(&store)).unwrap();
    assert!(matches!(&loaded[0], Cow::Owned(_)));
    assert_eq!(loaded[0].sequence.as_deref(), Some(b"AT".as_slice()));
    assert_eq!(loaded[1].sequence.as_deref(), Some(b"GCC".as_slice()));
}
