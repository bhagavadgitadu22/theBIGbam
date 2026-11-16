use super::*;

#[test]
fn clipped_reversed_hits_preserve_counts_and_partner_ties() {
    let hits = vec![(10, 8, 3, 9700), (2, -2, 4, 9700), (1, 40, 50, 9900)];
    let (counts, identities) = hit_arrays(10, &hits);
    let sparse = sparse_hit_values(10, &counts, &identities, 100.0, 100.0);
    assert_eq!(sparse.positions, vec![0, 1, 2, 3, 4, 5, 6, 7]);
    assert_eq!(sparse.counts, vec![1, 1, 2, 2, 1, 1, 1, 1]);
    assert_eq!(sparse.identities, vec![9700; 8]);
    let partners: Vec<_> = sparse.metadata.iter().map(|entry| entry.partner).collect();
    assert_eq!(
        partners,
        vec![
            Some(2),
            Some(2),
            Some(2),
            Some(2),
            Some(10),
            Some(10),
            Some(10),
            Some(10)
        ]
    );
}
