use super::*;

#[test]
fn repeat_parser_preserves_order_orientations_and_per_contig_names() {
    let text = "\nshort\nq\ts\t99\t0\t0\t0\t1\t5\t1\t5\n\
q\ts\t97.5\t0\t0\t0\t1\t5\t10\t14\n\
q\ts\t88\t0\t0\t0\t8\t3\t4\t9\n";
    let repeats = parse_repeats(text, "actual_contig");
    assert_eq!(repeats.len(), 2);
    assert!(repeats.iter().all(|r| r.contig_name == "actual_contig"));
    assert!(repeats[0].is_direct);
    assert!(!repeats[1].is_direct);
    assert_eq!((repeats[0].pident, repeats[1].pident), (97.5, 88.0));
    assert_eq!((repeats[1].position1, repeats[1].position2), (8, 3));
}

#[test]
fn repeat_parser_keeps_numeric_fallbacks_and_degenerate_direction_rules() {
    let repeats = parse_repeats(
        "q\ts\tbad\t0\t0\t0\tbad\t3\t5\t7\nq\ts\t90\t0\t0\t0\t1\t1\t4\t4",
        "contig",
    );
    assert_eq!(repeats.len(), 2);
    assert_eq!(repeats[0].pident, 0.0);
    assert_eq!(repeats[0].position1, 0);
    assert!(repeats[0].is_direct);
    assert!(!repeats[1].is_direct);
}

#[test]
fn contig_fasta_skips_missing_sequences_and_wraps_at_eighty_bases() {
    let present = ContigInfo {
        name: "present".into(),
        aliases: vec![],
        length: 81,
        sequence: Some(vec![b'A'; 81]),
    };
    let absent = ContigInfo {
        name: "absent".into(),
        aliases: vec![],
        length: 0,
        sequence: None,
    };
    let file = write_contigs_fasta(&[&absent, &present]).unwrap();
    assert_eq!(
        std::fs::read_to_string(file.path()).unwrap(),
        format!(">present\n{}\nA\n", "A".repeat(80))
    );
}
