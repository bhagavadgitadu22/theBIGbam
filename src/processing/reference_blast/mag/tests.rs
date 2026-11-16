use super::*;

fn run<'a>(contigs: &'a [ContigInfo], writer: &'a DbWriter) -> MagRun<'a> {
    MagRun {
        contigs,
        sequences: None,
        db_writer: writer,
        name_to_contig: contigs
            .iter()
            .enumerate()
            .map(|(i, c)| (c.name.as_str(), i))
            .collect(),
        total_mags: 1,
        started: Instant::now(),
        total_inter_count: AtomicUsize::new(0),
        mags_done: AtomicUsize::new(0),
        timing_ns: std::array::from_fn(|_| AtomicU64::new(0)),
        all_repeats: Mutex::new(Vec::new()),
    }
}

fn contigs() -> Vec<ContigInfo> {
    ["a", "b"]
        .into_iter()
        .map(|name| ContigInfo {
            name: name.into(),
            aliases: vec![],
            length: 100,
            sequence: None,
        })
        .collect()
}

#[test]
fn streamed_hit_batches_preserve_input_counts_and_flush_the_tail() {
    let directory = tempfile::tempdir().unwrap();
    let contigs = contigs();
    let writer = DbWriter::create(
        &directory.path().join("hits.db"),
        &contigs,
        &[],
        &[],
        true,
        true,
    )
    .unwrap();
    let run = run(&contigs, &writer);
    let hits = directory.path().join("hits.tsv");
    let mut text = String::from("short\na\ta\t100\t0\t0\t0\t1\t5\t1\t5\n");
    for index in 0..10_001 {
        let subject = if index % 2 == 0 { "b" } else { "a" };
        text.push_str(&format!("a\t{subject}\t97.5\t0\t0\t0\t1\t5\t10\t14\n"));
    }
    fs::write(&hits, text).unwrap();
    run.ingest_hits(&hits, "fixture").unwrap();
    assert_eq!(run.total_inter_count.load(Ordering::Relaxed), 5_001);
    let repeats = run.all_repeats.lock().unwrap();
    assert_eq!(repeats.len(), 5_000);
    assert!(repeats
        .iter()
        .all(|r| r.contig_name == "a" && r.is_direct && r.pident == 97.5));
    let count: i64 = writer
        .lock_conn()
        .unwrap()
        .query_row("SELECT COUNT(*) FROM Contig_blast_hits", [], |r| r.get(0))
        .unwrap();
    assert_eq!(count, 1);
}

#[test]
fn mag_member_loading_follows_manifest_order_and_skips_absent_dna() {
    let directory = tempfile::tempdir().unwrap();
    let mut contigs = contigs();
    contigs[1].sequence = Some(b"GCC".to_vec());
    let writer = DbWriter::create(
        &directory.path().join("members.db"),
        &contigs,
        &[],
        &[],
        true,
        true,
    )
    .unwrap();
    let run = run(&contigs, &writer);
    let members = run
        .load_members(&["missing".into(), "b".into(), "a".into(), "b".into()])
        .unwrap();
    assert_eq!(
        members.iter().map(|c| c.name.as_str()).collect::<Vec<_>>(),
        vec!["b", "b"]
    );
    assert!(members.iter().all(|c| matches!(c, Cow::Borrowed(_))));
}

#[test]
fn mag_fasta_preserves_headers_for_missing_sequences_and_eighty_base_wrapping() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("members.fasta");
    let mut contigs = contigs();
    contigs[1].sequence = Some(vec![b'C'; 81]);
    let members: Vec<_> = contigs.iter().map(Cow::Borrowed).collect();
    write_fasta(&path, &members).unwrap();
    assert_eq!(
        fs::read_to_string(path).unwrap(),
        format!(">a\n>b\n{}\nC\n", "C".repeat(80))
    );
}
