use super::*;

fn contig_names(parsed: &ReferenceAnnotations) -> Vec<&str> {
    parsed.contigs.iter().map(|c| c.name.as_str()).collect()
}

fn annotation_ids(parsed: &ReferenceAnnotations) -> Vec<i64> {
    parsed.annotations.iter().map(|a| a.contig_id).collect()
}

fn write_gff(path: &Path, name: &str, fasta: Option<&str>) {
    let mut text = format!(
        "##gff-version 3\n##sequence-region {name} 1 9\n{name}\ttest\tCDS\t1\t9\t.\t+\t0\tID={name}_cds\n"
    );
    if let Some(sequence) = fasta {
        text.push_str(&format!("##FASTA\n>{name}\n{sequence}\n"));
    }
    fs::write(path, text).unwrap();
}

#[test]
fn directory_order_defines_global_ids_and_ignores_unrelated_entries() {
    let directory = tempfile::tempdir().unwrap();
    write_gff(&directory.path().join("b.gff"), "alpha", None);
    write_gff(&directory.path().join("a.gff"), "zeta", None);
    fs::write(directory.path().join("ignore.txt"), "unrelated").unwrap();
    fs::create_dir(directory.path().join("nested.gff")).unwrap();
    let parsed = collect_annotation_directory(directory.path()).unwrap();
    assert_eq!(contig_names(&parsed), vec!["zeta", "alpha"]);
    assert_eq!(annotation_ids(&parsed), vec![1, 2]);
    assert_eq!(
        parsed.annotations[1].qualifiers.get("ID").unwrap(),
        "alpha_cds"
    );
}

#[test]
fn empty_annotation_directory_reports_its_path() {
    let directory = tempfile::tempdir().unwrap();
    let error = collect_annotation_directory(directory.path())
        .err()
        .unwrap();
    assert_eq!(
        error.to_string(),
        format!(
            "No annotation files found in directory: {}",
            directory.path().display()
        )
    );
}

#[test]
fn append_offsets_contig_qualifiers_with_annotations() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("one.gff");
    write_gff(&path, "one", None);
    let mut parsed = ReferenceAnnotations::default();
    parsed.append(parse_annotations(&path).unwrap());
    write_gff(&path, "two", None);
    let (contigs, annotations, _) = parse_annotations(&path).unwrap();
    let qualifiers = HashMap::from([("source".to_string(), "second file".to_string())]);
    parsed.append((contigs, annotations, vec![(1, qualifiers.clone())]));
    assert_eq!(parsed.annotations[1].contig_id, 2);
    assert_eq!(parsed.qualifiers, vec![(2, qualifiers)]);
}

#[test]
fn mag_fasta_keeps_annotation_sequences_and_adds_unmatched_members_before_next_mag() {
    let directory = tempfile::tempdir().unwrap();
    let gb = directory.path().join("first.gff");
    let asm = directory.path().join("first.fa");
    let second = directory.path().join("second.gff");
    write_gff(&gb, "annotated", Some("ATGAAATAA"));
    write_gff(&second, "second", None);
    fs::write(&asm, ">annotated\nCCCCCCCCC\n>extra\nGGG\n").unwrap();
    let manifest = vec![
        MagInput {
            name: "first".into(),
            gb_path: Some(gb),
            asm_path: Some(asm),
        },
        MagInput {
            name: "second".into(),
            gb_path: Some(second),
            asm_path: None,
        },
    ];
    let (parsed, mags) = collect_mags(Path::new(""), &manifest).unwrap();
    assert_eq!(contig_names(&parsed), vec!["annotated", "extra", "second"]);
    assert_eq!(
        parsed.contigs[0].sequence.as_deref(),
        Some(b"ATGAAATAA".as_slice())
    );
    assert_eq!(
        parsed.contigs[1].sequence.as_deref(),
        Some(b"GGG".as_slice())
    );
    assert_eq!(annotation_ids(&parsed), vec![1, 3]);
    assert_eq!(
        mags,
        vec![
            ("first".into(), vec!["annotated".into(), "extra".into()]),
            ("second".into(), vec!["second".into()])
        ]
    );
}

#[test]
fn global_annotations_match_mag_contigs_by_name_and_skip_unknown_contigs() {
    let directory = tempfile::tempdir().unwrap();
    let asm = directory.path().join("mag.fa");
    fs::write(&asm, ">zeta\nATGAAATAA\n>alpha\nATGCCCTAA\n").unwrap();
    let global = directory.path().join("global.gff");
    let mut text = String::from("##gff-version 3\n");
    for name in ["alpha", "orphan", "zeta"] {
        text.push_str(&format!(
            "{name}\ttest\tCDS\t1\t9\t.\t+\t0\tID={name}_cds\n"
        ));
    }
    fs::write(&global, text).unwrap();
    let manifest = [MagInput {
        name: "mag".into(),
        gb_path: None,
        asm_path: Some(asm),
    }];
    let (parsed, mags) = collect_mags(&global, &manifest).unwrap();
    assert_eq!(contig_names(&parsed), vec!["zeta", "alpha"]);
    assert_eq!(annotation_ids(&parsed), vec![2, 1]);
    assert_eq!(
        mags,
        vec![("mag".into(), vec!["zeta".into(), "alpha".into()])]
    );
}
