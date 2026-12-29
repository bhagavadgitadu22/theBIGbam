use super::*;

#[test]
fn validation_collects_index_errors_in_input_order_before_md_checks() {
    let directory = tempfile::tempdir().unwrap();
    let paths = vec![
        directory.path().join("first_with_MD.bam"),
        directory.path().join("second.bam"),
    ];
    let message = validate_inputs(&paths, &["Misalignment".into()])
        .unwrap_err()
        .to_string();
    assert!(message.contains("Validation failed with 2 error(s)"));
    let first = message.find("Sample 'first'").unwrap();
    let second = message.find("Sample 'second'").unwrap();
    assert!(first < second);
    assert!(message.contains("samtools index"));
    assert!(!message.contains("Sample(s) missing MD tags"));
}

#[test]
fn coverage_index_validation_accepts_both_supported_index_names() {
    let directory = tempfile::tempdir().unwrap();
    let paths = vec![
        directory.path().join("first.bam"),
        directory.path().join("second.bam"),
    ];
    // Coverage validation checks index presence without opening BAM records.
    std::fs::write(paths[0].with_extension("bam.bai"), b"").unwrap();
    std::fs::write(paths[1].with_extension("bai"), b"").unwrap();
    validate_inputs(&paths, &["Coverage".into()]).unwrap();
}

#[test]
fn mapping_headers_parse_original_totals_and_preserve_legacy_fallback() {
    assert_eq!(mapping_metadata(b"@CO\ttheBIGbam:circular=false\n").unwrap(), (false, None));
    let header = b"@CO\ttheBIGbam:circular=true\n@CO\ttheBIGbam:fastq=40000000,6000000000,20000000\n";
    let (circular, stats) = mapping_metadata(header).unwrap();
    assert!(circular);
    assert_eq!(stats.unwrap(), crate::types::FastqStats {
        reads: 40000000, bases: 6000000000, pairs: 20000000,
    });
    assert!(mapping_metadata(b"@CO\ttheBIGbam:fastq=1,100,2").is_err());
    assert!(mapping_metadata(&[header.as_slice(), header.as_slice()].concat()).is_err());
}
