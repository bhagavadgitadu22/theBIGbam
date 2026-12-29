use super::*;

fn fields() -> Vec<&'static str> {
    vec![
        "lcl|c7", "c19", "97.5", "0", "0", "0", "1", "5", "9", "4", "0", "0",
    ]
}

#[test]
fn global_rows_require_all_columns_valid_numbers_and_known_labels() {
    let mut row = fields();
    assert!(GlobalAlignment::parse(&row[..10]).is_err());
    let parsed = GlobalAlignment::parse(&row).unwrap();
    let mut buffer = HitBuffer::default();
    assert!(buffer.push(parsed, &HashMap::from([(7, "query")])).is_err());
    row[2] = "bad";
    assert!(GlobalAlignment::parse(&row).is_err());
    row[2] = "97.5";
    row[6] = "bad";
    assert!(GlobalAlignment::parse(&row).is_err());
}

#[test]
fn global_rows_keep_query_direction_and_their_distinct_degenerate_orientation_rule() {
    let mut buffer = HitBuffer::default();
    let names = HashMap::from([(7, "query"), (19, "subject")]);
    buffer
        .push(GlobalAlignment::parse(&fields()).unwrap(), &names)
        .unwrap();
    assert_eq!(
        buffer.hits[0],
        ("query".into(), "subject".into(), 1, 5, 9, 4, 97.5)
    );
    assert_eq!(buffer.hit_count, 1);
    let mut row = fields();
    row[1] = "c7";
    row[6] = "1";
    row[7] = "1";
    row[8] = "4";
    row[9] = "4";
    assert!(buffer
        .push(GlobalAlignment::parse(&row).unwrap(), &names)
        .unwrap());
    assert!(buffer.repeats[0].is_direct);
    row[8] = "1";
    row[9] = "1";
    assert!(!buffer
        .push(GlobalAlignment::parse(&row).unwrap(), &names)
        .unwrap());
    assert_eq!(buffer.repeats.len(), 1);
}

#[test]
fn numeric_labels_round_trip_local_ids_and_report_invalid_labels() {
    for id in [9999, 10000, 99999, 100000] {
        assert_eq!(numeric_id(&format!("c{id}")).unwrap(), id);
        assert_eq!(numeric_id(&format!("lcl|c{id}")).unwrap(), id);
    }
    for label in ["dbj|c10000|", "lcl|cwrong", "other"] {
        assert!(numeric_id(label).unwrap_err().to_string().contains(label));
    }
}

#[test]
fn import_errors_include_output_path_line_number_and_invalid_label() {
    let directory = tempfile::tempdir().unwrap();
    let writer = DbWriter::create(
        &directory.path().join("invalid.db"),
        &[],
        &[],
        &[],
        false,
        false,
    )
    .unwrap();
    let path = directory.path().join("hits.tsv");
    std::fs::write(
        &path,
        "\nc7\tdbj|c10000|\t97.5\t0\t0\t0\t1\t5\t9\t4\t0\t0\n",
    )
    .unwrap();
    let error = import_outputs(&writer, &[], std::slice::from_ref(&path))
        .unwrap_err()
        .to_string();
    assert!(error.contains(&path.display().to_string()));
    assert!(error.contains("line 2"));
    assert!(error.contains("dbj|c10000|"));
}
