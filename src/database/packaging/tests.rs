use super::*;
use crate::types::ContigInfo;

fn database() -> Connection {
    let conn = Connection::open_in_memory().unwrap();
    crate::database::schema::create_core_tables(&conn, true, false, false).unwrap();
    let contig = ContigInfo {
        name: "contig".into(),
        aliases: vec![],
        length: 100,
        sequence: None,
    };
    crate::database::contigs::insert_contigs(&conn, &[contig], false).unwrap();
    conn.execute(
        "INSERT INTO Sample (Sample_id, Sample_name) VALUES (1, 'sample')",
        [],
    )
    .unwrap();
    conn
}

fn terminus(center_pos: i32, passed_poisson_test: bool) -> TerminusArea {
    TerminusArea {
        start_pos: center_pos - 1,
        end_pos: center_pos + 1,
        center_pos,
        total_spc: 11,
        coverage: 13,
        tau: 0.25,
        number_peaks: 3,
        pvalue: 3.45e-5,
        adjusted_pvalue: 1.5e-10,
        passed_poisson_test,
        passed_clipping_test: true,
        sum_clippings: 17,
        clipped_ratio: 0.2,
        expected_clippings: 2.6,
        expected_spc: 4.6,
        size: 3,
        median_clippings: 2.6,
    }
}

fn package() -> PackagingData {
    PackagingData {
        contig_id: 1,
        contig_name: "contig".into(),
        mechanism: "PAC".into(),
        left_termini: vec![terminus(2, false)],
        right_termini: vec![terminus(90, true)],
        duplication: None,
        repeat_length: None,
        median_left_termini_clippings: vec![2.6, 4.4],
        median_right_termini_clippings: vec![5.5],
    }
}

#[test]
fn packaging_batches_preserve_ids_sides_diagnostics_and_rounding() {
    let conn = database();
    let lengths = HashMap::from([(1, 100)]);
    let genes = HashMap::from([(1, vec![(1, 2)])]);
    let next_package = Mutex::new(10);
    let next_terminus = Mutex::new(20);
    let writer = PackagingWriter::new(&lengths, &genes, &next_package, &next_terminus);
    for _ in 0..2 {
        writer.write(&conn, 1, &[package()], true).unwrap();
    }
    assert_eq!(*next_package.lock().unwrap(), 12);
    assert_eq!(*next_terminus.lock().unwrap(), 24);
    assert_terminus_order(&conn);
    assert_encoded_values(&conn);
}

fn assert_terminus_order(conn: &Connection) {
    let mut stmt = conn.prepare(
        "SELECT Terminus_id, Packaging_id, Status, Center FROM Phage_termini ORDER BY Terminus_id",
    ).unwrap();
    let rows = stmt
        .query_map([], |r| {
            Ok((
                r.get::<_, i64>(0)?,
                r.get::<_, i64>(1)?,
                r.get::<_, String>(2)?,
                r.get::<_, i32>(3)?,
            ))
        })
        .unwrap()
        .collect::<duckdb::Result<Vec<_>>>()
        .unwrap();
    assert_eq!(
        rows,
        vec![
            (20, 10, "start".into(), 2),
            (21, 10, "end".into(), 90),
            (22, 11, "start".into(), 2),
            (23, 11, "end".into(), 90),
        ]
    );
}

fn assert_encoded_values(conn: &Connection) {
    let termini: i64 = conn
        .query_row(
            "SELECT count(*) FROM Phage_termini
         WHERE \"Start\" = Center - 1 AND \"End\" = Center + 1 AND \"Size\" = 3
           AND SPC = 11 AND Median_clippings = 3 AND Coverage = 13 AND Tau = 2500
           AND NumberPeaks = 3 AND Expected_SPC = 5
           AND Pvalue = '35e-6' AND Adjusted_pvalue = '15e-11'
           AND Passed_ClippingTest AND Clippings = 17 AND Clipping_excess = 2000
           AND Expected_clippings = 3
           AND Passed_PoissonTest = (Status = 'end')",
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert_eq!(termini, 4);
    let mechanisms: i64 = conn
        .query_row(
            "SELECT count(*) FROM Phage_mechanisms
         WHERE Contig_id = 1 AND Sample_id = 1 AND Packaging_mechanism = 'PAC'
           AND Duplication IS NULL AND Repeat_length IS NULL AND Terminase_distance = 12
           AND Median_left_termini_clippings = '3,4' AND Median_right_termini_clippings = '6'",
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert_eq!(mechanisms, 2);
}

#[test]
fn failed_terminus_write_does_not_advance_shared_ids() {
    let conn = database();
    let lengths = HashMap::from([(1, 100)]);
    let genes = HashMap::new();
    let next_package = Mutex::new(10);
    let next_terminus = Mutex::new(20);
    let writer = PackagingWriter::new(&lengths, &genes, &next_package, &next_terminus);
    writer.write(&conn, 1, &[package()], false).unwrap();
    // Reuse an existing terminus ID to fail after mechanism rows were appended.
    *next_terminus.lock().unwrap() = 20;
    assert!(writer.write(&conn, 1, &[package()], false).is_err());
    assert_eq!(*next_package.lock().unwrap(), 11);
    assert_eq!(*next_terminus.lock().unwrap(), 20);
}
