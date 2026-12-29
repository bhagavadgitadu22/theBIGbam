use super::*;
use crate::types::ContigInfo;

#[test]
fn repeat_rows_prefer_exact_names_and_only_strip_numeric_versions() {
    let directory = tempfile::tempdir().unwrap();
    let contigs: Vec<_> = ["NC_003071", "NC_003071.7"]
        .iter()
        .map(|name| ContigInfo {
            name: name.to_string(),
            aliases: vec![],
            length: 100,
            sequence: None,
        })
        .collect();
    let writer = DbWriter::create(
        &directory.path().join("repeats.db"),
        &contigs,
        &[],
        &[],
        false,
        false,
    )
    .unwrap();
    writer
        .write_repeats(&[
            repeat("NC_003071.7", true),
            repeat("NC_003071.8", false),
            repeat("NC_003071.x", true),
        ])
        .unwrap();
    let conn = writer.lock_conn().unwrap();
    let direct: Vec<(i64, i32)> = conn
        .prepare("SELECT Contig_id, Pident FROM Contig_directRepeats")
        .unwrap()
        .query_map([], |r| Ok((r.get(0)?, r.get(1)?)))
        .unwrap()
        .collect::<duckdb::Result<_>>()
        .unwrap();
    let inverted: Vec<(i64, i32)> = conn
        .prepare("SELECT Contig_id, Pident FROM Contig_invertedRepeats")
        .unwrap()
        .query_map([], |r| Ok((r.get(0)?, r.get(1)?)))
        .unwrap()
        .collect::<duckdb::Result<_>>()
        .unwrap();
    let identity = |table| (97.25 * crate::types::get_column_scale(table, "Pident")).round() as i32;
    assert_eq!(direct, vec![(2, identity("Contig_directRepeats"))]);
    assert_eq!(inverted, vec![(1, identity("Contig_invertedRepeats"))]);
}

fn repeat(name: &str, is_direct: bool) -> RepeatsData {
    RepeatsData {
        contig_name: name.into(),
        position1: 1,
        position2: 2,
        position1prime: 5,
        position2prime: 6,
        pident: 97.25,
        is_direct,
    }
}
