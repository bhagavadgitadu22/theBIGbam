use super::*;
use crate::gc_content::{GCSkewStats, GCStats};
use crate::types::{ContigInfo, ValueScale};

#[test]
fn shared_gc_writer_preserves_windows_signed_values_and_zero_chunks() {
    let directory = tempfile::tempdir().unwrap();
    let contigs: Vec<_> = ["signal", "empty"]
        .iter()
        .map(|name| ContigInfo {
            name: name.to_string(),
            aliases: vec![],
            length: 3000,
            sequence: None,
        })
        .collect();
    let writer = DbWriter::create(
        &directory.path().join("gc.db"),
        &contigs,
        &[],
        &[],
        false,
        false,
    )
    .unwrap();
    let mut data = vec![signal("signal"), signal("unknown"), signal("empty")];
    data[2].gc_values.clear();
    data[2].skew_values.clear();
    writer.write_gc_content(&data).unwrap();
    writer.write_gc_skew(&data).unwrap();
    let conn = writer.lock_conn().unwrap();
    let count: i64 = conn
        .query_row("SELECT count(*) FROM Contig_blob", [], |r| r.get(0))
        .unwrap();
    assert_eq!(count, 2);
    assert_signal(&conn, "gc_content", ValueScale::Raw, 1000, &[0, 0]);
    assert_signal(
        &conn,
        "gc_skew",
        ValueScale::Times100,
        3000,
        &[-100, 0, 100],
    );
}

fn signal(name: &str) -> GCContentData {
    GCContentData {
        contig_name: name.into(),
        gc_values: vec![0, 0],
        skew_values: vec![-100, 0, 100],
        stats: GCStats {
            average: 0.0,
            sd: 0.0,
        },
        skew_stats: GCSkewStats {
            amplitude: 0.0,
            percent_positive: 0.0,
        },
    }
}

fn assert_signal(conn: &Connection, name: &str, scale: ValueScale, length: u32, expected: &[i32]) {
    let id = feature_name_to_id(name).unwrap();
    let zoom: Vec<u8> = conn
        .query_row(
            "SELECT Zoom_data FROM Contig_blob WHERE Contig_id=1 AND Feature_id=?",
            params![id],
            |r| r.get(0),
        )
        .unwrap();
    assert_eq!(
        crate::blob::decode_zoom_blob_header(&zoom),
        Some((scale, false, length))
    );
    let mut stmt = conn.prepare(
        "SELECT Chunk_idx, Data FROM Contig_blob_chunk WHERE Contig_id=1 AND Feature_id=? ORDER BY Chunk_idx",
    ).unwrap();
    let chunks = stmt
        .query_map(params![id], |r| {
            Ok((r.get::<_, i32>(0)?, r.get::<_, Vec<u8>>(1)?))
        })
        .unwrap()
        .collect::<duckdb::Result<Vec<_>>>()
        .unwrap();
    assert_eq!(chunks.len(), 1);
    let decoded = crate::blob::decode_dense_from_chunks(&chunks, expected.len() as u32).unwrap();
    assert_eq!(decoded, expected);
}
