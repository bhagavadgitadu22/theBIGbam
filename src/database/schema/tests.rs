use super::*;

#[test]
fn schema_and_views_preserve_optional_input_modes() {
    for has_bam in [false, true] {
        for is_mag_mode in [false, true] {
            for has_annotations in [false, true] {
                let conn = Connection::open_in_memory().unwrap();
                create_core_tables(&conn, has_bam, is_mag_mode, has_annotations).unwrap();
                create_variable_tables(&conn).unwrap();
                crate::database::views::create_views(&conn, has_bam, is_mag_mode, has_annotations)
                    .unwrap();
                assert_mode_objects(&conn, has_bam, is_mag_mode, has_annotations);
                assert_eq!(
                    has_column(&conn, "Contig", "Number_of_samples"),
                    !is_mag_mode
                );
                assert_metadata(&conn);
                if has_bam {
                    // Extension restores the same schemas and tolerates existing tables.
                    create_mapping_tables(&conn, is_mag_mode).unwrap();
                    assert_mode_objects(&conn, has_bam, is_mag_mode, has_annotations);
                }
            }
        }
    }
}

fn assert_mode_objects(conn: &Connection, bam: bool, mag: bool, annotations: bool) {
    for (name, expected) in [
        ("Contig", true),
        ("Contig_blob", true),
        ("Contig_blob_chunk", true),
        ("Contig_blast_hits_query", true),
        ("Sample", bam),
        ("Coverage", bam),
        ("Feature_blob", bam),
        ("Feature_blob_chunk", bam),
        ("MAG", mag),
        ("MAG_contigs_association", mag),
        ("MAG_coverage", bam && mag),
        ("Contig_annotation", annotations),
        ("Annotation_segments", annotations),
        ("MAG_annotation_core", annotations && mag),
        ("Annotated_types", annotations),
        ("Explicit_coverage", bam),
        ("Explicit_coverage_per_MAG", bam && mag),
        ("Explicit_phage_termini", bam),
    ] {
        let actual: bool = conn
            .query_row(
                "SELECT EXISTS(SELECT 1 FROM information_schema.tables WHERE table_name=?)",
                params![name],
                |r| r.get(0),
            )
            .unwrap();
        assert_eq!(
            actual, expected,
            "{name}: bam={bam}, mag={mag}, annotations={annotations}"
        );
    }
}

fn has_column(conn: &Connection, table: &str, column: &str) -> bool {
    conn.query_row(
        "SELECT EXISTS(SELECT 1 FROM information_schema.columns WHERE table_name=? AND column_name=?)",
        params![table, column], |r| r.get(0),
    ).unwrap()
}

fn assert_metadata(conn: &Connection) {
    let variables: i64 = conn
        .query_row("SELECT count(*) FROM Variable", [], |r| r.get(0))
        .unwrap();
    assert_eq!(variables, VARIABLES.len() as i64);
    let gc_table: String = conn
        .query_row(
            "SELECT Feature_table_name FROM Variable WHERE Variable_name='gc_content'",
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert_eq!(gc_table, "Contig_blob");
    for (name, expected) in [("gc_content", 1), ("gc_skew", 100)] {
        let scale: i32 = conn
            .query_row(
                "SELECT Scale FROM Column_scales WHERE Feature_name=? AND Column_name='Value'",
                params![name],
                |r| r.get(0),
            )
            .unwrap();
        assert_eq!(scale, expected);
    }
}
