//! Remove unsupported entities in bulk after all sample and MAG filters have run.

use super::DbWriter;
use crate::database::annotations::populate_annotated_types;
use crate::types::DropEmpty;
use anyhow::Result;
use duckdb::Connection;
use std::collections::HashSet;

impl DbWriter {
    pub(crate) fn drop_empty(&self, options: DropEmpty, complete: bool) -> Result<()> {
        if !options.references && !options.samples {
            return Ok(());
        }
        let mut conn = self.lock_conn()?;
        if !complete
            || conn.query_row(
                "SELECT EXISTS (SELECT 1 FROM Sample_processing WHERE State <> 'complete')",
                [],
                |row| row.get::<_, bool>(0),
            )?
        {
            eprintln!("WARNING: Skipping empty reference/sample removal because sample processing is incomplete.");
            return Ok(());
        }

        // Coverage contains retained presences, including samples from earlier runs.
        let mag = self.is_mag_mode;
        let stage = |name: &str, query: &str| -> Result<u64> {
            conn.execute(&format!("CREATE TEMP TABLE {name} AS {query}"), [])?;
            Ok(
                conn.query_row(&format!("SELECT count(*) FROM {name}"), [], |row| {
                    row.get(0)
                })?,
            )
        };
        let samples = if options.samples {
            stage(
                "Empty_samples",
                "SELECT Sample_id FROM Sample ANTI JOIN Coverage USING (Sample_id)",
            )?
        } else {
            0
        };
        let (mags, contigs) = if !options.references {
            (0, 0)
        } else if mag {
            let mags = stage(
                "Empty_mags",
                "SELECT MAG_id FROM MAG ANTI JOIN (
                    SELECT a.MAG_id FROM MAG_contigs_association a JOIN Coverage USING (Contig_id)
                 ) supported USING (MAG_id)",
            )?;
            let contigs = stage(
                "Empty_contigs",
                "SELECT Contig_id FROM MAG_contigs_association JOIN Empty_mags USING (MAG_id)",
            )?;
            (mags, contigs)
        } else {
            (
                0,
                stage(
                    "Empty_contigs",
                    "SELECT Contig_id FROM Contig ANTI JOIN Coverage USING (Contig_id)",
                )?,
            )
        };
        if samples + contigs + mags == 0 {
            return Ok(());
        }

        let mut predicates = Vec::new();
        if samples > 0 {
            predicates.push("Sample_id IN (SELECT Sample_id FROM Empty_samples)");
        }
        if contigs > 0 {
            predicates.push("Contig_id IN (SELECT Contig_id FROM Empty_contigs)");
        }
        let filter = predicates.join(" OR ");
        // DuckDB requires referenced rows to survive until child deletes commit.
        if !filter.is_empty() {
            conn.execute(
                &format!(
                    "DELETE FROM Phage_termini WHERE Packaging_id IN
                 (SELECT Packaging_id FROM Phage_mechanisms WHERE {filter})"
                ),
                [],
            )?;
        }
        let tx = conn.transaction()?;
        let mut rebuild_hits = false;
        if !filter.is_empty() {
            delete_payload(&tx, &predicates)?;
        }
        if mag {
            if samples > 0 {
                tx.execute("DELETE FROM MAG_coverage WHERE Sample_id IN (SELECT Sample_id FROM Empty_samples)", [])?;
            }
            if mags > 0 {
                tx.execute(
                    "DELETE FROM MAG_coverage WHERE MAG_id IN (SELECT MAG_id FROM Empty_mags)",
                    [],
                )?;
                tx.execute("DELETE FROM MAG_contigs_association WHERE MAG_id IN (SELECT MAG_id FROM Empty_mags)", [])?;
            }
        }
        if contigs > 0 {
            rebuild_hits = delete_references(&tx)?;
        }
        tx.commit()?;

        let tx = conn.transaction()?;
        if samples > 0 {
            tx.execute("DELETE FROM Sample_processing WHERE Sample_id IN (SELECT Sample_id FROM Empty_samples)", [])?;
            delete_parents(&tx, "Sample", "Empty_samples")?;
        }
        if contigs > 0 {
            delete_parents(&tx, "Contig", "Empty_contigs")?;
        }
        if mags > 0 {
            delete_parents(&tx, "MAG", "Empty_mags")?;
        }
        tx.commit()?;
        drop(conn);
        if rebuild_hits {
            self.write_intercontig_hit_features()?;
        }
        eprintln!("Removed {samples} empty samples, {mags} empty MAGs and {contigs} contigs.");
        Ok(())
    }
}

fn delete_payload(conn: &Connection, predicates: &[&str]) -> Result<()> {
    let filter = predicates.join(" OR ");
    for table in [
        "Feature_blob_chunk",
        "Feature_blob",
        "Misassembly",
        "Microdiversity",
        "Side_misassembly",
        "Topology",
        "Phage_mechanisms",
    ] {
        conn.execute(&format!("DELETE FROM {table} WHERE {filter}"), [])?;
    }
    // Custom interval tables may be contig-only or sample-specific.
    let mut stmt = conn.prepare(
        "SELECT DISTINCT v.Feature_table_name, c.column_name FROM Variable v
         JOIN information_schema.columns c ON c.table_name = v.Feature_table_name
         WHERE v.Module = 'Custom' AND c.column_name IN ('Contig_id','Sample_id')",
    )?;
    let columns = stmt
        .query_map([], |r| Ok((r.get::<_, String>(0)?, r.get::<_, String>(1)?)))?
        .collect::<duckdb::Result<Vec<_>>>()?;
    for (table, column) in columns {
        if let Some(predicate) = predicates.iter().find(|p| p.starts_with(&column)) {
            let quoted = table.replace('"', "\"\"");
            conn.execute(&format!("DELETE FROM \"{quoted}\" WHERE {predicate}"), [])?;
        }
    }
    Ok(())
}

fn delete_references(conn: &Connection) -> Result<bool> {
    let tables = conn
        .prepare("SELECT table_name FROM information_schema.tables WHERE table_type='BASE TABLE'")?
        .query_map([], |r| r.get::<_, String>(0))?
        .collect::<duckdb::Result<HashSet<_>>>()?;
    if tables.contains("Contig_annotation_core") {
        conn.execute(
            "CREATE TEMP TABLE Empty_annotations AS SELECT Annotation_id
             FROM Contig_annotation_core JOIN Empty_contigs USING (Contig_id)",
            [],
        )?;
        for table in [
            "Annotation_segments",
            "Annotation_qualifier",
            "Annotation_sequence",
        ] {
            conn.execute(&format!("DELETE FROM {table} WHERE Annotation_id IN (SELECT Annotation_id FROM Empty_annotations)"), [])?;
        }
        conn.execute("DELETE FROM Contig_annotation_core WHERE Contig_id IN (SELECT Contig_id FROM Empty_contigs)", [])?;
        conn.execute("DELETE FROM Annotated_types", [])?;
        populate_annotated_types(conn)?;
    }
    for table in [
        "Contig_sequence",
        "Contig_qualifier",
        "Contig_blob_chunk",
        "Contig_blob",
        "Contig_directRepeats",
        "Contig_invertedRepeats",
        "Terminal_repeat_search",
        "Terminal_repeat_evidence",
    ] {
        if tables.contains(table) {
            conn.execute(
                &format!(
                    "DELETE FROM {table} WHERE Contig_id IN (SELECT Contig_id FROM Empty_contigs)"
                ),
                [],
            )?;
        }
    }
    let hit_filter = "Contig_id_1 IN (SELECT Contig_id FROM Empty_contigs)
                       OR Contig_id_2 IN (SELECT Contig_id FROM Empty_contigs)";
    let rebuild = conn.query_row(
        &format!("SELECT EXISTS (SELECT 1 FROM Contig_blast_hits WHERE {hit_filter})"),
        [],
        |r| r.get::<_, bool>(0),
    )?;
    if rebuild {
        conn.execute(
            &format!("DELETE FROM Contig_blast_hits WHERE {hit_filter}"),
            [],
        )?;
    }
    Ok(rebuild)
}

// DuckDB 1.4 reuses the FK verification chunk across delete vectors without
// resetting its NULL mask. Restrict each statement to one physical vector.
// The ID bounds also let DuckDB skip unrelated blocks of the staged IDs.
fn delete_parents(conn: &Connection, table: &str, empty: &str) -> Result<()> {
    let key = format!("{table}_id");
    let ranges = conn
        .prepare(&format!(
            "WITH blocks AS (
            SELECT min(start) AS base FROM pragma_storage_info('{table}')
            WHERE column_name = '{key}' GROUP BY row_group_id
         ), targets AS (
            SELECT rowid AS rid, {key} AS id FROM {table}
            WHERE {key} IN (SELECT {key} FROM {empty})
         )
         SELECT min(rid), max(rid), min(id), max(id)
         FROM targets ASOF JOIN blocks ON rid >= base
         GROUP BY base, (rid - base) // 2048"
        ))?
        .query_map([], |r| {
            Ok((
                r.get::<_, i64>(0)?,
                r.get::<_, i64>(1)?,
                r.get::<_, i64>(2)?,
                r.get::<_, i64>(3)?,
            ))
        })?
        .collect::<duckdb::Result<Vec<_>>>()?;
    let mut delete = conn.prepare(&format!(
        "DELETE FROM {table} WHERE rowid BETWEEN ? AND ? AND {key} IN (
            SELECT {key} FROM {empty} WHERE {key} BETWEEN ? AND ?)"
    ))?;
    for (first, last, low, high) in ranges {
        delete.execute([first, last, low, high])?;
    }
    Ok(())
}
