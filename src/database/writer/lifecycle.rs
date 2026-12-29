//! Creation, extension, and finalization stages for the private writer owner.

use anyhow::{Context, Result};
use duckdb::{params, Connection};
use std::collections::HashMap;
use std::path::Path;
use std::sync::Mutex;

use super::{build_contig_length_cache, DbWriter};
use crate::database::annotations::{
    insert_annotations, insert_codon_table, insert_contig_qualifiers, populate_annotated_types,
};
use crate::database::configuration::configure_for_bulk_writes;
use crate::database::contigs::{
    insert_contig_sequences, insert_contig_sequences_with_offset, insert_contigs,
};
use crate::database::reporting::FinalizeTimings;
use crate::database::schema::{
    create_core_tables, create_intercontig_hit_table, create_mapping_tables, create_variable_tables,
};
use crate::database::views::{cleanup_unused_variables, create_views, drop_empty_tables};
use crate::types::{ContigInfo, FeatureAnnotation, VARIABLES};

impl DbWriter {
    pub(super) fn create_empty_or_populated(
        db_path: &Path,
        contigs: &[ContigInfo],
        annotations: &[FeatureAnnotation],
        contig_qualifiers: &[(i64, HashMap<String, String>)],
        has_bam: bool,
        is_mag_mode: bool,
        has_annotations: bool,
    ) -> Result<Self> {
        // Remove existing database if present
        let _ = std::fs::remove_file(db_path);

        let conn = Connection::open(db_path)
            .with_context(|| format!("Failed to create database: {}", db_path.display()))?;
        configure_for_bulk_writes(&conn)?;

        // Create tables
        create_core_tables(&conn, has_bam, is_mag_mode, has_annotations)?;
        conn.execute(
            "INSERT OR REPLACE INTO Database_metadata VALUES ('Blast_hit_storage','query-v1')",
            [],
        )?;
        create_variable_tables(&conn)?;

        insert_initial_references(&conn, contigs, annotations, contig_qualifiers, is_mag_mode)?;
        Self::from_created_database(conn, contigs, has_bam, is_mag_mode, has_annotations)
    }

    /// Open an existing database for extending with new samples/contigs.
    pub fn open(
        db_path: &Path,
        new_contigs: &[ContigInfo],
        new_annotations: &[FeatureAnnotation],
        new_contig_qualifiers: &[(i64, HashMap<String, String>)],
        has_bam: bool,
    ) -> Result<Self> {
        let conn = Connection::open(db_path)
            .with_context(|| format!("Failed to open database: {}", db_path.display()))?;
        configure_for_bulk_writes(&conn)?;

        let is_mag_mode = prepare_existing_database(&conn, has_bam)?;
        let (mut contig_name_to_id, max_contig_id) = existing_contigs(&conn)?;
        append_new_references(
            &conn,
            new_contigs,
            new_annotations,
            new_contig_qualifiers,
            max_contig_id,
            &mut contig_name_to_id,
        )?;
        let (sample_name_to_id, max_sample_id) = existing_samples(&conn)?;
        clear_finalized_tables_and_views(&conn)?;
        Self::from_reopened_database(
            conn,
            has_bam,
            is_mag_mode,
            contig_name_to_id,
            sample_name_to_id,
            max_sample_id,
        )
    }

    pub fn finalize(self) -> Result<FinalizeTimings> {
        let has_bam = self.has_bam;
        let is_mag_mode = self.is_mag_mode;
        let has_annotations = self.has_annotations;
        let report = self
            .size_report
            .into_inner()
            .map_err(|e| anyhow::anyhow!("{e}"))?;
        let conn = self.conn.into_inner().unwrap();

        let (create_views_secs, cleanup_vars_secs, drop_empty_secs) =
            finalize_views(&conn, has_bam, is_mag_mode, has_annotations)?;
        let (update_counts_secs, zero_coverage_contigs, zero_coverage_mags) =
            finalize_sample_counts(&conn, has_bam, is_mag_mode)?;

        let t = std::time::Instant::now();
        conn.execute("FORCE CHECKPOINT", [])
            .context("Failed to checkpoint database")?;
        let checkpoint_secs = t.elapsed().as_secs_f64();
        if let Some(report) = report {
            report.write(true)?;
        }

        Ok(FinalizeTimings {
            create_views_secs,
            cleanup_vars_secs,
            drop_empty_secs,
            update_counts_secs,
            checkpoint_secs,
            zero_coverage_contigs,
            zero_coverage_mags,
        })
    }
}

fn update_sample_counts(conn: &Connection, is_mag_mode: bool) -> Result<()> {
    if is_mag_mode {
        conn.execute(
            "UPDATE MAG SET Number_of_samples = (
                SELECT COUNT(DISTINCT c.Sample_id)
                FROM Coverage c
                JOIN MAG_contigs_association mca ON mca.Contig_id = c.Contig_id
                WHERE mca.MAG_id = MAG.MAG_id
            )",
            [],
        )
        .context("Failed to update MAG.Number_of_samples")?;
    } else {
        conn.execute(
            "UPDATE Contig SET Number_of_samples = (
                SELECT COUNT(DISTINCT Sample_id) FROM Coverage
                WHERE Coverage.Contig_id = Contig.Contig_id
            )",
            [],
        )
        .context("Failed to update Contig.Number_of_samples")?;
    }
    Ok(())
}

fn insert_initial_references(
    conn: &Connection,
    contigs: &[ContigInfo],
    annotations: &[FeatureAnnotation],
    contig_qualifiers: &[(i64, HashMap<String, String>)],
    is_mag_mode: bool,
) -> Result<()> {
    // Insert contigs
    insert_contigs(&conn, contigs, is_mag_mode)?;

    // Insert contig sequences (from GenBank or FASTA)
    insert_contig_sequences(&conn, contigs)?;

    // Insert codon table (standard genetic code)
    insert_codon_table(&conn)?;

    if !annotations.is_empty() {
        // Insert annotations and their qualifiers
        insert_annotations(&conn, annotations)?;

        // Insert contig-level qualifiers from source features
        insert_contig_qualifiers(&conn, contig_qualifiers)?;

        // Populate Annotated_types table with distinct Type values from Contig_annotation
        populate_annotated_types(&conn)?;
    }

    Ok(())
}

impl DbWriter {
    fn from_created_database(
        conn: Connection,
        contigs: &[ContigInfo],
        has_bam: bool,
        is_mag_mode: bool,
        has_annotations: bool,
    ) -> Result<Self> {
        // Build contig name -> id mapping
        let contig_name_to_id: HashMap<String, i64> = contigs
            .iter()
            .enumerate()
            .map(|(i, c)| (c.name.clone(), (i + 1) as i64))
            .collect();

        let contig_id_to_length: HashMap<i64, i32> = contigs
            .iter()
            .enumerate()
            .map(|(i, c)| ((i + 1) as i64, c.length as i32))
            .collect();

        if has_bam {
            Self::initialize_sample_states(&conn)?;
        }
        let terminase_cache = HashMap::new();

        Ok(Self {
            conn: Mutex::new(conn),
            size_report: Mutex::new(None),
            has_bam,
            is_mag_mode,
            has_annotations,
            contig_name_to_id,
            contig_id_to_length,
            terminase_cache,
            fastq_stats: HashMap::new(),
            sample_name_to_id: Mutex::new(HashMap::new()),
            next_sample_id: Mutex::new(1),
            next_packaging_id: Mutex::new(1),
            next_terminus_id: Mutex::new(1),
        })
    }
}

fn prepare_existing_database(conn: &Connection, has_bam: bool) -> Result<bool> {
    // Read view_mode from existing metadata (defaults to 'contig' for legacy DBs).
    let is_mag_mode = {
        let mut stmt =
            conn.prepare("SELECT Value FROM Database_metadata WHERE Key = 'View_mode'")?;
        let mut rows = stmt.query([])?;
        match rows.next()? {
            Some(r) => {
                r.get::<_, String>(0)
                    .unwrap_or_else(|_| "contig".to_string())
                    == "mag"
            }
            None => false,
        }
    };

    if has_bam {
        create_mapping_tables(&conn, is_mag_mode)
            .context("Failed to restore mapping tables for extend mode")?;
    }

    create_intercontig_hit_table(&conn)?;
    conn.execute(
        "INSERT OR REPLACE INTO Database_metadata VALUES ('Blast_hit_storage','query-v1')",
        [],
    )?;
    create_variable_tables(&conn)?;
    for variable in VARIABLES {
        conn.execute(
            "INSERT OR IGNORE INTO Column_scales VALUES (?, 'Value', ?)",
            params![variable.name, variable.value_scale.multiplier() as i32],
        )?;
    }

    Ok(is_mag_mode)
}

fn existing_contigs(conn: &Connection) -> Result<(HashMap<String, i64>, i64)> {
    // Read existing contig name -> id mapping
    let mut contig_name_to_id: HashMap<String, i64> = HashMap::new();
    let mut max_contig_id: i64 = 0;
    {
        let mut stmt = conn.prepare("SELECT Contig_id, Contig_name FROM Contig")?;
        let rows = stmt.query_map([], |row| {
            Ok((row.get::<_, i64>(0)?, row.get::<_, String>(1)?))
        })?;
        for row in rows {
            let (id, name) = row?;
            if id > max_contig_id {
                max_contig_id = id;
            }
            contig_name_to_id.insert(name, id);
        }
    }

    Ok((contig_name_to_id, max_contig_id))
}

fn append_new_references(
    conn: &Connection,
    new_contigs: &[ContigInfo],
    new_annotations: &[FeatureAnnotation],
    new_contig_qualifiers: &[(i64, HashMap<String, String>)],
    max_contig_id: i64,
    contig_name_to_id: &mut HashMap<String, i64>,
) -> Result<()> {
    // Insert new contigs with IDs continuing from max
    if !new_contigs.is_empty() {
        let mut appender = conn
            .appender("Contig")
            .context("Failed to create Contig appender")?;
        for (i, contig) in new_contigs.iter().enumerate() {
            let contig_id = max_contig_id + 1 + i as i64;
            let null_int: Option<i32> = None;
            appender.append_row(params![
                contig_id,
                &contig.name,
                contig.length as i64,
                null_int,
                null_int,
                null_int,
                null_int,
                null_int,
            ])?;
            contig_name_to_id.insert(contig.name.clone(), contig_id);
        }
        appender
            .flush()
            .context("Failed to flush new Contig appender")?;

        // Insert new contig sequences
        insert_contig_sequences_with_offset(&conn, new_contigs, max_contig_id)?;

        insert_extended_qualifiers(conn, new_contig_qualifiers, max_contig_id)?;
        insert_extended_annotations(conn, new_annotations, max_contig_id)?;

        eprintln!("Extended database with {} new contigs", new_contigs.len());
    }

    Ok(())
}

fn insert_extended_annotations(
    conn: &Connection,
    new_annotations: &[FeatureAnnotation],
    max_contig_id: i64,
) -> Result<()> {
    // Insert new annotations (remap contig_ids: parser uses 1-based, we offset by max_contig_id)
    if !new_annotations.is_empty() {
        let remapped: Vec<FeatureAnnotation> = new_annotations
            .iter()
            .map(|a| {
                let mut ann = a.clone();
                ann.contig_id += max_contig_id;
                ann
            })
            .collect();
        insert_annotations(&conn, &remapped)?;
        // Repopulate Annotated_types from full Contig_annotation table
        conn.execute("DELETE FROM Annotated_types", [])?;
        populate_annotated_types(&conn)?;
    }

    Ok(())
}

fn existing_samples(conn: &Connection) -> Result<(HashMap<String, i64>, i64)> {
    // Read existing sample name -> id mapping
    let mut sample_name_to_id: HashMap<String, i64> = HashMap::new();
    let mut max_sample_id: i64 = 0;
    {
        let has_sample_table: bool = conn.query_row(
            "SELECT COUNT(*) FROM information_schema.tables WHERE table_name = 'Sample'",
            [],
            |row| row.get::<_, i64>(0),
        )? > 0;
        if has_sample_table {
            let mut stmt = conn.prepare("SELECT Sample_id, Sample_name FROM Sample")?;
            let rows = stmt.query_map([], |row| {
                Ok((row.get::<_, i64>(0)?, row.get::<_, String>(1)?))
            })?;
            for row in rows {
                let (id, name) = row?;
                if id > max_sample_id {
                    max_sample_id = id;
                }
                sample_name_to_id.insert(name, id);
            }
        }
    }

    Ok((sample_name_to_id, max_sample_id))
}

fn clear_finalized_tables_and_views(conn: &Connection) -> Result<()> {
    // Drop existing materialized tables and views (will be recreated in finalize)
    for table in &[
        "Contig_direct_repeat_count",
        "Contig_inverted_repeat_count",
        "Contig_direct_repeat_identity",
        "Contig_inverted_repeat_identity",
    ] {
        conn.execute(&format!("DROP TABLE IF EXISTS {}", table), [])?;
    }
    for view in &[
        "Explicit_coverage",
        "Explicit_misassembly",
        "Explicit_microdiversity",
        "Explicit_side_misassembly",
        "Explicit_topology",
        "Explicit_phage_mechanisms",
        "Explicit_phage_termini",
        "Explicit_coverage_per_MAG",
        "Explicit_misassembly_per_MAG",
        "Explicit_microdiversity_per_MAG",
        "Contig_blast_hits_symmetric",
        "Contig_blast_hits_query",
    ] {
        conn.execute(&format!("DROP VIEW IF EXISTS {}", view), [])?;
    }

    Ok(())
}

impl DbWriter {
    fn from_reopened_database(
        conn: Connection,
        has_bam: bool,
        is_mag_mode: bool,
        contig_name_to_id: HashMap<String, i64>,
        sample_name_to_id: HashMap<String, i64>,
        max_sample_id: i64,
    ) -> Result<Self> {
        // Initialize next packaging/terminus IDs from existing data
        let next_packaging_id: i64 = conn
            .query_row(
                "SELECT COALESCE(MAX(Packaging_id), 0) + 1 FROM Phage_mechanisms",
                [],
                |row| row.get(0),
            )
            .unwrap_or(1);
        let next_terminus_id: i64 = conn
            .query_row(
                "SELECT COALESCE(MAX(Terminus_id), 0) + 1 FROM Phage_termini",
                [],
                |row| row.get(0),
            )
            .unwrap_or(1);

        let contig_id_to_length = build_contig_length_cache(&conn);
        if has_bam {
            Self::initialize_sample_states(&conn)?;
        }
        let terminase_cache = HashMap::new();

        let has_annotations: bool = conn.query_row(
            "SELECT COUNT(*) > 0 FROM information_schema.tables WHERE table_name = 'Contig_annotation_core'",
            [], |r| r.get(0),
        ).unwrap_or(false);

        Ok(Self {
            conn: Mutex::new(conn),
            size_report: Mutex::new(None),
            has_bam,
            is_mag_mode,
            has_annotations,
            contig_name_to_id,
            contig_id_to_length,
            terminase_cache,
            fastq_stats: HashMap::new(),
            sample_name_to_id: Mutex::new(sample_name_to_id),
            next_sample_id: Mutex::new(max_sample_id + 1),
            next_packaging_id: Mutex::new(next_packaging_id),
            next_terminus_id: Mutex::new(next_terminus_id),
        })
    }
}

fn finalize_views(
    conn: &Connection,
    has_bam: bool,
    is_mag_mode: bool,
    has_annotations: bool,
) -> Result<(f64, f64, f64)> {
    let t = std::time::Instant::now();
    create_views(&conn, has_bam, is_mag_mode, has_annotations)?;
    let create_views_secs = t.elapsed().as_secs_f64();

    let t = std::time::Instant::now();
    cleanup_unused_variables(&conn)?;
    let cleanup_vars_secs = t.elapsed().as_secs_f64();

    let drop_empty_secs = if has_bam {
        let t = std::time::Instant::now();
        drop_empty_tables(&conn)?;
        t.elapsed().as_secs_f64()
    } else {
        0.0
    };

    Ok((create_views_secs, cleanup_vars_secs, drop_empty_secs))
}

fn finalize_sample_counts(
    conn: &Connection,
    has_bam: bool,
    is_mag_mode: bool,
) -> Result<(f64, u64, u64)> {
    Ok(if has_bam {
        let t = std::time::Instant::now();
        update_sample_counts(&conn, is_mag_mode)?;
        let elapsed = t.elapsed().as_secs_f64();
        let zero_contigs: u64 = if !is_mag_mode {
            conn.query_row(
                "SELECT COUNT(*) FROM Contig WHERE Number_of_samples = 0",
                [],
                |r| r.get(0),
            )
            .unwrap_or(0)
        } else {
            0
        };
        let zero_mags: u64 = if is_mag_mode {
            conn.query_row(
                "SELECT COUNT(*) FROM MAG WHERE Number_of_samples = 0",
                [],
                |r| r.get(0),
            )
            .unwrap_or(0)
        } else {
            0
        };
        (elapsed, zero_contigs, zero_mags)
    } else {
        (0.0, 0, 0)
    })
}

fn insert_extended_qualifiers(
    conn: &Connection,
    new_contig_qualifiers: &[(i64, HashMap<String, String>)],
    max_contig_id: i64,
) -> Result<()> {
    // Insert contig-level qualifiers (remapped to new contig IDs)
    if !new_contig_qualifiers.is_empty() {
        let remapped_quals: Vec<(i64, HashMap<String, String>)> = new_contig_qualifiers
            .iter()
            .map(|(cid, quals)| (cid + max_contig_id, quals.clone()))
            .collect();
        insert_contig_qualifiers(&conn, &remapped_quals)?;
    }

    Ok(())
}
