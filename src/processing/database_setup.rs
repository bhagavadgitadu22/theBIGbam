//! Database creation/extension setup for the processing pipeline.
//! Reference preparation remains separate from persistence and compatibility checks.

use super::references::PreparedReferences;
use super::{BlastMode, ProcessConfig, ViewMode};
use crate::db::{DbWriter};
use crate::types::{RepeatsData};
use crate::types::{ContigInfo, FeatureAnnotation};
use anyhow::{Context, Result};
use std::collections::{HashMap, HashSet};
use std::path::Path;

type ContigQualifiers = Vec<(i64, HashMap<String, String>)>;

struct ExistingReferences {
    contigs: Vec<ContigInfo>,
    contig_names: HashSet<String>,
    mag_names: HashSet<String>,
    has_annotations: bool,
    repeats: Vec<RepeatsData>,
}

#[derive(Default)]
struct NewReferences {
    contigs: Vec<ContigInfo>,
    annotations: Vec<FeatureAnnotation>,
    qualifiers: ContigQualifiers,
}

pub(super) fn prepare_database(
    references: &mut PreparedReferences,
    output_db: &Path,
    extend_db: &Path,
    modules: &[String],
    config: &ProcessConfig,
    has_bam: bool,
    has_genbank: bool,
) -> Result<(DbWriter, Option<Vec<ContigInfo>>, Vec<RepeatsData>)> {
    if !extend_db.as_os_str().is_empty() {
        extend_database(references, extend_db, config, has_bam, has_genbank)
    } else {
        let writer = create_database(references, output_db, modules, config, has_bam)?;
        Ok((writer, None, Vec::new()))
    }
}

fn read_existing_references(
    extend_db: &Path,
    config: &ProcessConfig,
) -> Result<ExistingReferences> {
    let existing_conn = duckdb::Connection::open(extend_db)
        .with_context(|| format!("Failed to open existing database: {}", extend_db.display()))?;
    crate::db::configure_for_bulk_writes(&existing_conn)?;
    validate_view_mode(&existing_conn, config.view_mode)?;
    let (contig_names, contigs) = read_contigs(&existing_conn)?;
    let mag_names = read_mag_names(&existing_conn)?;
    let has_annotations = existing_conn
        .query_row("SELECT COUNT(*) FROM Contig_annotation", [], |row| {
            row.get::<_, i64>(0)
        })
        .unwrap_or(0)
        > 0;
    let repeats = if !(config.blast == BlastMode::All) {
        read_repeats(&existing_conn)?
    } else {
        Vec::new()
    };
    // Release this connection before DbWriter reopens the database.
    drop(existing_conn);
    Ok(ExistingReferences {
        contigs,
        contig_names,
        mag_names,
        has_annotations,
        repeats,
    })
}

fn validate_view_mode(existing_conn: &duckdb::Connection, view_mode: ViewMode) -> Result<()> {
    let existing_view_mode: String = existing_conn
        .query_row(
            "SELECT Value FROM Database_metadata WHERE Key = 'View_mode'",
            [],
            |row| row.get::<_, String>(0),
        )
        .unwrap_or_else(|_| "contig".to_string());
    let existing_is_mag = existing_view_mode == "mag";
    let new_is_mag = view_mode == ViewMode::Mag;
    if existing_is_mag && !new_is_mag {
        return Err(anyhow::anyhow!(
            "existing database was built in MAG mode; --extend requires --view mag"
        ));
    }
    if !existing_is_mag && new_is_mag {
        return Err(anyhow::anyhow!(
            "cannot switch a contig-mode database to MAG mode; rebuild from scratch"
        ));
    }
    Ok(())
}

fn read_contigs(existing_conn: &duckdb::Connection) -> Result<(HashSet<String>, Vec<ContigInfo>)> {
    let mut existing_contig_names: HashSet<String> = HashSet::new();
    let mut existing_contigs: Vec<ContigInfo> = Vec::new();
    {
        let mut stmt = existing_conn.prepare("SELECT Contig_name, Contig_length FROM Contig")?;
        let rows = stmt.query_map([], |row| {
            Ok((row.get::<_, String>(0)?, row.get::<_, i64>(1)?))
        })?;
        for row in rows {
            let (name, length) = row?;
            existing_contig_names.insert(name.clone());
            existing_contigs.push(ContigInfo {
                name,
                aliases: vec![],
                length: length as usize,
                sequence: None,
            });
        }
    }
    Ok((existing_contig_names, existing_contigs))
}

fn read_mag_names(existing_conn: &duckdb::Connection) -> Result<HashSet<String>> {
    let names = {
        let has_mag_table: bool = existing_conn
            .query_row(
                "SELECT COUNT(*) > 0 FROM information_schema.tables WHERE table_name = 'MAG'",
                [],
                |row| row.get(0),
            )
            .unwrap_or(false);
        if has_mag_table {
            let mut names = HashSet::new();
            let mut stmt = existing_conn.prepare("SELECT MAG_name FROM MAG")?;
            let rows = stmt.query_map([], |row| row.get::<_, String>(0))?;
            for row in rows {
                names.insert(row?);
            }
            names
        } else {
            HashSet::new()
        }
    };
    Ok(names)
}

fn read_repeats(existing_conn: &duckdb::Connection) -> Result<Vec<RepeatsData>> {
    let mut id_to_name: HashMap<i64, String> = HashMap::new();
    {
        let mut stmt = existing_conn.prepare("SELECT Contig_id, Contig_name FROM Contig")?;
        let rows = stmt.query_map([], |row| {
            Ok((row.get::<_, i64>(0)?, row.get::<_, String>(1)?))
        })?;
        for row in rows {
            let (id, name) = row?;
            id_to_name.insert(id, name);
        }
    }
    let mut repeats_from_db = Vec::new();
    for (table, is_direct) in &[
        ("Contig_directRepeats", true),
        ("Contig_invertedRepeats", false),
    ] {
        read_repeat_table(
            existing_conn,
            table,
            *is_direct,
            &id_to_name,
            &mut repeats_from_db,
        )?;
    }
    Ok(repeats_from_db)
}

fn read_repeat_table(
    existing_conn: &duckdb::Connection,
    table: &str,
    is_direct: bool,
    id_to_name: &HashMap<i64, String>,
    repeats_from_db: &mut Vec<RepeatsData>,
) -> Result<()> {
    let has_table: bool = existing_conn
        .query_row(
            "SELECT COUNT(*) > 0 FROM information_schema.tables WHERE table_name = ?",
            duckdb::params![table],
            |row| row.get(0),
        )
        .unwrap_or(false);
    if !has_table {
        return Ok(());
    }
    let mut stmt = existing_conn.prepare(&format!(
        "SELECT Contig_id, Position1, Position2, Position1prime, Position2prime, Pident FROM {}",
        table
    ))?;
    let rows = stmt.query_map([], |row| {
        Ok((
            row.get::<_, i64>(0)?,
            row.get::<_, i32>(1)?,
            row.get::<_, i32>(2)?,
            row.get::<_, i32>(3)?,
            row.get::<_, i32>(4)?,
            row.get::<_, i32>(5)?,
        ))
    })?;
    for row in rows {
        let (cid, p1, p2, p1p, p2p, pident_int) = row?;
        if let Some(name) = id_to_name.get(&cid) {
            repeats_from_db.push(crate::types::RepeatsData {
                contig_name: name.clone(),
                position1: p1,
                position2: p2,
                position1prime: p1p,
                position2prime: p2p,
                pident: pident_int as f64
                    / crate::types::get_column_scale("Contig_directRepeats", "Pident"),
                is_direct,
            });
        }
    }
    Ok(())
}

fn extend_database(
    references: &mut PreparedReferences,
    extend_db: &Path,
    config: &ProcessConfig,
    has_bam: bool,
    has_genbank: bool,
) -> Result<(DbWriter, Option<Vec<ContigInfo>>, Vec<RepeatsData>)> {
    let existing = read_existing_references(extend_db, config)?;
    let new = select_new_references(
        references,
        &existing.contig_names,
        existing.has_annotations,
        has_genbank,
    );
    references.contigs = existing.contigs;
    for nc in &new.contigs {
        references.contigs.push(nc.clone());
    }
    references.annotations = Vec::new();
    if config.view_mode == ViewMode::Mag && !references.mag_contig_map.is_empty() {
        validate_new_mag_members(
            &new.contigs,
            &mut references.mag_contig_map,
            &existing.mag_names,
        )?;
    }
    let writer = open_database(extend_db, &new, config, has_bam)?;
    Ok((writer, Some(new.contigs), existing.repeats))
}

fn select_new_references(
    references: &mut PreparedReferences,
    existing_contig_names: &HashSet<String>,
    db_has_annotations: bool,
    has_genbank: bool,
) -> NewReferences {
    if has_genbank {
        select_annotated_references(
            std::mem::take(&mut references.contigs),
            std::mem::take(&mut references.annotations),
            std::mem::take(&mut references.contig_qualifiers),
            existing_contig_names,
        )
    } else if !db_has_annotations {
        let new_contigs: Vec<ContigInfo> = std::mem::take(&mut references.contigs)
            .into_iter()
            .filter(|c| !existing_contig_names.contains(&c.name))
            .collect();
        if !new_contigs.is_empty() {
            eprintln!("Found {} new contigs from BAM headers", new_contigs.len());
        }
        NewReferences {
            contigs: new_contigs,
            ..Default::default()
        }
    } else {
        eprintln!("No new contigs (genbank-mode database, no -g/-a provided)");
        NewReferences::default()
    }
}

/// Keep parser names for remapping after filtering; DbWriter::open adds the database ID offset.
fn select_annotated_references(
    contigs: Vec<ContigInfo>,
    annotations: Vec<FeatureAnnotation>,
    contig_qualifiers: ContigQualifiers,
    existing_contig_names: &HashSet<String>,
) -> NewReferences {
    let parser_id_to_name: HashMap<i64, String> = contigs
        .iter()
        .enumerate()
        .map(|(i, c)| ((i + 1) as i64, c.name.clone()))
        .collect();
    let new_contig_names: HashSet<String> = contigs
        .iter()
        .filter(|c| !existing_contig_names.contains(&c.name))
        .map(|c| c.name.clone())
        .collect();
    let new_contigs: Vec<ContigInfo> = contigs
        .into_iter()
        .filter(|c| new_contig_names.contains(&c.name))
        .collect();
    let new_contig_name_to_pos: HashMap<String, usize> = new_contigs
        .iter()
        .enumerate()
        .map(|(i, c)| (c.name.clone(), i))
        .collect();
    let new_annotations = remap_annotations(
        annotations,
        &parser_id_to_name,
        &new_contig_names,
        &new_contig_name_to_pos,
    );
    let new_contig_qualifiers = remap_qualifiers(
        contig_qualifiers,
        &parser_id_to_name,
        &new_contig_name_to_pos,
    );
    if !new_contigs.is_empty() {
        eprintln!(
            "Found {} new contigs to add (filtered from {} total)",
            new_contigs.len(),
            new_contigs.len() + existing_contig_names.len()
        );
    }
    NewReferences {
        contigs: new_contigs,
        annotations: new_annotations,
        qualifiers: new_contig_qualifiers,
    }
}

fn remap_annotations(
    annotations: Vec<FeatureAnnotation>,
    parser_id_to_name: &HashMap<i64, String>,
    new_contig_names: &HashSet<String>,
    new_contig_name_to_pos: &HashMap<String, usize>,
) -> Vec<FeatureAnnotation> {
    let mut new_annotations: Vec<FeatureAnnotation> = annotations
        .into_iter()
        .filter(|a| {
            parser_id_to_name
                .get(&a.contig_id)
                .map(|name| new_contig_names.contains(name))
                .unwrap_or(false)
        })
        .collect();
    // Remap contig_ids: use position+1 in new_contigs vec as temp IDs
    // DbWriter::open will add max_contig_id offset
    for ann in &mut new_annotations {
        if let Some(name) = parser_id_to_name.get(&ann.contig_id) {
            if let Some(&pos) = new_contig_name_to_pos.get(name) {
                ann.contig_id = (pos + 1) as i64;
            }
        }
    }
    new_annotations
}

fn validate_new_mag_members(
    new_contigs: &[ContigInfo],
    mag_contig_map: &mut Vec<(String, Vec<String>)>,
    existing_mag_names: &HashSet<String>,
) -> Result<()> {
    let new_contig_set: HashSet<&str> = new_contigs.iter().map(|c| c.name.as_str()).collect();
    for (mag_name, members) in mag_contig_map.iter() {
        if existing_mag_names.contains(mag_name) {
            let new_in_existing: Vec<&str> = members
                .iter()
                .filter(|m| new_contig_set.contains(m.as_str()))
                .map(|m| m.as_str())
                .collect();
            if !new_in_existing.is_empty() {
                return Err(anyhow::anyhow!(
                    "Cannot add contigs to existing MAG '{}': {:?}. \
                         Adding contigs to an existing MAG would invalidate its aggregates. \
                         Rebuild from scratch instead.",
                    mag_name,
                    new_in_existing
                ));
            }
        }
    }
    // Filter mag_contig_map to only new MAGs
    mag_contig_map.retain(|(name, _)| !existing_mag_names.contains(name));
    Ok(())
}

fn open_database(
    extend_db: &Path,
    new: &NewReferences,
    config: &ProcessConfig,
    has_bam: bool,
) -> Result<DbWriter> {
    let writer = DbWriter::open(
        extend_db,
        &new.contigs,
        &new.annotations,
        &new.qualifiers,
        has_bam,
    )?;
    if config.enable_timing {
        writer.enable_size_report(extend_db)?;
        writer.record_import_sizes(&new.contigs, &new.annotations, &new.qualifiers)?;
    }
    writer.update_metadata_modification()?;
    writer.write_compression_metadata(
        config.min_aligned_fraction,
        config.min_coverage_depth,
        config.bar_ratio,
        config.variation_percentage,
        config.min_occurrences,
    )?;
    Ok(writer)
}

fn create_database(
    references: &mut PreparedReferences,
    output_db: &Path,
    modules: &[String],
    config: &ProcessConfig,
    has_bam: bool,
) -> Result<DbWriter> {
    let writer = if let Some(writer) = references.streamed_writer.take() {
        writer
    } else {
        DbWriter::create(
            output_db,
            &references.contigs,
            &references.annotations,
            &references.contig_qualifiers,
            has_bam,
            config.view_mode == ViewMode::Mag,
        )?
    };
    if config.enable_timing && writer.enable_size_report(output_db)? {
        writer.record_import_sizes(
            &references.contigs,
            &references.annotations,
            &references.contig_qualifiers,
        )?;
    }
    writer.write_metadata(
        modules,
        config.min_aligned_fraction,
        config.min_coverage_depth,
        config.bar_ratio,
        config.variation_percentage,
        config.min_occurrences,
        config.view_mode.as_str(),
        config.blast.reference_search(),
    )?;
    Ok(writer)
}

fn remap_qualifiers(
    contig_qualifiers: ContigQualifiers,
    parser_id_to_name: &HashMap<i64, String>,
    new_contig_name_to_pos: &HashMap<String, usize>,
) -> ContigQualifiers {
    // Filter and remap contig qualifiers to new contigs only
    let new_contig_qualifiers = contig_qualifiers
        .into_iter()
        .filter_map(|(cid, quals)| {
            parser_id_to_name
                .get(&cid)
                .and_then(|name| new_contig_name_to_pos.get(name))
                .map(|&pos| ((pos + 1) as i64, quals))
        })
        .collect();
    new_contig_qualifiers
}

#[cfg(test)]
mod tests;
