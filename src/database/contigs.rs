//! Contig metadata and sequence insertion for initial and extended databases.

use anyhow::{Context, Result};
use duckdb::{params, Connection};

use crate::types::ContigInfo;

/// Insert contigs into the database using Appender for bulk loading.
pub(crate) fn insert_contigs(
    conn: &Connection,
    contigs: &[ContigInfo],
    is_mag_mode: bool,
) -> Result<()> {
    insert_contigs_with_offset(conn, contigs, is_mag_mode, 0)
}

pub(crate) fn insert_contigs_with_offset(
    conn: &Connection,
    contigs: &[ContigInfo],
    is_mag_mode: bool,
    offset: i64,
) -> Result<()> {
    let mut appender = conn
        .appender("Contig")
        .context("Failed to create Contig appender")?;

    // MAG mode keeps Number_of_samples on MAG, so its Contig rows omit that column.
    let column_count = if is_mag_mode { 8 } else { 9 };
    for (i, contig) in contigs.iter().enumerate() {
        let id = offset + (i + 1) as i64;
        let length = contig.length as i64;
        let null_int: Option<i32> = None;
        let row = params![
            id,
            contig.name,
            length,
            null_int, // Duplication_percentage - set later from autoblast
            null_int, // GC_mean - set later from GC content computation (×10_000)
            null_int, // GC_sd - set later from GC content computation (×10_000)
            null_int, // GC_skew_amplitude - set later from GC skew computation (×10_000)
            null_int, // Positive_GC_skew_windows_percentage - set later from GC skew computation (×10_000)
            null_int, // Number_of_samples - set later (contig mode only)
        ];
        appender
            .append_row(&row[..column_count])
            .with_context(|| format!("Failed to append contig: {}", contig.name))?;
    }

    appender
        .flush()
        .context("Failed to flush Contig appender")?;
    Ok(())
}

/// Insert contig sequences into a newly created database.
pub(crate) fn insert_contig_sequences(conn: &Connection, contigs: &[ContigInfo]) -> Result<()> {
    let count = append_contig_sequences(conn, contigs, 0)?;
    eprintln!("Stored sequences for {}/{} contigs", count, contigs.len());
    Ok(())
}

/// Insert contig sequences for new contigs with an ID offset (for extend mode).
pub(crate) fn insert_contig_sequences_with_offset(
    conn: &Connection,
    contigs: &[ContigInfo],
    id_offset: i64,
) -> Result<()> {
    let count = append_contig_sequences(conn, contigs, id_offset)?;
    if count > 0 {
        eprintln!(
            "Stored sequences for {}/{} new contigs",
            count,
            contigs.len()
        );
    }
    Ok(())
}

fn append_contig_sequences(
    conn: &Connection,
    contigs: &[ContigInfo],
    id_offset: i64,
) -> Result<usize> {
    let mut appender = conn
        .appender("Contig_sequence")
        .context("Failed to create Contig_sequence appender")?;
    let mut count = 0;
    for (i, contig) in contigs.iter().enumerate() {
        if let Some(ref seq) = contig.sequence {
            let seq_str = String::from_utf8_lossy(seq);
            appender.append_row(params![id_offset + 1 + i as i64, seq_str.as_ref()])?;
            count += 1;
        }
    }
    appender
        .flush()
        .context("Failed to flush Contig_sequence appender")?;
    Ok(count)
}
