//! Bounded database reference export into one subject and query shard FASTAs.

use crate::db::DbWriter;
use anyhow::Result;
use duckdb::Connection;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

pub(super) struct ExportedReferences {
    pub(super) temporary: tempfile::TempDir,
    pub(super) subject: PathBuf,
    pub(super) query_files: Vec<PathBuf>,
    pub(super) ids: Vec<i64>,
}

pub(super) fn export_references(writer: &DbWriter) -> Result<ExportedReferences> {
    let temporary = tempfile::Builder::new()
        .prefix("thebigbam-global-blast-")
        .tempdir()?;
    let subject = temporary.path().join("references.fa");
    let mut export = FastaExport {
        directory: temporary.path(),
        database_fasta: BufWriter::new(File::create(&subject)?),
        query_files: Vec::new(),
        query: None,
        query_bases: 0,
        query_count: 0,
        ids: Vec::new(),
    };
    let mut after = 0i64;
    eprintln!("Reference BLAST all: exporting the complete reference collection (including existing references)");
    {
        let conn = writer.lock_conn()?;
        loop {
            let batch = reference_ids(&conn, after)?;
            if batch.is_empty() {
                break;
            }
            let first = batch[0];
            after = *batch.last().unwrap();
            export_range(&conn, first, after, &mut export)?;
        }
    }
    let (query_files, ids) = export.finish()?;
    anyhow::ensure!(!ids.is_empty(), "--blast all requires reference DNA in Contig_sequence; provide annotations with sequences or --assembly");
    Ok(ExportedReferences {
        temporary,
        subject,
        query_files,
        ids,
    })
}

fn reference_ids(conn: &Connection, after: i64) -> Result<Vec<i64>> {
    let mut stmt = conn
        .prepare("SELECT Contig_id FROM Contig WHERE Contig_id>? ORDER BY Contig_id LIMIT 128")?;
    let rows = stmt.query_map(duckdb::params![after], |r| r.get::<_, i64>(0))?;
    let ids = rows.collect::<duckdb::Result<Vec<_>>>()?;
    Ok(ids)
}

fn export_range(
    conn: &Connection,
    first: i64,
    after: i64,
    export: &mut FastaExport<'_>,
) -> Result<()> {
    let mut stmt=conn.prepare("SELECT Contig_id,Sequence FROM Contig_sequence WHERE Contig_id BETWEEN ? AND ? AND Sequence IS NOT NULL ORDER BY Contig_id")?;
    for row in stmt.query_map(duckdb::params![first, after], |r| {
        Ok((r.get::<_, i64>(0)?, r.get::<_, String>(1)?))
    })? {
        let (id, sequence) = row?;
        export.write_sequence(id, &sequence)?;
    }
    Ok(())
}

struct FastaExport<'a> {
    directory: &'a Path,
    database_fasta: BufWriter<File>,
    query_files: Vec<PathBuf>,
    query: Option<BufWriter<File>>,
    query_bases: usize,
    query_count: usize,
    ids: Vec<i64>,
}

impl FastaExport<'_> {
    fn write_sequence(&mut self, id: i64, sequence: &str) -> Result<()> {
        if sequence.is_empty() {
            return Ok(());
        }
        if self.query.is_none() || self.query_bases >= 32 * 1024 * 1024 || self.query_count >= 512 {
            self.rotate_query()?;
        }
        // Bare c10000-style IDs are interpreted as accessions by BLAST.
        // Force local IDs in both FASTAs so query and subject labels round-trip.
        writeln!(self.database_fasta, ">lcl|c{id}")?;
        writeln!(self.query.as_mut().unwrap(), ">lcl|c{id}")?;
        for chunk in sequence.as_bytes().chunks(80) {
            self.database_fasta.write_all(chunk)?;
            self.database_fasta.write_all(b"\n")?;
            self.query.as_mut().unwrap().write_all(chunk)?;
            self.query.as_mut().unwrap().write_all(b"\n")?;
        }
        self.ids.push(id);
        self.query_bases += sequence.len();
        self.query_count += 1;
        Ok(())
    }

    fn rotate_query(&mut self) -> Result<()> {
        if let Some(mut previous) = self.query.take() {
            previous.flush()?;
        }
        let path = self
            .directory
            .join(format!("queries-{}.fa", self.query_files.len()));
        self.query = Some(BufWriter::new(std::fs::File::create(&path)?));
        self.query_files.push(path);
        self.query_bases = 0;
        self.query_count = 0;
        Ok(())
    }

    fn finish(mut self) -> Result<(Vec<PathBuf>, Vec<i64>)> {
        self.database_fasta.flush()?;
        drop(self.database_fasta);
        if let Some(mut query) = self.query.take() {
            query.flush()?;
        }
        Ok((self.query_files, self.ids))
    }
}

#[cfg(test)]
mod tests;
