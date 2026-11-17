//! Shared reference DNA access for annotation ingestion, GC, BLAST and terminal searches.
//! Temporary-file and database-backed modes retain their current ownership and I/O.

use crate::types::ContigInfo;
use anyhow::{Context, Result};
use std::io::Write;
#[cfg(not(unix))]
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

/// A sequential temporary sequence file with a small in-memory offset index.
/// Positional reads let BLAST workers load sequences concurrently on Unix.
pub(crate) struct SequenceStore {
    file: tempfile::NamedTempFile,
    entries: Vec<Option<(u64, usize)>>,
    end: u64,
    database: Option<std::sync::Mutex<duckdb::Connection>>,
    database_ids: Vec<i64>,
}

impl SequenceStore {
    pub(crate) fn new(directory: &Path) -> Result<Self> {
        Ok(Self {
            file: tempfile::Builder::new()
                .prefix(".thebigbam-sequences-")
                .tempfile_in(directory)?,
            entries: Vec::new(),
            end: 0,
            database: None,
            database_ids: Vec::new(),
        })
    }

    /// Candidate-only sequence reads; no assembly DNA is retained between searches.
    /// Share the writer's database instance rather than independently reopening its path.
    pub(crate) fn from_connection(
        directory: &Path,
        conn: duckdb::Connection,
        ids: Vec<i64>,
    ) -> Result<Self> {
        // Validate eagerly so a catalog error stops before processing any samples.
        conn.prepare("SELECT Contig_length FROM Contig WHERE Contig_id=?")?;
        conn.prepare("SELECT Sequence FROM Contig_sequence WHERE Contig_id=?")?;
        let mut store = Self::new(directory)?;
        store.database = Some(std::sync::Mutex::new(conn));
        store.database_ids = ids;
        Ok(store)
    }

    pub(crate) fn push_batch(&mut self, contigs: &mut [ContigInfo]) -> Result<()> {
        let mut writer = std::io::BufWriter::new(self.file.as_file_mut());
        for contig in contigs {
            let entry = if let Some(sequence) = contig.sequence.take() {
                writer
                    .write_all(&sequence)
                    .context("Writing temporary contig sequences (check free disk space)")?;
                let entry = (self.end, sequence.len());
                self.end += sequence.len() as u64;
                Some(entry)
            } else {
                None
            };
            self.entries.push(entry);
        }
        writer.flush()?;
        Ok(())
    }

    pub(crate) fn has_sequence(&self, index: usize) -> bool {
        self.entries[index].is_some()
    }

    pub(crate) fn load(&self, index: usize, contig: &ContigInfo) -> Result<ContigInfo> {
        let mut loaded = contig.clone();
        loaded.sequence = self.load_sequence(index)?;
        Ok(loaded)
    }

    pub(crate) fn general_repeats(
        &self,
        index: usize,
        name: &str,
    ) -> Result<Vec<crate::types::RepeatsData>> {
        let Some(database) = &self.database else {
            return Ok(Vec::new());
        };
        let id = self
            .database_ids
            .get(index)
            .context("Missing reference ID")?;
        let conn = database.lock().map_err(|e| anyhow::anyhow!("{e}"))?;
        let mut repeats = Vec::new();
        for (table, direct) in [
            ("Contig_directRepeats", true),
            ("Contig_invertedRepeats", false),
        ] {
            let mut stmt=conn.prepare(&format!("SELECT Position1,Position2,Position1prime,Position2prime,Pident FROM {table} WHERE Contig_id=?"))?;
            for row in stmt.query_map(duckdb::params![id], |r| {
                Ok(crate::types::RepeatsData {
                    contig_name: name.to_owned(),
                    position1: r.get(0)?,
                    position2: r.get(1)?,
                    position1prime: r.get(2)?,
                    position2prime: r.get(3)?,
                    pident: r.get::<_, i32>(4)? as f64
                        / crate::types::get_column_scale(table, "Pident"),
                    is_direct: direct,
                })
            })? {
                repeats.push(row?);
            }
        }
        Ok(repeats)
    }
    pub(crate) fn reference_length(&self, index: usize) -> Result<usize> {
        if let Some(database) = &self.database {
            return Ok(database
                .lock()
                .map_err(|e| anyhow::anyhow!("{e}"))?
                .query_row(
                    "SELECT Contig_length FROM Contig WHERE Contig_id=?",
                    duckdb::params![self.database_ids[index]],
                    |r| r.get::<_, i64>(0),
                )? as usize);
        }
        Ok(self
            .entries
            .get(index)
            .and_then(|entry| *entry)
            .map_or(0, |(_, length)| length))
    }

    pub(crate) fn load_sequence(&self, index: usize) -> Result<Option<Vec<u8>>> {
        if let Some(database) = &self.database {
            let id = self
                .database_ids
                .get(index)
                .context("Missing database sequence ID")?;
            let conn = database.lock().map_err(|e| anyhow::anyhow!("{e}"))?;
            let mut stmt =
                conn.prepare("SELECT Sequence FROM Contig_sequence WHERE Contig_id = ?")?;
            let mut rows = stmt.query(duckdb::params![id])?;
            return match rows.next()? {
                Some(row) => Ok(row.get::<_, Option<String>>(0)?.map(String::into_bytes)),
                None => Ok(None),
            };
        }
        if let Some((offset, len)) = self.entries[index] {
            let mut sequence = vec![0; len];
            #[cfg(unix)]
            {
                use std::os::unix::fs::FileExt;
                self.file.as_file().read_exact_at(&mut sequence, offset)?;
            }
            #[cfg(not(unix))]
            {
                let mut file = self.file.reopen()?;
                file.seek(SeekFrom::Start(offset))?;
                file.read_exact(&mut sequence)?;
            }
            Ok(Some(sequence))
        } else {
            Ok(None)
        }
    }
}

#[cfg(test)]
mod tests;
