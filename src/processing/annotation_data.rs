//! Load each requested range of CDS annotations once across all workers and samples.
use crate::features::{CdsIndex, CdsInterval};
use anyhow::{Context, Result};
use duckdb::{params, Connection};
use std::collections::HashMap;
use std::io::{BufWriter, Write};
use std::ops::Deref;
use std::path::Path;
use std::sync::{Arc, Mutex, OnceLock};

mod spill;

/// DNA is needed only when a mismatch can produce a codon annotation.
pub(super) fn needs_codon_annotations(
    arrays: &crate::features::FeatureArrays,
    threshold: f64,
) -> bool {
    arrays
        .mismatch_base_counts
        .iter()
        .zip(&arrays.primary_reads)
        .any(|(counts, &depth)| {
            let maximum = counts.iter().copied().max().unwrap_or(0);
            maximum > 0 && depth > 0 && !((maximum as f64 / depth as f64) < threshold)
        })
}

pub enum CdsHandle<'a> {
    Borrowed(&'a CdsIndex),
    Owned(Arc<CdsIndex>),
}
impl Deref for CdsHandle<'_> {
    type Target = CdsIndex;
    fn deref(&self) -> &CdsIndex {
        match self {
            Self::Borrowed(index) => index,
            Self::Owned(index) => index,
        }
    }
}
/// Existing in-memory callers and the calculation pipeline share the same interface.
pub trait CdsSource: Sync {
    fn lookup(&self, contig_id: i64) -> Option<CdsHandle<'_>>;
    fn check_error(&self) -> Result<()> {
        Ok(())
    }
}
impl CdsSource for HashMap<i64, CdsIndex> {
    fn lookup(&self, id: i64) -> Option<CdsHandle<'_>> {
        self.get(&id).map(CdsHandle::Borrowed)
    }
}

const BLOCK_SIZE: i64 = 256;
const MIB: u64 = 1024 * 1024;

enum Entry {
    Resident(CdsIndex),
    Spilled(spill::Location),
}

type Batch = Vec<(i64, Entry)>;

#[derive(Default, Clone, Copy)]
pub(super) struct CdsStats {
    pub blocks: usize,
    pub loads: u64,
    pub load_ns: u64,
    pub resident_bytes: u64,
    pub budget_bytes: u64,
    pub spill_bytes: u64,
}

struct Loader {
    connection: Connection,
    stats: CdsStats,
}

#[derive(Default)]
pub(super) struct DatabaseCdsSource {
    // Only the directory is eager. Even empty results are published once.
    blocks: HashMap<i64, OnceLock<Option<Batch>>>,
    loader: Option<Mutex<Loader>>,
    file: OnceLock<tempfile::NamedTempFile>,
    error: OnceLock<String>,
}

impl DatabaseCdsSource {
    pub fn from_connection(conn: Connection, enabled: bool) -> Result<Self> {
        if !enabled {
            return Ok(Self::default());
        }
        let exists: bool = conn.query_row(
            "SELECT EXISTS(SELECT 1 FROM information_schema.tables WHERE table_name='Annotation_sequence')",
            [], |r| r.get(0),
        )?;
        if !exists {
            return Ok(Self::default());
        }

        // Limit retained CDS payloads to 1/16 of remaining job memory (at most 16 GiB).
        // The block directory and one offset per spilled contig remain in memory.
        let total_mib = crate::db::detect_available_memory_gb().0 * 1024;
        let available_mib = total_mib.saturating_sub(super::diagnostics::get_rss_mb() as u64);
        let budget_bytes = (available_mib / 16).min(16 * 1024) * MIB;
        let blocks = conn
            .prepare(
                "SELECT DISTINCT ((Contig_id::BIGINT - 1) // ?) FROM Contig_annotation_core
                 WHERE \"Type\"='CDS' AND Contig_id IS NOT NULL",
            )?
            .query_map([BLOCK_SIZE], |r| Ok((r.get::<_, i64>(0)?, OnceLock::new())))?
            .collect::<duckdb::Result<HashMap<_, _>>>()?;
        let block_count = blocks.len();
        Ok(Self {
            blocks,
            loader: Some(Mutex::new(Loader {
                connection: conn,
                stats: CdsStats {
                    blocks: block_count,
                    budget_bytes,
                    ..Default::default()
                },
            })),
            ..Self::default()
        })
    }

    pub(super) fn diagnostics(&self) -> CdsStats {
        self.loader
            .as_ref()
            .map(|loader| loader.lock().unwrap().stats)
            .unwrap_or_default()
    }

    fn load(&self, block: i64) -> Option<Batch> {
        let mut loader = self.loader.as_ref()?.lock().unwrap();
        if self.error.get().is_some() {
            return None;
        }
        let start = std::time::Instant::now();
        let first = block * BLOCK_SIZE + 1;
        let result = self.read_batch(&mut loader, first);
        loader.stats.loads += 1;
        loader.stats.load_ns += start.elapsed().as_nanos() as u64;
        match result {
            Ok(batch) => Some(batch),
            Err(error) => {
                let _ = self.error.set(format!(
                    "Loading CDS batch starting at contig {first}: {error:#}"
                ));
                None
            }
        }
    }

    fn read_batch(&self, loader: &mut Loader, first: i64) -> Result<Batch> {
        let mut stmt = loader.connection.prepare_cached(
            "WITH candidates AS MATERIALIZED (
                SELECT Annotation_id, Contig_id, \"Start\", \"End\", Strand
                FROM Contig_annotation_core
                WHERE Contig_id BETWEEN ? AND ? AND \"Type\"='CDS'
             )
             SELECT ca.Contig_id, ca.\"Start\", ca.\"End\", ca.Strand, aseq.Nucleotide_sequence
             FROM candidates ca JOIN (
                SELECT Annotation_id, Nucleotide_sequence FROM Annotation_sequence
                WHERE Annotation_id BETWEEN (SELECT min(Annotation_id) FROM candidates)
                                        AND (SELECT max(Annotation_id) FROM candidates)
             ) aseq USING (Annotation_id)
             WHERE aseq.Nucleotide_sequence IS NOT NULL
             ORDER BY ca.Contig_id, ca.\"Start\", ca.Annotation_id",
        )?;
        let rows = stmt.query_map(params![first, first + BLOCK_SIZE - 1], |r| {
            Ok((
                r.get::<_, i64>(0)?,
                CdsInterval {
                    start: r.get(1)?,
                    end: r.get(2)?,
                    strand: r.get(3)?,
                    nucleotide_sequence: r.get(4)?,
                },
            ))
        })?;
        let mut rows = rows.peekable();
        let mut batch = Vec::new();
        let mut writer = None;
        let stats = &mut loader.stats;
        while let Some(row) = rows.next() {
            let (id, first_interval) = row?;
            let mut intervals = vec![first_interval];
            while matches!(rows.peek(), Some(Ok((next, _))) if *next == id) {
                intervals.push(rows.next().unwrap()?.1);
            }
            let bytes = (intervals.capacity() * std::mem::size_of::<CdsInterval>()
                + intervals
                    .iter()
                    .map(|i| i.nucleotide_sequence.capacity())
                    .sum::<usize>()) as u64;
            let entry = if stats.resident_bytes + bytes <= stats.budget_bytes {
                stats.resident_bytes += bytes;
                Entry::Resident(CdsIndex::from_sorted_intervals(intervals))
            } else {
                // The loader mutex serializes file creation and appends. Published
                // ranges are immutable, so readers never need that mutex.
                if self.file.get().is_none() {
                    let dir = loader
                        .connection
                        .path()
                        .and_then(Path::parent)
                        .filter(|p| !p.as_os_str().is_empty())
                        .unwrap_or(Path::new("."));
                    let file = tempfile::Builder::new()
                        .prefix(".thebigbam-cds-")
                        .tempfile_in(dir)
                        .context("Creating temporary CDS file beside the output database")?;
                    self.file.set(file).unwrap();
                }
                let out = writer
                    .get_or_insert_with(|| BufWriter::new(self.file.get().unwrap().as_file()));
                Entry::Spilled(spill::append(out, &mut stats.spill_bytes, &intervals)?)
            };
            batch.push((id, entry));
        }
        if let Some(mut writer) = writer {
            writer.flush().context("Flushing temporary CDS data")?;
        }
        Ok(batch)
    }
}

impl CdsSource for DatabaseCdsSource {
    fn lookup(&self, id: i64) -> Option<CdsHandle<'_>> {
        if self.error.get().is_some() {
            return None;
        }
        let block = id.checked_sub(1)? / BLOCK_SIZE;
        let batch = self
            .blocks
            .get(&block)?
            .get_or_init(|| self.load(block))
            .as_ref()?;
        let pos = batch.binary_search_by_key(&id, |(key, _)| *key).ok()?;
        match &batch[pos].1 {
            Entry::Resident(index) => Some(CdsHandle::Borrowed(index)),
            Entry::Spilled(location) => match location.read(self.file.get().unwrap()) {
                Ok(index) => Some(CdsHandle::Owned(Arc::new(index))),
                Err(error) => {
                    let _ = self.error.set(format!(
                        "Reading temporary CDS data for contig {id}: {error:#}"
                    ));
                    None
                }
            },
        }
    }

    fn check_error(&self) -> Result<()> {
        if let Some(error) = self.error.get() {
            anyhow::bail!("{error}");
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;
