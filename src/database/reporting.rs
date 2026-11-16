//! Write/finalization timings, encoded payload accounting, and size reports.

use anyhow::Result;
use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use crate::types::{ContigInfo, FeatureAnnotation};

/// Encoded payload totals, excluding DuckDB storage overhead.
#[derive(Default)]
pub(crate) struct BlobSize {
    zoom_rows: u64,
    chunk_rows: u64,
    zoom_bytes: u64,
    chunk_bytes: u64,
    skipped: u64,
}
impl BlobSize {
    pub(crate) fn record(&mut self, encoded: &crate::blob::EncodedBlob) {
        self.zoom_rows += 1;
        self.zoom_bytes += encoded.zoom.len() as u64;
        for chunk in &encoded.chunks {
            if encoded.should_store_chunk(chunk) {
                self.chunk_rows += 1;
                self.chunk_bytes += chunk.len() as u64;
            } else {
                self.skipped += 1;
            }
        }
    }
    fn add(&mut self, other: &Self) {
        self.zoom_rows += other.zoom_rows;
        self.chunk_rows += other.chunk_rows;
        self.zoom_bytes += other.zoom_bytes;
        self.chunk_bytes += other.chunk_bytes;
        self.skipped += other.skipped;
    }
}
pub(crate) struct CalculationSizeReport {
    database: std::path::PathBuf,
    blobs: BTreeMap<(String, String), BlobSize>,
    imports: BTreeMap<String, (u64, u64)>,
}
impl CalculationSizeReport {
    pub(crate) fn new(database: &Path) -> Self {
        Self {
            database: database.to_path_buf(),
            blobs: BTreeMap::new(),
            imports: BTreeMap::new(),
        }
    }

    pub(crate) fn record_blobs(&mut self, table: &str, sizes: BTreeMap<String, BlobSize>) {
        for (feature, size) in sizes {
            self.blobs
                .entry((table.to_owned(), feature))
                .or_default()
                .add(&size);
        }
    }

    pub(crate) fn record_imports(
        &mut self,
        contigs: &[ContigInfo],
        annotations: &[FeatureAnnotation],
        qualifiers: &[(i64, HashMap<String, String>)],
    ) {
        self.record_contigs(contigs);
        self.record_annotations(annotations);
        let (rows, bytes) = qualifier_totals(qualifiers.iter().flat_map(|(_, q)| q.iter()));
        self.add_import("Contig_qualifier", rows, bytes);
    }

    fn add_import(&mut self, table: &str, rows: u64, bytes: u64) {
        let entry = self.imports.entry(table.to_owned()).or_default();
        entry.0 += rows;
        entry.1 += bytes;
    }

    fn record_contigs(&mut self, contigs: &[ContigInfo]) {
        self.add_import("Contig", contigs.len() as u64, 0);
        self.add_import(
            "Contig_sequence",
            contigs.iter().filter(|c| c.sequence.is_some()).count() as u64,
            contigs
                .iter()
                .filter_map(|c| c.sequence.as_ref())
                .map(|s| s.len() as u64)
                .sum(),
        );
    }

    fn record_annotations(&mut self, annotations: &[FeatureAnnotation]) {
        self.add_import("Contig_annotation_core", annotations.len() as u64, 0);
        self.add_import(
            "Annotation_sequence",
            annotations.len() as u64,
            annotations
                .iter()
                .map(|a| {
                    a.nucleotide_sequence.as_ref().map_or(0, |s| s.len() as u64)
                        + a.protein_sequence.as_ref().map_or(0, |s| s.len() as u64)
                })
                .sum(),
        );
        self.add_import(
            "Annotation_segments",
            annotations.iter().map(|a| a.segments.len() as u64).sum(),
            0,
        );
        let qualifiers = annotations
            .iter()
            .flat_map(|a| a.qualifiers.iter())
            .filter(|(key, _)| key.as_str() != "translation");
        let (rows, bytes) = qualifier_totals(qualifiers);
        self.add_import("Annotation_qualifier", rows, bytes);
    }

    pub(crate) fn write(&self, complete: bool) -> Result<()> {
        use std::io::Write;
        let mut path = self.database.as_os_str().to_os_string();
        path.push(".size.tsv");
        let path = std::path::PathBuf::from(path);
        let mut temporary = path.as_os_str().to_os_string();
        temporary.push(".tmp");
        let mut f = std::io::BufWriter::new(std::fs::File::create(&temporary)?);
        self.write_header(&mut f, complete)?;
        self.write_blob_rows(&mut f)?;
        self.write_import_rows(&mut f)?;
        f.flush()?;
        drop(f);
        std::fs::rename(temporary, path)?;
        Ok(())
    }
}

impl CalculationSizeReport {
    fn write_header(&self, f: &mut impl std::io::Write, complete: bool) -> Result<()> {
        writeln!(
            f,
            "# scope=current calculation only; existing rows in extended databases excluded"
        )?;
        writeln!(
            f,
            "# status={}",
            if complete { "complete" } else { "in_progress" }
        )?;
        writeln!(
            f,
            "# database_file_bytes={}",
            std::fs::metadata(&self.database)
                .map(|m| m.len())
                .unwrap_or(0)
        )?;
        let mut wal = self.database.as_os_str().to_os_string();
        wal.push(".wal");
        writeln!(
            f,
            "# wal_file_bytes={}",
            std::fs::metadata(wal).map(|m| m.len()).unwrap_or(0)
        )?;
        writeln!(f, "# blob bytes are encoded payload, not physical table/index sizes; import bytes count sequence/qualifier text only")?;
        writeln!(f, "table\tfeature\tzoom_rows\tchunk_rows\tzoom_payload_bytes\tchunk_payload_bytes\tmean_zoom_bytes\tmean_chunk_bytes\tempty_sparse_chunks_skipped\timport_rows\timport_text_bytes")?;
        Ok(())
    }

    fn write_blob_rows(&self, f: &mut impl std::io::Write) -> Result<()> {
        for ((table, feature), b) in &self.blobs {
            writeln!(
                f,
                "{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{}\t0\t0",
                table,
                feature,
                b.zoom_rows,
                b.chunk_rows,
                b.zoom_bytes,
                b.chunk_bytes,
                b.zoom_bytes as f64 / b.zoom_rows.max(1) as f64,
                b.chunk_bytes as f64 / b.chunk_rows.max(1) as f64,
                b.skipped
            )?;
        }
        Ok(())
    }

    fn write_import_rows(&self, f: &mut impl std::io::Write) -> Result<()> {
        for (table, (rows, bytes)) in &self.imports {
            writeln!(f, "{}\t-\t0\t0\t0\t0\t0\t0\t0\t{}\t{}", table, rows, bytes)?;
        }
        Ok(())
    }
}

fn qualifier_totals<'a>(qualifiers: impl Iterator<Item = (&'a String, &'a String)>) -> (u64, u64) {
    qualifiers.fold((0, 0), |(rows, bytes), (key, value)| {
        (rows + 1, bytes + (key.len() + value.len()) as u64)
    })
}

/// Wall times and actual encoded payload written by a sample. Collected only
/// with --diagnose; blob bytes exclude DuckDB/WAL overhead and disk compression.
#[derive(Default, Clone)]
pub struct SampleWriteTimings {
    pub coverage_ns: u64,
    pub metrics_ns: u64,
    pub checkpoint_ns: u64,
    pub blob_append_ns: u64,
    pub zoom_flush_ns: u64,
    pub chunk_flush_ns: u64,
    pub zoom_rows: u64,
    pub chunk_rows: u64,
    pub zoom_bytes: u64,
    pub chunk_bytes: u64,
}

impl SampleWriteTimings {
    pub(crate) fn add(&mut self, other: &Self) {
        self.coverage_ns += other.coverage_ns;
        self.metrics_ns += other.metrics_ns;
        self.checkpoint_ns += other.checkpoint_ns;
        self.blob_append_ns += other.blob_append_ns;
        self.zoom_flush_ns += other.zoom_flush_ns;
        self.chunk_flush_ns += other.chunk_flush_ns;
        self.zoom_rows += other.zoom_rows;
        self.chunk_rows += other.chunk_rows;
        self.zoom_bytes += other.zoom_bytes;
        self.chunk_bytes += other.chunk_bytes;
    }
}

pub(crate) fn timed_start(enabled: bool) -> Option<std::time::Instant> {
    enabled.then(std::time::Instant::now)
}
pub(crate) fn elapsed_ns(start: Option<std::time::Instant>) -> u64 {
    start.map(|t| t.elapsed().as_nanos() as u64).unwrap_or(0)
}

pub struct FinalizeTimings {
    pub create_views_secs: f64,
    pub cleanup_vars_secs: f64,
    pub drop_empty_secs: f64,
    pub update_counts_secs: f64,
    pub checkpoint_secs: f64,
    /// Contigs with Number_of_samples = 0 after finalize (contig mode only).
    pub zero_coverage_contigs: u64,
    /// MAGs with Number_of_samples = 0 after finalize (MAG mode only).
    pub zero_coverage_mags: u64,
}
