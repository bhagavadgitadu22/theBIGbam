//! GC content/skew signals and staged contig summary updates.

use anyhow::{Context, Result};
use duckdb::{params, Appender, Connection};
use std::collections::BTreeMap;

use super::DbWriter;
use crate::blob::{encode_contig_dense_blob, EncodedBlob};
use crate::database::reporting::BlobSize;
use crate::gc_content::{
    GCSkewStats, GCStats, DEFAULT_GC_CONTENT_WINDOW_SIZE, DEFAULT_GC_SKEW_WINDOW_SIZE,
};
use crate::types::feature_name_to_id;

#[cfg(test)]
mod tests;

/// GC content data for a contig.
/// Contains per-window GC content and GC skew values with statistics.
#[derive(Clone, Debug)]
pub struct GCContentData {
    pub contig_name: String,
    pub gc_values: Vec<u8>,    // raw GC percentages, one per window
    pub skew_values: Vec<i16>, // raw GC skew × 100, one per window
    pub stats: GCStats,
    pub skew_stats: GCSkewStats,
}

impl DbWriter {
    /// Store GC percentages at the configured GC-content window size.
    pub fn write_gc_content(&self, gc_data: &[GCContentData]) -> Result<()> {
        self.write_gc_signal(gc_data, GcSignal::Content)
    }

    /// Store signed GC skew values at the configured skew window size.
    pub fn write_gc_skew(&self, gc_data: &[GCContentData]) -> Result<()> {
        self.write_gc_signal(gc_data, GcSignal::Skew)
    }

    fn write_gc_signal(&self, gc_data: &[GCContentData], signal: GcSignal) -> Result<()> {
        let reporting = self
            .size_report
            .lock()
            .map_err(|e| anyhow::anyhow!("{e}"))?
            .is_some();
        if gc_data.is_empty() {
            return Ok(());
        }
        let conn = self
            .conn
            .lock()
            .map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))?;
        let mut writer = GcBlobWriter::new(&conn, signal, reporting)?;
        for data in gc_data {
            if let Some(&contig_id) = self.contig_name_to_id.get(&data.contig_name) {
                writer.append(contig_id, data)?;
            }
        }
        writer.flush()?;
        if reporting {
            self.record_blob_sizes("Contig_blob", std::mem::take(&mut writer.sizes))?;
            self.flush_size_report(false)?;
        }
        Ok(())
    }

    /// Update Contig table with GC statistics (average, sd) and GC skew stats.
    /// Called after computing GC content and GC skew for all contigs.
    pub fn update_contig_gc_stats(&self, gc_data: &[GCContentData]) -> Result<()> {
        self.stage_contig_gc_stats(gc_data)?;
        self.flush_contig_gc_stats()
    }

    pub(crate) fn stage_contig_gc_stats(&self, gc_data: &[GCContentData]) -> Result<()> {
        let conn = self
            .conn
            .lock()
            .map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))?;

        let s_gc = crate::types::get_column_scale("Contig", "GC_mean") as f32;
        let s_sd = crate::types::get_column_scale("Contig", "GC_sd") as f32;
        let s_amp = crate::types::get_column_scale("Contig", "GC_skew_amplitude") as f32;
        let s_pos =
            crate::types::get_column_scale("Contig", "Positive_GC_skew_windows_percentage") as f32;

        conn.execute(
            "CREATE TEMPORARY TABLE IF NOT EXISTS tmp_gc (
                contig_id BIGINT, gc_mean INTEGER, gc_sd INTEGER, skew_amp INTEGER, pos_pct INTEGER
            )",
            [],
        )
        .context("Failed to create tmp_gc table")?;

        let mut app = conn
            .appender("tmp_gc")
            .context("Failed to create tmp_gc appender")?;
        for data in gc_data {
            app.append_row(params![
                self.contig_name_to_id.get(&data.contig_name).copied(),
                (data.stats.average * s_gc).round() as i32,
                (data.stats.sd * s_sd).round() as i32,
                (data.skew_stats.amplitude * s_amp).round() as i32,
                (data.skew_stats.percent_positive * s_pos).round() as i32,
            ])?;
        }
        app.flush().context("Failed to flush tmp_gc appender")?;

        Ok(())
    }

    pub(crate) fn flush_contig_gc_stats(&self) -> Result<()> {
        let conn = self.lock_conn()?;
        conn.execute(
            "UPDATE Contig SET
                GC_mean = t.gc_mean,
                GC_sd = t.gc_sd,
                GC_skew_amplitude = t.skew_amp,
                Positive_GC_skew_windows_percentage = t.pos_pct
            FROM tmp_gc t WHERE Contig.Contig_id = t.contig_id",
            [],
        )
        .context("Failed to bulk-update Contig GC stats")?;

        conn.execute("DROP TABLE tmp_gc", [])
            .context("Failed to clear tmp_gc")?;

        Ok(())
    }
}

#[derive(Clone, Copy)]
enum GcSignal {
    Content,
    Skew,
}

impl GcSignal {
    fn name(self) -> &'static str {
        match self {
            Self::Content => "gc_content",
            Self::Skew => "gc_skew",
        }
    }

    fn window_size(self) -> u32 {
        match self {
            Self::Content => DEFAULT_GC_CONTENT_WINDOW_SIZE as u32,
            Self::Skew => DEFAULT_GC_SKEW_WINDOW_SIZE as u32,
        }
    }

    fn feature_id(self) -> Result<i16> {
        let error = match self {
            Self::Content => "Missing VARIABLES entry: gc_content",
            Self::Skew => "Missing VARIABLES entry: gc_skew",
        };
        feature_name_to_id(self.name()).ok_or_else(|| anyhow::anyhow!(error))
    }

    fn encode(self, data: &GCContentData) -> Option<EncodedBlob> {
        let values: Vec<i32> = match self {
            Self::Content => data.gc_values.iter().map(|&v| v as i32).collect(),
            Self::Skew => data.skew_values.iter().map(|&v| v as i32).collect(),
        };
        if values.is_empty() {
            return None;
        }
        let name = self.name();
        let window_size = self.window_size();
        let contig_length = (values.len() as u32) * window_size;
        debug_assert_eq!(
            crate::types::get_encoding(name),
            crate::types::Encoding::Dense
        );
        Some(encode_contig_dense_blob(
            &values,
            crate::types::get_value_scale(name),
            contig_length,
            window_size,
        ))
    }
}

// Drop chunk appender first, matching the original reverse-creation order.
struct GcBlobWriter<'conn> {
    chunks: Appender<'conn>,
    zoom: Appender<'conn>,
    signal: GcSignal,
    feature_id: i16,
    reporting: bool,
    sizes: BTreeMap<String, BlobSize>,
}

impl<'conn> GcBlobWriter<'conn> {
    fn new(conn: &'conn Connection, signal: GcSignal, reporting: bool) -> Result<Self> {
        let zoom = conn
            .appender("Contig_blob")
            .context("Failed to create Contig_blob appender")?;
        let chunks = conn
            .appender("Contig_blob_chunk")
            .context("Failed to create Contig_blob_chunk appender")?;
        let feature_id = signal.feature_id()?;
        Ok(Self {
            chunks,
            zoom,
            signal,
            feature_id,
            reporting,
            sizes: BTreeMap::new(),
        })
    }

    fn append(&mut self, contig_id: i64, data: &GCContentData) -> Result<()> {
        let Some(encoded) = self.signal.encode(data) else {
            return Ok(());
        };
        self.zoom.append_row(params![contig_id, self.feature_id, {
            encoded.ensure_valid()?;
            encoded.zoom.as_slice()
        }])?;
        if self.reporting {
            self.sizes
                .entry(self.signal.name().to_owned())
                .or_default()
                .record(&encoded);
        }
        for (chunk_idx, chunk_data) in encoded.chunks.iter().enumerate() {
            if !encoded.should_store_chunk(chunk_data) {
                continue;
            }
            self.chunks.append_row(params![
                contig_id,
                self.feature_id,
                chunk_idx as i16,
                chunk_data.as_slice()
            ])?;
        }
        Ok(())
    }

    fn flush(&mut self) -> Result<()> {
        self.zoom
            .flush()
            .context("Failed to flush Contig_blob appender")?;
        self.chunks
            .flush()
            .context("Failed to flush Contig_blob_chunk appender")?;
        Ok(())
    }
}
