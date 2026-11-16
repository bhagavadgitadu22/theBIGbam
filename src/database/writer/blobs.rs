//! Timed sample feature BLOB and chunk writes.

use anyhow::{Context, Result};
use duckdb::{params, Appender, Connection};

use super::DbWriter;
use crate::blob::EncodedBlob;
use crate::database::reporting::{elapsed_ns, timed_start, BlobSize, SampleWriteTimings};
use crate::types::feature_name_to_id;
use std::collections::BTreeMap;

impl DbWriter {
    /// Write feature BLOBs to the Feature_blob table.
    ///
    /// Each tuple is (feature_name, contig_id, encoded_blob).
    /// Feature names are mapped to feature_ids via VARIABLES index.
    pub fn write_feature_blobs(
        &self,
        conn: &Connection,
        sample_id: i64,
        blobs: &[(String, i64, crate::blob::EncodedBlob)],
    ) -> Result<()> {
        self.write_feature_blobs_timed(
            conn,
            sample_id,
            blobs,
            false,
            &mut SampleWriteTimings::default(),
        )
    }

    pub(super) fn write_feature_blobs_timed(
        &self,
        conn: &Connection,
        sample_id: i64,
        blobs: &[(String, i64, EncodedBlob)],
        enable_timing: bool,
        timings: &mut SampleWriteTimings,
    ) -> Result<()> {
        if blobs.is_empty() {
            return Ok(());
        }
        let start = timed_start(enable_timing);
        let mut batch = FeatureBlobBatch::new(conn, sample_id, enable_timing, timings)?;
        for (feature_name, contig_id, encoded) in blobs {
            batch.append(feature_name, *contig_id, encoded)?;
        }
        batch.timings.blob_append_ns = elapsed_ns(start);
        batch.flush()?;
        if enable_timing {
            self.record_blob_sizes("Feature_blob", std::mem::take(&mut batch.sizes))?;
            self.flush_size_report(false)?;
        }
        Ok(())
    }
}

// Chunk appender drops first, as in the original reverse-creation order.
struct FeatureBlobBatch<'conn, 'timing> {
    chunks: Appender<'conn>,
    zoom: Appender<'conn>,
    sizes: BTreeMap<String, BlobSize>,
    sample_id: i64,
    enable_timing: bool,
    timings: &'timing mut SampleWriteTimings,
}

impl<'conn, 'timing> FeatureBlobBatch<'conn, 'timing> {
    fn new(
        conn: &'conn Connection,
        sample_id: i64,
        enable_timing: bool,
        timings: &'timing mut SampleWriteTimings,
    ) -> Result<Self> {
        let zoom = conn
            .appender("Feature_blob")
            .context("Failed to create Feature_blob appender")?;
        let chunks = conn
            .appender("Feature_blob_chunk")
            .context("Failed to create Feature_blob_chunk appender")?;
        Ok(Self {
            chunks,
            zoom,
            sizes: BTreeMap::new(),
            sample_id,
            enable_timing,
            timings,
        })
    }

    fn append(&mut self, feature_name: &str, contig_id: i64, encoded: &EncodedBlob) -> Result<()> {
        encoded.ensure_valid()?;
        if encoded.zoom.is_empty() {
            return Ok(());
        }
        if let Some(fid) = feature_name_to_id(feature_name) {
            if self.enable_timing {
                self.record_counts(feature_name, encoded);
            }
            self.zoom.append_row(params![
                contig_id,
                self.sample_id,
                fid as i32,
                encoded.zoom.as_slice()
            ])?;
            self.append_chunks(contig_id, fid, encoded)?;
        }
        Ok(())
    }

    fn record_counts(&mut self, feature_name: &str, encoded: &EncodedBlob) {
        if let Some(size) = self.sizes.get_mut(feature_name) {
            size.record(encoded);
        } else {
            let mut size = BlobSize::default();
            size.record(encoded);
            self.sizes.insert(feature_name.to_owned(), size);
        }
        self.timings.zoom_rows += 1;
        self.timings.zoom_bytes += encoded.zoom.len() as u64;
        self.timings.chunk_rows += encoded
            .chunks
            .iter()
            .filter(|c| encoded.should_store_chunk(c))
            .count() as u64;
        self.timings.chunk_bytes += encoded
            .chunks
            .iter()
            .filter(|c| encoded.should_store_chunk(c))
            .map(|c| c.len() as u64)
            .sum::<u64>();
    }

    fn append_chunks(&mut self, contig_id: i64, fid: i16, encoded: &EncodedBlob) -> Result<()> {
        for (chunk_idx, chunk_data) in encoded.chunks.iter().enumerate() {
            if !encoded.should_store_chunk(chunk_data) {
                continue;
            }
            self.chunks.append_row(params![
                contig_id,
                self.sample_id,
                fid as i32,
                chunk_idx as i16,
                chunk_data.as_slice()
            ])?;
        }
        Ok(())
    }

    fn flush(&mut self) -> Result<()> {
        let start = timed_start(self.enable_timing);
        self.zoom
            .flush()
            .context("Failed to flush Feature_blob appender")?;
        self.timings.zoom_flush_ns = elapsed_ns(start);
        let start = timed_start(self.enable_timing);
        self.chunks
            .flush()
            .context("Failed to flush Feature_blob_chunk appender")?;
        self.timings.chunk_flush_ns = elapsed_ns(start);
        Ok(())
    }
}
