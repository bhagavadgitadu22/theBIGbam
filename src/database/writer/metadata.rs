//! Calculation metadata and extension updates.

use anyhow::{Context, Result};
use chrono::Local;
use duckdb::params;

use super::DbWriter;

impl DbWriter {
    /// Write initial metadata rows into the Database_metadata table.
    pub fn write_metadata(
        &self,
        modules: &[String],
        min_aligned_fraction: f64,
        min_coverage_depth: f64,
        bar_ratio: f64,
        variation_percentage: f64,
        min_occurrences: u32,
        view_mode: &str,
        blast: bool,
    ) -> Result<()> {
        let conn = self
            .conn
            .lock()
            .map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))?;
        let now = Local::now().format("%Y-%m-%d %H:%M:%S").to_string();

        let version = tool_version();

        let modules_str = modules.join(",");

        let zoom_bins: String = crate::blob::ZOOM_BIN_SIZES
            .iter()
            .map(|b| b.to_string())
            .collect::<Vec<_>>()
            .join(",");
        let contig_zoom_bins: String = crate::blob::CONTIG_ZOOM_BIN_SIZES
            .iter()
            .map(|b| b.to_string())
            .collect::<Vec<_>>()
            .join(",");

        let rows: Vec<(&str, String)> = vec![
            ("Date_of_creation", now.clone()),
            ("Date_of_last_modification", now),
            ("Tool_version_used_for_creation", version.clone()),
            ("Tool_version_used_for_last_modification", version),
            ("Modules", modules_str),
            ("Min_aligned_fraction", min_aligned_fraction.to_string()),
            ("Min_coverage_depth", min_coverage_depth.to_string()),
            ("Coverage_percentage", bar_ratio.to_string()),
            ("Variation_percentage", variation_percentage.to_string()),
            ("Min_occurrences", min_occurrences.to_string()),
            ("View_mode", view_mode.to_string()),
            ("Blast_enabled", blast.to_string()),
            ("Chunk_size", crate::blob::CHUNK_SIZE.to_string()),
            ("Zoom_bin_sizes", zoom_bins),
            ("Contig_zoom_bin_sizes", contig_zoom_bins),
            (
                "GC_content_window_size",
                crate::gc_content::DEFAULT_GC_CONTENT_WINDOW_SIZE.to_string(),
            ),
            (
                "GC_skew_window_size",
                crate::gc_content::DEFAULT_GC_SKEW_WINDOW_SIZE.to_string(),
            ),
        ];

        for (key, value) in &rows {
            conn.execute(
                "INSERT INTO Database_metadata (Key, Value) VALUES (?, ?)",
                params![key, value],
            )
            .with_context(|| format!("Failed to insert metadata key '{}'", key))?;
        }

        Ok(())
    }

    /// Update modification-related metadata (for extend mode).
    pub fn update_metadata_modification(&self) -> Result<()> {
        let conn = self
            .conn
            .lock()
            .map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))?;
        let now = Local::now().format("%Y-%m-%d %H:%M:%S").to_string();

        let version = tool_version();

        conn.execute(
            "UPDATE Database_metadata SET Value = ? WHERE Key = 'Date_of_last_modification'",
            params![now],
        )
        .context("Failed to update Date_of_last_modification")?;

        conn.execute(
            "UPDATE Database_metadata SET Value = ? WHERE Key = 'Tool_version_used_for_last_modification'",
            params![version],
        )
        .context("Failed to update Tool_version_used_for_last_modification")?;

        Ok(())
    }

    pub fn write_compression_metadata(
        &self,
        min_aligned_fraction: f64,
        min_coverage_depth: f64,
        bar_ratio: f64,
        variation_percentage: f64,
        min_occurrences: u32,
    ) -> Result<()> {
        let conn = self.lock_conn()?;
        let keys = [
            ("Min_aligned_fraction", min_aligned_fraction.to_string()),
            ("Min_coverage_depth", min_coverage_depth.to_string()),
            ("Coverage_percentage", bar_ratio.to_string()),
            ("Variation_percentage", variation_percentage.to_string()),
            ("Min_occurrences", min_occurrences.to_string()),
        ];
        for (key, value) in &keys {
            let exists: bool = conn
                .query_row(
                    "SELECT COUNT(*) > 0 FROM Database_metadata WHERE Key = ?",
                    params![key],
                    |row| row.get(0),
                )
                .unwrap_or(false);
            if !exists {
                conn.execute(
                    "INSERT INTO Database_metadata (Key, Value) VALUES (?, ?)",
                    params![key, value],
                )?;
            }
        }
        Ok(())
    }
}

fn tool_version() -> String {
    let mut version = env!("CARGO_PKG_VERSION").to_string();
    if let Ok(output) = std::process::Command::new("git")
        .args(["rev-parse", "--short", "HEAD"])
        .output()
    {
        let hash = String::from_utf8_lossy(&output.stdout).trim().to_string();
        if !hash.is_empty() {
            version = format!("{}+{}", version, hash);
        }
    }

    version
}
