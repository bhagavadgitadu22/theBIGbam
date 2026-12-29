//! DuckDB diagnostics and fatal sample errors shared by both schedulers.
use super::diagnostics::get_rss_and_peak_mb;
use crate::db::DbWriter;
use anyhow::{Error, Result};
use std::fs::File;
use std::io::Write;
use std::sync::{Arc, OnceLock};

/// The first producer or writer to hit OOM stops new work. Only the writer
/// touches the sample state and timing file.
pub(super) type FatalSample = Arc<OnceLock<(String, String)>>;

pub(super) fn is_oom(error: &Error) -> bool {
    // duckdb-rs uses a generic SQL error code. CDS and terminal workers can
    // also return the original DuckDB message through a string error.
    error.chain().any(|cause| {
        let text = cause.to_string().to_ascii_lowercase();
        text.contains("out of memory error")
            || text.contains("failed to pin block of size")
            || text.contains("could not allocate block of size")
            || (cause.is::<duckdb::Error>() && text.contains("out of memory"))
    })
}

fn snapshot(writer: &DbWriter) -> Result<String> {
    let conn = writer.lock_conn()?;
    let mut stmt = conn.prepare(
        "SELECT tag, memory_usage_bytes, temporary_storage_bytes,
                current_setting('memory_limit') FROM duckdb_memory()",
    )?;
    let mut rows = stmt.query([])?;
    let mut memory = 0i64;
    let mut disk = 0i64;
    let mut limit = String::new();
    let mut tags = Vec::new();
    const MIB: f64 = 1048576.0;
    while let Some(row) = rows.next()? {
        let tag: String = row.get(0)?;
        let used: i64 = row.get(1)?;
        let spilled: i64 = row.get(2)?;
        if limit.is_empty() {
            limit = row.get(3)?;
        }
        memory += used;
        disk += spilled;
        if used != 0 || spilled != 0 || matches!(tag.as_str(), "ART_INDEX" | "BASE_TABLE") {
            tags.push(format!("{tag}={:.2}", used as f64 / MIB));
        }
    }
    Ok(format!(
        "{:.2} MiB tracked, limit {limit}, {:.2} MiB temporary storage, tags in MiB [{}]",
        memory as f64 / MIB,
        disk as f64 / MIB,
        tags.join(", ")
    ))
}

pub(super) fn log(writer: &DbWriter, label: &str, file: &mut Option<File>) {
    if let Some(file) = file {
        let summary = snapshot(writer).unwrap_or_else(|e| format!("unavailable ({e:#})"));
        let _ = writeln!(file, "  DuckDB memory [{label}] {summary}");
        let _ = file.flush();
    }
}

pub(super) fn abort(
    writer: &DbWriter,
    sample: &str,
    cause: &str,
    file: &mut Option<File>,
) -> Error {
    // Under pressure even the state update or diagnostic query can fail.
    // Keep the original operation and DuckDB error in every case.
    let state = writer
        .mark_sample_failed(sample, cause)
        .err()
        .map(|e| format!("\nCould not update sample status ({e:#})."))
        .unwrap_or_default();
    let (rss, peak) = get_rss_and_peak_mb();
    let summary = snapshot(writer).unwrap_or_else(|e| format!("unavailable ({e:#})"));
    let message = format!(
        "DuckDB ran out of memory during sample '{sample}'. Stopping before finalization.\n\
         {cause}{state}\nDuckDB memory [{sample}] {summary}\n\
         Process RSS {rss:.0} MiB, peak {peak:.0} MiB.\n\
         Keep the database and its WAL. Check the job allocation and THEBIGBAM_DUCKDB_MEMORY_GB. \
         Retry with calculate --extend using only incomplete and unstarted BAMs. \
         Completed samples are preserved. Partial rows are cleared on retry."
    );
    if let Some(file) = file {
        let _ = writeln!(file, "{message}");
        let _ = file.flush();
    }
    anyhow::anyhow!(message)
}
