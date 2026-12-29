//! Public database API. See database::writer for lifecycle and domain writers.
//!
//! Explicit exports preserve existing Rust/Python integration paths while the
//! implementation is organized under src/database/.

pub use crate::types::{
    MicrodiversityData, MisassemblyData, SideMisassemblyData, TopologyData,
};
pub use crate::database::reporting::{FinalizeTimings, SampleWriteTimings};
pub use crate::database::writer::{parse_autoblast_file, DbWriter};
pub use crate::types::{GCContentData, RepeatsData};

pub(crate) use crate::database::configuration::{
    configure_for_bulk_writes, detect_available_memory_gb, duckdb_memory_budget,
};

/// Compare complete fixture tables without requiring DuckDB's JSON extension.
/// Sorting all columns preserves duplicates and compares BLOBs as raw bytes.
#[cfg(test)]
pub(crate) fn table_rows(writer: &DbWriter, table: &str) -> Vec<Vec<duckdb::types::Value>> {
    let conn = writer.lock_conn().unwrap();
    let mut stmt = conn
        .prepare(&format!("SELECT * FROM {table} ORDER BY ALL"))
        .unwrap();
    stmt.query_map([], |row| {
        (0..row.as_ref().column_count())
            .map(|i| row.get::<_, duckdb::types::Value>(i))
            .collect::<duckdb::Result<Vec<_>>>()
    })
    .unwrap()
    .collect::<duckdb::Result<_>>()
    .unwrap()
}
