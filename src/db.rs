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
