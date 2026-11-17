//! Compatibility paths for MAG lookup and raw coverage summaries.
//! Database queries live in `database::mag_lookup`; numerical work lives in
//! `processing_completeness::mag`. Existing public Rust names remain available.

pub use crate::database::mag_lookup::build_mag_member_lookup;
pub use crate::processing_completeness::compute_mag_coverage_stats_from_raw;
pub use crate::types::MagCoverageStats;
