//! Feature storage, read accumulation, and annotation/codon calculations.
//!
//! `storage` owns arrays and worker-local recycling; `reads` dispatches updates
//! and its `cigar` child walks aligned blocks/MD events. `codons` owns CDS lookup
//! and post-processing changes. Public names are re-exported here for callers.

mod codons;
mod config;
mod reads;
mod storage;

pub(crate) use codons::translate_codon;
pub use codons::{compute_codon_changes_from_summaries, CdsIndex, CdsInterval};
pub use config::ModuleFlags;
pub use reads::{process_read, ReadContext};
pub use storage::FeatureArrays;
pub(crate) use storage::{recycle_feature_arrays, take_feature_arrays};
