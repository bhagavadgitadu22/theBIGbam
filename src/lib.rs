//! theBIGbam Rust Library
//!
//! This module provides both a Rust library and Python bindings (via PyO3).
//!
//! ## Python Usage
//!
//! ```python
//! import thebigbam_rs as mgfv
//!
//! # Process all BAM files in parallel (main API)
//! result = mgfv.process_all_samples(
//!     genbank_path="annotation.gbk",
//!     bam_files=["/path/to/sample.bam"],
//!     output_db="/path/to/output.db",
//!     modules=["Coverage", "Misalignment", "Long-reads", "Paired-reads", "Phage termini"],
//!     threads=8,
//! )
//! # result = {"samples_processed": 10, "samples_failed": 0, "total_time": 123.4}
//! ```

mod annotation_import;
mod reference_sequences;
#[cfg(any(feature = "python", test))]
mod rarefaction;
#[cfg(any(feature = "python", test))]
mod export;
#[cfg(feature = "python")]
mod cds;
pub mod bam_reader;
pub mod blob;
pub mod cigar;
pub mod circular;
pub mod compress;
mod database;
pub mod db;
pub mod features;
pub mod gc_content;
pub mod mag_blob;
pub mod parser;
pub mod processing;
pub mod terminal_repeats;
pub mod processing_completeness;
pub mod processing_phage_packaging;
pub mod types;

// Re-export main types for library users
pub use bam_reader::{detect_sequencing_type, process_contig_streaming};
pub use cigar::{CigarOp, MdTag};
pub use circular::{increment_circular, increment_range};
pub use compress::compress_signal_with_reference;
pub use features::{process_read, FeatureArrays, ModuleFlags};
pub use parser::{parse_annotations, parse_fasta, parse_genbank, parse_gff3};
pub use processing::{run_all_samples, ProcessConfig};
pub use processing_phage_packaging::PhageTerminiConfig;
pub use types::{
    mean_std, ContigInfo, PlotType, PresenceData, SequencingType,
    ASSEMBLYCHECK_FEATURES, PHAGETERMINI_FEATURES, VARIABLES,
};

// ============================================================================
// PyO3 Python Bindings
// ============================================================================

#[cfg(feature = "python")]
mod python;
