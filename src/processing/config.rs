//! Processing configuration and stable input-mode/search contracts.

use anyhow::Result;
use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::{
    atomic::{AtomicU64, AtomicUsize},
    Arc,
};

use crate::gc_content::GCParams;
use crate::processing_phage_packaging::PhageTerminiConfig;
use crate::types::SequencingType;

/// Aggregation level for the processing pipeline.
///
/// - `Contig` (default): each contig is processed and filtered independently.
/// - `Mag`: contigs are grouped by MAG (one MAG per input file); filters and
///   some metrics are evaluated at MAG level. See `MagInput` + `mag_manifest`.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ViewMode {
    Contig,
    Mag,
}

impl ViewMode {
    pub fn from_str(s: &str) -> Self {
        match s.to_lowercase().as_str() {
            "mag" => ViewMode::Mag,
            _ => ViewMode::Contig,
        }
    }

    pub fn as_str(&self) -> &'static str {
        match self {
            ViewMode::Contig => "contig",
            ViewMode::Mag => "mag",
        }
    }
}

/// One entry in the MAG manifest: a MAG name plus the per-MAG files that define
/// its contigs. Empty `gb_path` / `asm_path` means that side is absent for this
/// MAG (e.g. a directory was supplied on only one of `-g` / `-a`).
#[derive(Clone, Debug)]
pub struct MagInput {
    pub name: String,
    pub gb_path: Option<PathBuf>,
    pub asm_path: Option<PathBuf>,
}

/// Contig→MAG membership mapping, built once per run from mag_contig_map + DB IDs.
/// Maps contig_name → (mag_name, mag_id, offset_in_mag, mag_length).
pub type MagMemberLookup = HashMap<String, (String, i64, u32, u32)>;

/// Shared nucleotide search parameters for reference and candidate scopes.
pub(crate) const BLAST_ARGS: &[&str] = &[
    "-task",
    "megablast",
    "-word_size",
    "28",
    "-dust",
    "20 64 1",
    "-strand",
    "both",
    "-evalue",
    "1e-10",
    "-num_threads",
    "1",
];
pub(crate) const BLAST_PARAMETERS: &str =
    "v2;task=megablast;word_size=28;dust=20 64 1;strand=both;evalue=1e-10;threads=1";
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BlastMode {
    None,
    Termini,
    Contig,
    Mag,
    All,
}
impl BlastMode {
    pub fn parse(value: &str) -> Result<Self> {
        match value {
            "none" => Ok(Self::None),
            "termini" => Ok(Self::Termini),
            "contig" => Ok(Self::Contig),
            "mag" => Ok(Self::Mag),
            "all" => Ok(Self::All),
            _ => anyhow::bail!("blast must be none, termini, contig, mag, or all"),
        }
    }
    pub fn reference_search(self) -> bool {
        matches!(self, Self::All | Self::Mag | Self::Contig)
    }
    pub fn as_str(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::Termini => "termini",
            Self::Contig => "contig",
            Self::Mag => "mag",
            Self::All => "all",
        }
    }
}

/// Configuration for processing.
#[derive(Clone)]
pub struct ProcessConfig {
    pub threads: usize,
    pub min_aligned_fraction: f64,
    pub min_coverage_depth: f64,
    pub bar_ratio: f64,
    /// Sequencing type: if None, auto-detect per sample; if Some, use for all samples
    pub sequencing_type: Option<SequencingType>,
    /// Phage termini detection configuration
    pub phagetermini_config: PhageTerminiConfig,
    /// GC content and GC skew parameters
    pub gc_params: GCParams,
    /// Adaptive smoothing percentage for dense features (0.0 = disabled).
    /// Consecutive positions within this % of the run value are collapsed.
    pub variation_percentage: f64,
    /// Minimum absolute event count for a sparse feature position to be kept.
    /// Applied in addition to bar_ratio filtering: position kept only if
    /// `value >= coverage × bar_ratio AND value >= min_occurrences`.
    /// Default: 2.
    pub min_occurrences: u32,
    /// When true, record per-sample phase timings and write a timing log
    /// alongside the output database. Hidden CLI flag (--diagnose).
    pub enable_timing: bool,
    /// When true, run BLAST-based repeat detection (autoblast in contig mode,
    /// per-MAG blast in MAG mode). Off by default.
    pub blast: BlastMode,
    pub sample_name: String,
    pub primary_reads_seen: Arc<AtomicU64>,
    /// Shared on-demand terminal evidence, initialized by run_all_samples.
    pub terminal_repeats: Option<Arc<crate::terminal_repeats::TerminalRepeatSearch>>,
    /// Aggregation level. `Contig` is the historical default.
    pub view_mode: ViewMode,
    /// Per-MAG input manifest. Empty in contig mode; one entry per MAG in MAG
    /// mode. The Rust side treats this as the authoritative source of MAG
    /// membership; `genbank_path` / `assembly_path` remain the original user
    /// inputs (which may be directory strings in MAG mode).
    pub mag_manifest: Vec<MagInput>,
    /// Counter for (Contig, Sample) pairs dropped by the per-contig AF or coverage
    /// thresholds in contig mode. Incremented inside `process_sample` workers;
    /// a summary is printed at the end of `run_all_samples`.
    #[doc(hidden)]
    pub contig_drops_counter: Arc<AtomicUsize>,
}

impl ProcessConfig {
    /// Parse sequencing type string into SequencingType enum.
    /// If empty or invalid, falls back to auto-detection from BAM file.
    pub fn parse_sequencing_type(seq_type_str: &str) -> Option<SequencingType> {
        match seq_type_str.to_lowercase().as_str() {
            "long" => Some(SequencingType::Long),
            "paired-short" => Some(SequencingType::ShortPaired),
            "single-short" => Some(SequencingType::ShortSingle),
            _ => None,
        }
    }
}

#[cfg(test)]
pub(super) fn test_config() -> ProcessConfig {
    ProcessConfig {
        threads: 2,
        min_aligned_fraction: 0.0,
        min_coverage_depth: 0.0,
        bar_ratio: 0.0,
        sequencing_type: None,
        phagetermini_config: Default::default(),
        gc_params: Default::default(),
        variation_percentage: 0.0,
        min_occurrences: 2,
        enable_timing: false,
        blast: BlastMode::None,
        sample_name: String::new(),
        terminal_repeats: None,
        view_mode: ViewMode::Contig,
        mag_manifest: Vec::new(),
        primary_reads_seen: std::sync::Arc::new(std::sync::atomic::AtomicU64::new(0)),
        contig_drops_counter: std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0)),
    }
}
