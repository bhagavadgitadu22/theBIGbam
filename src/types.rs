//! Type definitions for theBIGbam Rust Calculator.
//!
//! This module contains all the struct and enum definitions used throughout the application,
//! as well as the single source of truth for feature/variable configuration.
//!
//! # For Python developers new to Rust:
//!
//! ## Key Rust concepts used here:
//!
//! - **`enum`**: Like Python's Enum class, but more powerful. Each variant can hold data.
//! - **`struct`**: Similar to a Python dataclass or namedtuple - a container for related fields.
//! - **`impl`**: Adds methods to a struct or enum (like defining methods inside a Python class).
//! - **`pub`**: Makes something public (accessible from other modules). Without it, it's private.
//! - **`&str`** vs **`String`**: `&str` is a borrowed reference to text (like a view), `String` owns the text.
//! - **`&'static str`**: A string that lives for the entire program (like string literals).
//! - **`Option<T>`**: Rust's way of handling "maybe there's a value" - like Python's `Optional[T]` or `None`.

use std::collections::HashMap;

// ============================================================================
// Sequencing Types
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct DropEmpty {
    pub references: bool,
    pub samples: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct FastqStats {
    pub reads: i64,
    pub bases: i64,
    pub pairs: i64,
}

/// Represents the type of sequencing technology detected from the BAM file.
///
/// This is determined by examining the first few reads:
/// - Long reads (>1000bp) → `Long` (e.g., PacBio, Nanopore)
/// - Paired-end short reads → `ShortPaired` (e.g., Illumina paired-end)
/// - Single-end short reads → `ShortSingle` (e.g., Illumina single-end)
///
/// # Python equivalent:
/// ```python
/// # Return values from find_sequencing_type_from_bam() in calculating_data.py:55-78
/// sequencing_type = "long"  # or "short_paired" or "short_single"
/// ```
///
/// # Rust concept - `#[derive(...)]`:
/// This automatically generates common functionality:
/// - `Clone`: Can create copies (like Python's copy.copy)
/// - `Copy`: Can be copied implicitly (only for small, simple types)
/// - `PartialEq, Eq`: Can compare with == and !=
/// - `Debug`: Can be printed with {:?} for debugging
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum SequencingType {
    /// Long-read sequencing (PacBio, Nanopore) - reads typically >1000bp
    Long,
    /// Paired-end short-read sequencing (Illumina) - two reads per fragment
    ShortPaired,
    /// Single-end short-read sequencing - one read per fragment
    ShortSingle,
}

/// # Rust concept - `impl` block:
/// This is where we add methods to our enum, similar to defining methods in a Python class.
/// In Python you'd write: `class SequencingType: def is_long(self): ...`
impl SequencingType {
    /// Check if this is a long-read sequencing type.
    ///
    /// Used to determine which features to calculate (e.g., read_lengths only for long reads).
    ///
    /// # Rust concept - `#[inline]`:
    /// Suggests to the compiler to insert this function's code directly where it's called,
    /// avoiding the overhead of a function call. Good for tiny functions called many times.
    ///
    /// # Rust concept - `matches!` macro:
    /// A concise way to check if a value matches a pattern. Equivalent to:
    /// ```rust
    /// use thebigbam_rs::SequencingType;
    /// let kind = SequencingType::Long;
    /// assert_eq!(kind.is_long(), matches!(kind, SequencingType::Long));
    /// assert!(!SequencingType::ShortPaired.is_long());
    /// ```
    #[inline]
    pub fn is_long(&self) -> bool {
        matches!(self, Self::Long)
    }

    /// Check if this is paired-end short-read sequencing.
    ///
    /// Used to determine which features to calculate (e.g., insert_sizes only for paired reads).
    #[inline]
    pub fn is_short_paired(&self) -> bool {
        matches!(self, Self::ShortPaired)
    }

    /// Convert to database-friendly string representation.
    #[inline]
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Long => "long",
            Self::ShortPaired => "paired-short",
            Self::ShortSingle => "single-short",
        }
    }
}

// ============================================================================
// Encoding Types
// ============================================================================

/// How a feature's per-position data is encoded in BLOBs.
///
/// - `Dense`: One value per position (or per window). Good for continuous signals
///   like coverage, GC content, MAPQ — every position has a meaningful value.
/// - `Sparse`: Only positions where events occur are stored. Good for discrete
///   events like clippings, insertions, read starts — most positions are zero.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Encoding {
    /// One value per position/window — continuous signals
    Dense,
    /// Only non-zero positions stored — discrete events
    Sparse,
}

impl Encoding {
    #[inline]
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Dense => "dense",
            Self::Sparse => "sparse",
        }
    }
}

// ============================================================================
// Value Scale
// ============================================================================

/// Scale factor applied to values before integer encoding in BLOBs.
///
/// Genomic features often have fractional values (e.g., relative to coverage).
/// Since BLOBs store integers, values are multiplied by a scale factor before
/// encoding and divided back when decoding.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ValueScale {
    /// Raw integer values (no scaling) — e.g., coverage counts
    Raw = 0,
    /// Values multiplied by 100 — e.g., MAPQ (fractional quality scores)
    Times100 = 1,
    /// Values multiplied by 1000 — e.g., coverage-relative ratios
    Times1000 = 2,
    /// Values multiplied by 10 — e.g., insert sizes, read lengths
    Times10 = 3,
}

impl ValueScale {
    /// Convert a code byte (from BLOB header) back to a ValueScale.
    pub fn from_code(code: u8) -> Self {
        match code {
            0 => Self::Raw,
            1 => Self::Times100,
            2 => Self::Times1000,
            3 => Self::Times10,
            _ => Self::Raw,
        }
    }

    #[inline]
    pub fn multiplier(&self) -> f64 {
        match self {
            Self::Raw => 1.0,
            Self::Times100 => 100.0,
            Self::Times1000 => 1000.0,
            Self::Times10 => 10.0,
        }
    }

    #[inline]
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Raw => "raw",
            Self::Times100 => "times100",
            Self::Times1000 => "times1000",
            Self::Times10 => "times10",
        }
    }
}

// Sparse event metadata scales (fixed binary format constants).
pub const METADATA_STATS_SCALE: f64 = 10_000.0;
pub const METADATA_PREVALENCE_SCALE: f64 = 10_000.0;

// SQL INTEGER column scales.
// real_value * scale = stored_integer.
// stored_integer / scale = real_value.
pub const COLUMN_SCALES: &[(&str, &str, i32)] = &[
    ("Coverage", "Coverage_mean", 10_000),
    ("Coverage", "Coverage_median", 10_000),
    ("Coverage", "Coverage_trimmed_mean", 10_000),
    ("Coverage", "Coverage_coefficient_of_variation", 1_000_000),
    ("Coverage", "Coverage_relative_coverage_roughness", 1_000_000),
    ("Coverage", "Aligned_fraction_percentage", 10_000),
    ("Coverage", "Expected_aligned_fraction", 10_000),
    ("Contig", "GC_mean", 10_000),
    ("Contig", "GC_sd", 10_000),
    ("Contig", "GC_skew_amplitude", 10_000),
    ("Contig", "Duplication_percentage", 10_000),
    ("Contig", "Positive_GC_skew_windows_percentage", 10_000),
    ("Contig_directRepeats", "Pident", 10_000),
    ("Contig_invertedRepeats", "Pident", 10_000),
    ("Phage_termini", "Tau", 10_000),
    ("Phage_termini", "Clipped_ratio", 10_000),
    ("Side_misassembly", "Contig_start_collapse_percentage", 10_000),
    ("Side_misassembly", "Contig_end_collapse_percentage", 10_000),
];

pub(crate) fn expected_aligned_fraction(depth: f64) -> f64 {
    (1.0 - (-0.883 * depth).exp()) * 100.0
}

pub fn get_column_scale(table: &str, column: &str) -> f64 {
    COLUMN_SCALES
        .iter()
        .find(|(t, c, _)| *t == table && *c == column)
        .map(|(_, _, s)| *s as f64)
        .unwrap_or_else(|| panic!("Missing COLUMN_SCALES entry: {}.{}", table, column))
}

// ============================================================================
// Plot Types
// ============================================================================

/// How a feature should be visualized in the viewer.
///
/// - `Curve`: Continuous line plot (good for coverage, smoothly varying data)
/// - `Bars`: Bar/stem plot (good for discrete events like read starts, clippings)
///
/// # Python equivalent:
/// ```python
/// # Values in FEATURE_TYPES dict in calculating_data.py:17-31
/// plot_type = "curve"  # or "bars"
/// ```
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum PlotType {
    /// Continuous line plot - for smoothly varying data like coverage
    Curve,
    /// Discrete bar/stem plot - for event counts like read starts, clippings
    Bars,
}

impl PlotType {
    /// Convert to string representation for database storage.
    ///
    /// # Rust concept - `&'static str`:
    /// Returns a reference to a string that exists for the entire program lifetime.
    /// These strings ("curve", "bars") are compiled into the binary itself.
    #[inline]
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Curve => "curve",
            Self::Bars => "bars",
        }
    }
}

// ============================================================================
// Variable Configuration - Single Source of Truth
// ============================================================================

/// Configuration for each variable/feature we calculate.
///
/// This struct holds all the metadata needed for:
/// - Database storage (name, module)
/// - Visualization (subplot, plot_type, color, line_alpha, etc.)
///
/// # Rust concept - `&'static str` fields:
/// Using `&'static str` instead of `String` means these are references to
/// string literals compiled into the program. This is more efficient because:
/// 1. No heap allocation needed
/// 2. No need to free memory
/// 3. Can be used in `const` contexts
#[derive(Clone, Copy, Debug)]
pub struct VariableConfig {
    /// Internal name used in database tables (e.g., "coverage", "reads_starts")
    pub name: &'static str,
    /// Subplot grouping for visualization (e.g., "Coverage", "Reads termini")
    pub subplot: &'static str,
    /// Module this variable belongs to (e.g., "Coverage", "Phage termini", "Assembly check")
    pub module: &'static str,
    /// Order within the module for display (1-based)
    pub module_order: i32,
    /// How to visualize this variable
    pub plot_type: PlotType,
    /// How per-position data is encoded in BLOBs
    pub encoding: Encoding,
    /// Scale factor for integer encoding in BLOBs
    pub value_scale: ValueScale,
    /// Hex color code for plotting (e.g., "#333333")
    pub color: &'static str,
    /// Line/marker opacity (0.0 = transparent, 1.0 = opaque)
    pub alpha: f64,
    /// Fill opacity for area under curves
    pub fill_alpha: f64,
    /// Line width or marker size
    pub size: f64,
    /// Human-readable title for legends
    pub title: &'static str,
    /// Optional help text for tooltips
    pub help: Option<&'static str>,
}

/// All variable configurations - single source of truth for the entire application.
///
/// # Why a single source of truth?
/// By defining all variables here, we ensure consistency between:
/// - Feature calculation code
/// - Database schema
/// - Visualization settings
///
/// # Rust concept - `const`:
/// `const` values are computed at compile time and embedded in the binary.
/// They cannot be changed at runtime. This is different from `let` which
/// creates a runtime variable.
///
/// # Rust concept - `&[VariableConfig]`:
/// This is a "slice" - a view into a contiguous sequence. The `&` means
/// we're borrowing it (not owning it). Think of it like a Python list view.
pub const VARIABLES: &[VariableConfig] = &[
    // Genome module - genomic properties
    // Repeat count subplot (button 1)
    VariableConfig { name: "direct_repeat_count", subplot: "Repeat count", module: "Genome", module_order: 1, plot_type: PlotType::Curve, encoding: Encoding::Sparse, value_scale: ValueScale::Raw, color: "#c1121f", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Direct repeat count", help: Some("Direct and inverted repeats detected by BLAST self-alignment (e.g., terminal repeats)") },
    VariableConfig { name: "inverted_repeat_count", subplot: "Repeat count", module: "Genome", module_order: 1, plot_type: PlotType::Curve, encoding: Encoding::Sparse, value_scale: ValueScale::Raw, color: "#12C1B4", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Inverted repeat count", help: None },
    // Max repeat identity subplot (button 2)
    VariableConfig { name: "direct_repeat_identity", subplot: "Max repeat identity", module: "Genome", module_order: 2, plot_type: PlotType::Curve, encoding: Encoding::Sparse, value_scale: ValueScale::Times100, color: "#c1121f", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Max direct repeat identity", help: None },
    VariableConfig { name: "inverted_repeat_identity", subplot: "Max repeat identity", module: "Genome", module_order: 2, plot_type: PlotType::Curve, encoding: Encoding::Sparse, value_scale: ValueScale::Times100, color: "#12C1B4", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Max inverted repeat identity", help: None },
    // Repeats inter-contigs
    VariableConfig { name: "hit_count_within_mag", subplot: "Hit count", module: "Genome", module_order: 3, plot_type: PlotType::Curve, encoding: Encoding::Sparse, value_scale: ValueScale::Raw, color: "#8f95d3", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Hit count within MAG", help: None },
    VariableConfig { name: "hit_identity_within_mag", subplot: "Max hit identity", module: "Genome", module_order: 4, plot_type: PlotType::Curve, encoding: Encoding::Sparse, value_scale: ValueScale::Times100, color: "#8f95d3", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Max hit identity within MAG", help: None },
    // GC content and skew
    VariableConfig { name: "gc_content", subplot: "GC content", module: "Genome", module_order: 5, plot_type: PlotType::Curve, encoding: Encoding::Dense, value_scale: ValueScale::Raw, color: "#693efe", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "GC content", help: None },
    VariableConfig { name: "gc_skew", subplot: "GC skew", module: "Genome", module_order: 6, plot_type: PlotType::Curve, encoding: Encoding::Dense, value_scale: ValueScale::Times100, color: "#C8A2C8", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "GC skew", help: None },

    // Coverage module - basic read depth
    VariableConfig { name: "primary_reads", subplot: "Primary alignments", module: "Coverage", module_order: 1, plot_type: PlotType::Curve, encoding: Encoding::Dense, value_scale: ValueScale::Raw, color: "#333333", alpha: 0.8, fill_alpha: 0.4, size: 1.0, title: "Primary reads", help: None },
    VariableConfig { name: "primary_reads_plus_only", subplot: "Alignments by strand", module: "Coverage", module_order: 2, plot_type: PlotType::Curve, encoding: Encoding::Dense, value_scale: ValueScale::Raw, color: "#a1665e", alpha: 0.8, fill_alpha: 0.4, size: 1.0, title: "Primary reads (+ only)", help: None },
    VariableConfig { name: "primary_reads_minus_only", subplot: "Alignments by strand", module: "Coverage", module_order: 2, plot_type: PlotType::Curve, encoding: Encoding::Dense, value_scale: ValueScale::Raw, color: "#5E99A1", alpha: 0.8, fill_alpha: 0.4, size: 1.0, title: "Primary reads (- only)", help: None },
    VariableConfig { name: "secondary_reads", subplot: "Other alignments", module: "Coverage", module_order: 3, plot_type: PlotType::Curve, encoding: Encoding::Dense, value_scale: ValueScale::Raw, color: "#1f77b4", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Secondary reads", help: None },
    VariableConfig { name: "supplementary_reads", subplot: "Other alignments", module: "Coverage", module_order: 3, plot_type: PlotType::Curve, encoding: Encoding::Dense, value_scale: ValueScale::Raw, color: "#B45C1F", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Supplementary reads", help: None },
    VariableConfig { name: "mapq", subplot: "MAPQ", module: "Coverage", module_order: 4, plot_type: PlotType::Curve, encoding: Encoding::Dense, value_scale: ValueScale::Times100, color: "#77dd77", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Mapping quality", help: None },

    // Per position errors from reads (Misalignment)
    VariableConfig { name: "left_clippings", subplot: "Clippings", module: "Misalignment", module_order: 1, plot_type: PlotType::Bars, encoding: Encoding::Sparse, value_scale: ValueScale::Times1000, color: "#8e43e7", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Left clippings", help: Some("Extra bases are missing on the left of the contig") },
    VariableConfig { name: "right_clippings", subplot: "Clippings", module: "Misalignment", module_order: 1, plot_type: PlotType::Bars, encoding: Encoding::Sparse, value_scale: ValueScale::Times1000, color: "#9CE743", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Right clippings", help: Some("Extra bases are missing on the right of the contig") },
    VariableConfig { name: "insertions", subplot: "Indels", module: "Misalignment", module_order: 2, plot_type: PlotType::Bars, encoding: Encoding::Sparse, value_scale: ValueScale::Times1000, color: "#e50001", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Insertions", help: Some("Extra bases are present in the read but not in the contig") },
    VariableConfig { name: "deletions", subplot: "Indels", module: "Misalignment", module_order: 2, plot_type: PlotType::Bars, encoding: Encoding::Sparse, value_scale: ValueScale::Times1000, color: "#00E5E4", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Deletions", help: Some("A stretch of the contig has no corresponding bases in the read") },
    VariableConfig { name: "mismatches", subplot: "Mismatches", module: "Misalignment", module_order: 3, plot_type: PlotType::Bars, encoding: Encoding::Sparse, value_scale: ValueScale::Times1000, color: "#5a0f0b", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Mismatches", help: None },

    // RNA module
    VariableConfig { name: "splicings", subplot: "Splicings", module: "RNA", module_order: 1, plot_type: PlotType::Curve, encoding: Encoding::Sparse, value_scale: ValueScale::Raw, color: "#06d6a0", alpha: 0.8, fill_alpha: 0.4, size: 1.0, title: "Splicings", help: None },

    // Per read metrics (long reads)
    VariableConfig { name: "read_lengths", subplot: "Read lengths", module: "Long-reads", module_order: 1, plot_type: PlotType::Curve, encoding: Encoding::Dense, value_scale: ValueScale::Times10, color: "#ed8b00", alpha: 0.8, fill_alpha: 0.4, size: 1.0, title: "Read lengths", help: None },

    // Per read metrics (paired-reads)
    VariableConfig { name: "insert_sizes", subplot: "Insert sizes", module: "Paired-reads", module_order: 1, plot_type: PlotType::Curve, encoding: Encoding::Dense, value_scale: ValueScale::Times10, color: "#ed8b00", alpha: 0.8, fill_alpha: 0.4, size: 1.0, title: "Insert sizes", help: None },
    VariableConfig { name: "non_inward_pairs", subplot: "Non-inward pairs", module: "Paired-reads", module_order: 2, plot_type: PlotType::Curve, encoding: Encoding::Sparse, value_scale: ValueScale::Times1000, color: "#c94009", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Non-inward pairs", help: None },
    VariableConfig { name: "mate_not_mapped", subplot: "Missing mates", module: "Paired-reads", module_order: 3, plot_type: PlotType::Curve, encoding: Encoding::Sparse, value_scale: ValueScale::Times1000, color: "#302DD2", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Mate unmapped", help: None },
    VariableConfig { name: "mate_on_another_contig", subplot: "Missing mates", module: "Paired-reads", module_order: 4, plot_type: PlotType::Curve, encoding: Encoding::Sparse, value_scale: ValueScale::Times1000, color: "#CFD22D", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Mate mapped on another contig", help: None },

    // Phage termini module - for detecting phage DNA packaging sites
    VariableConfig { name: "coverage_reduced", subplot: "Coverage reduced", module: "Phage termini", module_order: 1, plot_type: PlotType::Curve, encoding: Encoding::Dense, value_scale: ValueScale::Raw, color: "#00c53b", alpha: 0.8, fill_alpha: 0.4, size: 1.0, title: "Coverage reduced", help: Some("Retains primary mappings starting with an exact match (and ending with an exact match for long reads)") },
    VariableConfig { name: "reads_starts", subplot: "Reads termini", module: "Phage termini", module_order: 2, plot_type: PlotType::Bars, encoding: Encoding::Sparse, value_scale: ValueScale::Times1000, color: "#215732", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Read starts", help: None },
    VariableConfig { name: "reads_ends", subplot: "Reads termini", module: "Phage termini", module_order: 3, plot_type: PlotType::Bars, encoding: Encoding::Sparse, value_scale: ValueScale::Times1000, color: "#572146", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Read ends", help: None },
    // Append new features to preserve existing database feature IDs.
    VariableConfig { name: "hit_count", subplot: "Hit count", module: "Genome", module_order: 3, plot_type: PlotType::Curve, encoding: Encoding::Sparse, value_scale: ValueScale::Raw, color: "#e09f3e", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Hit count", help: Some("Matches to other MAGs in MAG view, or to other contigs in contig view") },
    VariableConfig { name: "hit_identity", subplot: "Max hit identity", module: "Genome", module_order: 4, plot_type: PlotType::Curve, encoding: Encoding::Sparse, value_scale: ValueScale::Times100, color: "#e09f3e", alpha: 0.6, fill_alpha: 0.4, size: 1.0, title: "Max hit identity", help: Some("Matches to other MAGs in MAG view, or to other contigs in contig view") },
];

// ============================================================================
// Feature Name Constants - Quick Lookup Lists
// ============================================================================

/// Feature names calculated by the phagetermini module.
///
/// These are used for phage terminus detection (DNA packaging sites).
/// - `coverage_reduced`: Coverage counting only "clean" reads (no clipping/mismatch at ends)
/// - `reads_starts`: Count of read 5' ends at each position
/// - `reads_ends`: Count of read 3' ends at each position
pub const PHAGETERMINI_FEATURES: &[&str] = &["coverage_reduced", "reads_starts", "reads_ends"];

/// Feature names calculated by the assemblycheck module.
///
/// These help identify potential assembly errors:
/// - `left_clippings`: Count of soft/hard clips at read starts (with Mean/Median/Std columns)
/// - `right_clippings`: Count of soft/hard clips at read ends (with Mean/Median/Std columns)
/// - `insertions`: Count of insertion events from CIGAR (with Mean/Median/Std columns)
/// - `deletions`: Deletion events from CIGAR
/// - `mismatches`: Base mismatches from MD tag
/// - `non_inward_pairs`: Mates on same contig but not properly oriented (for paired reads)
/// - `mate_not_mapped`: Mate is unmapped (for paired reads)
/// - `mate_on_another_contig`: Mate mapped to different contig (for paired reads)
pub const ASSEMBLYCHECK_FEATURES: &[&str] = &[
    "left_clippings",
    "right_clippings",
    "insertions",
    "deletions",
    "mismatches",
    "non_inward_pairs",
    "mate_not_mapped",
    "mate_on_another_contig",
];

// ============================================================================
// Helper Functions for Variables
// ============================================================================

/// Get the plot type for a feature by its name.
///
/// # Arguments
/// * `feature` - The feature name (e.g., "coverage", "reads_starts")
///
/// # Returns
/// The PlotType for visualization, defaulting to Bars if not found.
///
/// # Rust concept - Iterator chain:
/// ```rust
/// use thebigbam_rs::{types::get_plot_type, PlotType, VARIABLES};
/// let feature = "primary_reads";
/// let plot = VARIABLES.iter()
///     .find(|v| v.name == feature)
///     .map(|v| v.plot_type)
///     .unwrap_or(PlotType::Bars);
/// assert_eq!(plot, get_plot_type(feature));
/// assert_eq!(get_plot_type("unknown"), PlotType::Bars);
/// ```
/// This is similar to Python's: `next((v.plot_type for v in VARIABLES if v.name == feature), PlotType.Bars)`
#[inline]
pub fn get_plot_type(feature: &str) -> PlotType {
    VARIABLES
        .iter()
        .find(|v| v.name == feature)
        .map(|v| v.plot_type)
        .unwrap_or(PlotType::Bars)
}

/// Get the encoding declared in `VARIABLES` for a feature.
///
/// Panics if the feature is not declared — missing entries are programmer
/// errors (same contract as `feature_name_to_id` at call sites that
/// `.expect`/`.unwrap` on the result).
#[inline]
pub fn get_encoding(feature: &str) -> Encoding {
    VARIABLES
        .iter()
        .find(|v| v.name == feature)
        .map(|v| v.encoding)
        .unwrap_or_else(|| panic!("Missing VARIABLES entry for feature: {}", feature))
}

/// Get the value scale declared in `VARIABLES` for a feature.
#[inline]
pub fn get_value_scale(feature: &str) -> ValueScale {
    VARIABLES
        .iter()
        .find(|v| v.name == feature)
        .map(|v| v.value_scale)
        .unwrap_or_else(|| panic!("Missing VARIABLES entry for feature: {}", feature))
}

/// Get the full variable configuration by name.
///
/// # Returns
/// `Some(&VariableConfig)` if found, `None` if not found.
///
/// # Rust concept - `Option<&T>`:
/// Instead of returning `None` or raising an exception like Python,
/// Rust uses `Option` to explicitly handle "might not exist" cases.
/// The caller must handle both `Some(value)` and `None`.
#[inline]
pub fn get_variable(name: &str) -> Option<&'static VariableConfig> {
    VARIABLES.iter().find(|v| v.name == name)
}

/// Get an iterator over all variables belonging to a specific module.
///
/// # Example
/// ```rust
/// use thebigbam_rs::types::variables_for_module;
/// for var in variables_for_module("Phage termini") {
///     println!("{}: {}", var.name, var.title);
/// }
/// ```
///
/// # Rust concept - `impl Iterator`:
/// Instead of returning a concrete type, we return "something that implements Iterator".
/// This is like Python's type hint `Iterator[VariableConfig]`.
///
/// # Rust concept - `+ '_`:
/// The `'_` is a lifetime annotation. It tells Rust that the returned iterator
/// borrows from `module` and cannot outlive it. Don't worry too much about this -
/// the compiler usually figures it out, but sometimes needs hints.
pub fn variables_for_module(module: &str) -> impl Iterator<Item = &'static VariableConfig> + '_ {
    VARIABLES.iter().filter(move |v| v.module == module)
}

/// Map feature name to a 1-based feature_id for the Feature_blob table.
/// Returns None if the feature is not found in VARIABLES.
#[inline]
pub fn feature_name_to_id(name: &str) -> Option<i16> {
    feature_id_map().get(name).copied()
}

/// Pre-built HashMap for O(1) feature name → feature_id lookups.
pub fn feature_id_map() -> &'static std::collections::HashMap<&'static str, i16> {
    use std::sync::OnceLock;
    static MAP: OnceLock<std::collections::HashMap<&'static str, i16>> = OnceLock::new();
    MAP.get_or_init(|| {
        VARIABLES.iter().enumerate()
            .map(|(i, v)| (v.name, (i + 1) as i16))
            .collect()
    })
}

// ============================================================================
// Data Structures for Processing Pipeline
// ============================================================================

/// Information about a contig (chromosome/sequence) from the GenBank file.
///
/// # Bioinformatics context:
/// A "contig" is a contiguous sequence - could be a chromosome, plasmid,
/// or assembled sequence fragment. In phage genomics, each phage genome
/// is typically one contig.
#[derive(Clone, Debug)]
pub struct ContigInfo {
    /// Unique identifier for the contig (e.g., "phage_lambda", "contig_1")
    pub name: String,
    /// Alternative names that should also match (e.g. VERSION when LOCUS was chosen)
    pub aliases: Vec<String>,
    /// Length in base pairs
    pub length: usize,
    /// Sequence data for GC content computation (optional, may be large)
    pub sequence: Option<Vec<u8>>,
}

/// A gene/feature annotation from a GenBank or GFF3 file.
///
/// # Bioinformatics context:
/// Represents a CDS (coding sequence), gene, or other annotated feature
/// on a contig. Structural fields (position, strand, type) are stored directly;
/// all qualifiers (product, function, locus_tag, etc.) go into a generic HashMap
/// so that every qualifier from the source file is preserved.
#[derive(Clone, Debug)]
pub struct FeatureAnnotation {
    /// Database ID of the parent contig
    pub contig_id: i64,
    /// Start position (1-based, as in GenBank)
    pub start: i64,
    /// End position (1-based, inclusive)
    pub end: i64,
    /// Strand: 1 for forward (+), -1 for reverse (-)
    pub strand: i64,
    /// Feature type (e.g., "CDS", "tRNA", "gene")
    pub feature_type: String,
    /// All qualifiers from the source file (key-value pairs).
    /// GenBank: product, function, locus_tag, phrog, protein_id, gene, note, db_xref, ...
    /// GFF3: product, Name, ID, Parent, locus_tag, ...
    pub qualifiers: HashMap<String, String>,
    /// Nucleotide sequence for CDS features (extracted from contig sequence)
    pub nucleotide_sequence: Option<String>,
    /// Protein sequence for CDS features (translated from nucleotide_sequence)
    pub protein_sequence: Option<String>,
    /// Sub-intervals (1-based inclusive) for spliced features. Empty when the
    /// feature is a single interval — the bounding box start/end alone then
    /// fully describe the feature and no Annotation_segments rows are emitted.
    /// Populated from GenBank `join(...)` and from GFF3 exon/CDS children
    /// collapsed into their parent mRNA.
    pub segments: Vec<(i64, i64)>,
    /// Parse-time handle that children use to locate their parent during the
    /// insertion pass (GFF3 `Parent=`, GTF `transcript_id`, or a synthesised
    /// key for GenBank CDS↔mRNA containment matches). Resolved to
    /// `Parent_annotation_id` once annotation ids are assigned.
    pub parent_key: Option<String>,
    /// Parse-time handle a feature exposes so its children can point at it.
    pub self_key: Option<String>,
}

/// Coverage data for a contig in a sample.
///
/// Stores coverage metrics used to assess read depth and abundance.
#[derive(Clone, Debug)]
pub struct PresenceData {
    pub contig_id: i64,
    pub contig_name: String,
    /// Percentage of bases with at least 1x coverage (0-100)
    pub coverage_pct: f32,
    /// Expected aligned fraction (%): (1 - e^(-0.883 × coverage_mean)) × 100
    pub expected_aligned_fraction: f32,
    /// Number of primary reads mapped to this contig
    pub read_count: u64,
    /// Relative coverage roughness: sqrt( Σ(cov[i+1] - cov[i])² / (n-1) ) / mean_cov
    /// RMS of consecutive-position differences, normalized by mean (low = smooth, high = jagged)
    pub coverage_relative_coverage_roughness: f32,
    /// Coverage coefficient of variation: Coefficient of Variation (CV) = std_dev / mean
    /// Measures overall spread from the mean, normalized to remove correlation with coverage depth
    /// Scaled by 1,000,000 for integer storage (same as coverage_relative_coverage_roughness)
    pub coverage_coefficient_of_variation: f32,
    /// Mean coverage depth across all positions
    pub coverage_mean: f32,
    /// Median coverage depth across all positions
    pub coverage_median: f32,
    /// Trimmed mean coverage (5% trim both sides)
    pub coverage_trimmed_mean: f32,
}

/// A terminus area with full metadata for database storage.
#[derive(Clone, Debug)]
pub struct TerminusArea {
    /// First position of the area (1-indexed)
    pub start_pos: i32,
    /// Last position of the area (1-indexed)
    pub end_pos: i32,
    /// Position with highest SPC (1-indexed)
    pub center_pos: i32,
    /// Total SPC (sum of read starts/ends in area)
    pub total_spc: u32,
    /// Coverage at center position
    pub coverage: u32,
    /// Tau value for the area
    pub tau: f64,
    /// Number of positions merged into this area
    pub number_peaks: u32,
    /// Poisson test p-value (peak significance)
    pub pvalue: f64,
    /// Bonferroni-adjusted p-value
    pub adjusted_pvalue: f64,
    /// Whether this terminus passed the Poisson significance test
    pub passed_poisson_test: bool,
    /// Whether this terminus passed the clipping excess test
    pub passed_clipping_test: bool,
    /// Sum of pre-filtered clippings used for filtering
    pub sum_clippings: u64,
    /// Global clipped ratio for this contig/sample
    pub clipped_ratio: f64,
    /// Expected clippings (threshold from statistical test)
    pub expected_clippings: f64,
    /// Expected SPC from Poisson test (lambda_w)
    pub expected_spc: f64,
    /// DTR-aware effective size of the area
    pub size: i32,
    /// Median clipping length within this area (for diagnostics)
    pub median_clippings: f64,
}

/// Phage packaging mechanism data for a contig in a sample.
///
/// Stores the detected packaging mechanism and terminus areas.
/// This is stored separately from PresenceData.
#[derive(Clone, Debug)]
pub struct PackagingData {
    pub contig_id: i64,
    pub contig_name: String,
    /// Phage packaging mechanism (e.g., "PAC", "COS", "DTR_short_5'", etc.)
    pub mechanism: String,
    /// Left terminus areas - start peaks with full metadata
    pub left_termini: Vec<TerminusArea>,
    /// Right terminus areas - end peaks with full metadata
    pub right_termini: Vec<TerminusArea>,
    /// Whether termini are in a duplication: Some(true) = DTR, Some(false) = ITR, None = no/mixed
    pub duplication: Option<bool>,
    /// Distance between start and end peak centers (when exactly 1 of each), None otherwise
    pub repeat_length: Option<i32>,
    /// Median clipping lengths for kept left termini (one per kept terminus)
    pub median_left_termini_clippings: Vec<f64>,
    /// Median clipping lengths for kept right termini (one per kept terminus)
    pub median_right_termini_clippings: Vec<f64>,
}

/// Type alias for feature calculation results.
///
// ============================================================================
// Statistics Helpers
// ============================================================================

/// Calculate mean and standard deviation of a slice of values.
///
/// # Arguments
/// * `values` - A slice of f64 values (like a numpy array view)
///
/// # Returns
/// A tuple `(mean, std)` where std is at least 1e-9 to avoid division by zero.
///
/// # Rust concept - Tuple return:
/// Rust functions can return multiple values using tuples, similar to Python.
/// The caller destructures with: `let (mean, std) = mean_std(&values);`
///
/// # Rust concept - Iterator methods:
/// Instead of explicit loops, Rust idiomatically uses iterator adapters:
/// - `.iter()` - create an iterator
/// - `.sum()` - add up all values
/// - `.map(|x| ...)` - transform each value (like Python's map() or list comprehension)
#[inline]
pub fn mean_std(values: &[f64]) -> (f64, f64) {
    let n = values.len();

    // Handle empty input
    if n == 0 {
        return (0.0, 1e-9);
    }

    // Calculate mean: sum / count
    // The `::<f64>` is a "turbofish" - it tells .sum() what type to produce
    let mean = values.iter().sum::<f64>() / n as f64;

    // Calculate variance: mean of squared differences from mean
    // .map() transforms each value, .sum() adds them up
    let variance = values.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / n as f64;

    // Standard deviation is sqrt of variance
    // .max(1e-9) ensures we never return 0 (avoids division by zero later)
    let std = variance.sqrt().max(1e-9);

    (mean, std)
}

mod metrics;
mod references;

pub use metrics::{GCContentData, MagCoverageStats, MicrodiversityData, MisassemblyData, SideMisassemblyData, TopologyData};
pub use references::{MagMemberLookup, RepeatsData};
