//! Flags selecting per-read feature calculations.

// ============================================================================
// Module Flags - Configuration
// ============================================================================

/// Configuration flags indicating which feature modules to calculate.
///
/// This allows skipping unnecessary calculations. For example, if the user
/// only wants coverage, we don't need to process CIGAR strings for indels.
///
/// Small, copyable flags are shared by read accumulation and output encoding.
#[derive(Clone, Copy)]
pub struct ModuleFlags {
    /// Calculate basic coverage (read depth)
    pub coverage: bool,
    /// Calculate misalignment metrics per position (clippings, indels, mismatches)
    pub mapping_metrics: bool,
    /// Calculate long-read specific metrics (read_lengths)
    pub long_read_metrics: bool,
    /// Calculate paired-read specific metrics (insert_sizes, non_inward_pairs, etc.)
    pub paired_read_metrics: bool,
    /// Calculate phage termini features (coverage_reduced, reads_starts, reads_ends, tau)
    pub phagetermini: bool,
    /// Calculate RNA-specific features (splicings from CIGAR 'N' ops)
    pub rna: bool,
}

impl ModuleFlags {
    /// Create flags from a list of module names.
    ///
    /// # Arguments
    /// * `modules` - List of module names matching types.rs Variable.module values:
    ///   "Coverage", "Misalignment", "Long-reads",
    ///   "Paired-reads", "Phage termini", "RNA"
    ///
    /// # Note
    /// Coverage is automatically enabled when dependent modules are requested
    /// (mapping_metrics, long_read_metrics, paired_read_metrics need coverage for normalization).
    pub fn from_modules(modules: &[String]) -> Self {
        let has = |name: &str| modules.iter().any(|m| m.eq_ignore_ascii_case(name));

        let mapping_metrics = has("Misalignment");
        let long_read_metrics = has("Long-reads");
        let paired_read_metrics = has("Paired-reads");
        let rna = has("RNA");

        Self {
            // Coverage needed if explicitly requested or if dependent modules are enabled
            coverage: has("Coverage")
                || mapping_metrics
                || long_read_metrics
                || paired_read_metrics
                || rna,
            mapping_metrics,
            long_read_metrics,
            paired_read_metrics,
            phagetermini: has("Phage termini"),
            rna,
        }
    }

    /// Check if we need to extract the MD tag from reads.
    ///
    /// MD tag extraction has some overhead, so we only do it when needed.
    /// It's required for:
    /// - phagetermini: to check for mismatches at read ends
    /// - mapping_metrics: to count mismatches
    #[inline]
    pub fn needs_md(&self) -> bool {
        self.phagetermini || self.mapping_metrics
    }
}
