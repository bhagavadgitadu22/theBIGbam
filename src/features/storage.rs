//! Feature array storage, allocation, recycling, and summaries.

use super::ModuleFlags;
use crate::types::SequencingType;
use std::collections::HashMap;

// ============================================================================
// Feature Arrays - Central Data Structure
// ============================================================================

/// Container for all feature arrays calculated during processing.
///
/// Each array has one element per base pair in the reference sequence.
/// For a 50kb genome, each array has 50,000 elements.
///
/// # Memory Usage
/// With 18 arrays × 50,000 positions × 8 bytes = ~7MB per contig.
/// This is allocated once and reused, not per-read.
///
/// # Why separate arrays instead of one struct per position?
/// This "struct of arrays" layout is more cache-friendly than an
/// "array of structs" layout. When incrementing coverage for 150
/// consecutive positions, all the data we need is contiguous in memory.
#[derive(Default)]
pub struct FeatureArrays {
    // -------------------------------------------------------------------------
    // Coverage Module
    // -------------------------------------------------------------------------
    /// Number of primary reads overlapping each position (standard read depth).
    /// Only counts reads that are neither secondary nor supplementary.
    pub primary_reads: Vec<u64>,

    /// Number of primary reads on the plus strand at each position.
    pub primary_reads_plus_only: Vec<u64>,

    /// Number of primary reads on the minus strand at each position.
    pub primary_reads_minus_only: Vec<u64>,

    /// Number of secondary alignments at each position.
    /// Secondary reads have flag 0x100 set.
    pub secondary_reads: Vec<u64>,

    /// Number of supplementary alignments at each position.
    /// Supplementary reads have flag 0x800 set.
    pub supplementary_reads: Vec<u64>,

    /// Sum of MAPQ values at each position (for primary reads only).
    /// Average MAPQ = sum_mapq / primary_reads.
    pub sum_mapq: Vec<u64>,

    // -------------------------------------------------------------------------
    // Phagetermini Module
    // -------------------------------------------------------------------------
    /// Coverage counting only "clean" reads (no clipping/mismatch at ends).
    /// Used for phage terminus detection - noisy reads would obscure the signal.
    pub coverage_reduced: Vec<u64>,

    /// Count of read 5' ends at each position.
    /// High peaks indicate potential DNA packaging/cutting sites.
    pub reads_starts: Vec<u64>,

    /// Count of read 3' ends at each position.
    /// Combined with reads_starts to identify terminus types.
    pub reads_ends: Vec<u64>,

    /// Event lengths at each read start position (0 for exact match, clip/insertion length for near-match).
    /// Used for per-position Mean/Median/Std statistics on reads_starts.
    pub start_event_lengths: Vec<Vec<u32>>,

    /// Event lengths at each read end position (0 for exact match, clip/insertion length for near-match).
    /// Used for per-position Mean/Median/Std statistics on reads_ends.
    pub end_event_lengths: Vec<Vec<u32>>,

    // -------------------------------------------------------------------------
    // Assemblycheck Module
    // -------------------------------------------------------------------------
    /// Lengths of soft/hard clippings at their 5' end (one entry per clipped read).
    /// High values may indicate assembly breakpoints or structural variants.
    pub left_clipping_lengths: Vec<Vec<u32>>,

    /// Lengths of soft/hard clippings at their 3' end (one entry per clipped read).
    pub right_clipping_lengths: Vec<Vec<u32>>,

    /// Lengths of insertion events from CIGAR (one entry per insertion).
    pub insertion_lengths: Vec<Vec<u32>>,

    /// Deletion events from CIGAR (sequence in reference but not in read).
    pub deletions: Vec<u64>,

    /// Lengths of deletion events from CIGAR (one entry per deletion at each position).
    pub deletion_lengths: Vec<Vec<u32>>,

    /// Per-base count of CIGAR 'N' (RNA splice / skip) events.
    /// Mirrors `deletions` structurally: incremented across the full N span per primary read.
    pub splices: Vec<u64>,

    /// Base mismatches (from MD tag).
    /// High mismatch rates may indicate errors or strain variation.
    pub mismatches: Vec<u64>,

    /// Per-position counts of mismatched read bases: [A, C, G, T] counts.
    /// Dense array for O(1) access; 16 bytes per position.
    pub mismatch_base_counts: Vec<[u32; 4]>,

    /// Sparse map: position → (insertion_sequence → count).
    /// Full insertion sequences (no truncation). Only positions with events are allocated.
    pub insertion_sequences: HashMap<usize, HashMap<Vec<u8>, u32>>,

    /// Sparse map: position → (clip_sequence → count).
    /// Clip sequences truncated to 20bp. Only positions with events are allocated.
    pub left_clip_sequences: HashMap<usize, HashMap<Vec<u8>, u32>>,

    /// Sparse map: position → (clip_sequence → count).
    /// Clip sequences truncated to 20bp. Only positions with events are allocated.
    pub right_clip_sequences: HashMap<usize, HashMap<Vec<u8>, u32>>,

    /// Sparse map: position → (clip_sequence → count).
    /// Only clips < min_clipping_length (used by reads_starts). Truncated to 20bp.
    pub start_clip_sequences: HashMap<usize, HashMap<Vec<u8>, u32>>,

    /// Sparse map: position → (clip_sequence → count).
    /// Only clips < min_clipping_length (used by reads_ends). Truncated to 20bp.
    pub end_clip_sequences: HashMap<usize, HashMap<Vec<u8>, u32>>,

    /// Sum of read lengths at each position (for computing average).
    /// Only used for long-read data.
    pub sum_read_lengths: Vec<u64>,

    /// Count of reads at each position (denominator for read length average).
    pub count_read_lengths: Vec<u64>,

    /// Sum of insert sizes at each position (for computing average).
    /// Only used for paired-end data. Insert size = distance between mates.
    pub sum_insert_sizes: Vec<u64>,

    /// Count of proper pairs at each position (denominator for insert size average).
    pub count_insert_sizes: Vec<u64>,

    /// Reads where mates are on the same contig but not in proper inward orientation.
    /// High values may indicate structural rearrangements.
    pub non_inward_pairs: Vec<u64>,

    /// Reads where the mate is not mapped at all.
    pub mate_not_mapped: Vec<u64>,

    /// Reads where the mate is mapped to a different contig.
    pub mate_on_another_contig: Vec<u64>,

    // -------------------------------------------------------------------------
    // Circularising reads tracking
    // -------------------------------------------------------------------------
    /// Total count of reads that support genome circularity.
    /// In circular mode: reads whose alignment extends past LN (SAM-spec circular).
    pub circularising_reads_count: u64,
    /// At least one read with ≥20bp mapped on both sides of the junction.
    pub circularising_confirmed: bool,
    /// For each circularising read, min(left_overlap, right_overlap).
    pub circularising_min_overlaps: Vec<usize>,

    /// Count of non-inward read pairs spanning both contig ends (paired-end only).
    pub circularising_inserts_count: u64,
    /// Template lengths of circularising insert pairs (for mean/median).
    pub circularising_insert_sizes: Vec<i32>,
    /// Template lengths of all proper pairs (read1 only, for overall mean/median baseline).
    pub all_proper_insert_sizes: Vec<i32>,
    /// Reads near contig ends with unmapped mate and outward-facing orientation.
    pub contig_end_unmapped_mates: u64,
    /// Reads near contig ends with mate on a different contig.
    pub contig_end_mates_mapped_on_another_contig: u64,

    /// Number of primary reads with at least one clean terminus (no clip/mismatch).
    /// For long reads: each read is split in two, so a read with both termini clean
    /// counts as 2, and a read with only one clean terminus counts as 1.
    /// For short reads: counts reads where the start is clean.
    pub clean_reads_count: u64,

    // -------------------------------------------------------------------------
    // Internal: Strand-specific tracking for phagetermini
    // -------------------------------------------------------------------------
    // We track starts/ends separately by strand during processing,
    // then combine them at the end based on sequencing type.
    /// Read starts on the forward (+) strand
    pub(super) start_plus: Vec<u64>,
    /// Read starts on the reverse (-) strand
    pub(super) start_minus: Vec<u64>,
    /// Read ends on the forward (+) strand
    pub(super) end_plus: Vec<u64>,
    /// Read ends on the reverse (-) strand
    pub(super) end_minus: Vec<u64>,
}

thread_local! {
    static FEATURE_SCRATCH: std::cell::RefCell<Option<FeatureArrays>> =
        const { std::cell::RefCell::new(None) };
}

pub(crate) fn take_feature_arrays(ref_length: usize, flags: ModuleFlags) -> FeatureArrays {
    FEATURE_SCRATCH.with(|slot| {
        if let Some(mut arrays) = slot.borrow_mut().take() {
            arrays.reset(ref_length, flags);
            arrays
        } else {
            FeatureArrays::for_modules(ref_length, flags)
        }
    })
}

pub(crate) fn recycle_feature_arrays(arrays: FeatureArrays) {
    FEATURE_SCRATCH.with(|slot| *slot.borrow_mut() = Some(arrays));
}

impl FeatureArrays {
    /// Create new feature arrays for a given reference length.
    ///
    /// # Arguments
    /// * `ref_length` - Length of the reference sequence in base pairs
    ///
    /// # Rust Concept - `vec![value; count]` macro:
    /// Creates a Vec with `count` copies of `value`.
    /// `vec![0u64; 50000]` creates a Vec with 50,000 zeros.
    #[inline]
    pub fn new(ref_length: usize) -> Self {
        Self::for_modules(
            ref_length,
            ModuleFlags {
                coverage: true,
                mapping_metrics: true,
                long_read_metrics: true,
                paired_read_metrics: true,
                phagetermini: true,
                rna: true,
            },
        )
    }

    pub(crate) fn for_modules(ref_length: usize, flags: ModuleFlags) -> Self {
        let mut arrays = Self::default();
        arrays.reset(ref_length, flags);
        arrays
    }

    /// Clear old evidence while keeping capacities for the next contig.
    pub(crate) fn reset(&mut self, ref_length: usize, flags: ModuleFlags) {
        macro_rules! reset_dense {
            ($field:ident, $enabled:expr) => {{
                let len = if $enabled { ref_length } else { 0 };
                self.$field.resize(len, Default::default());
                self.$field.fill(Default::default());
            }};
        }
        macro_rules! reset_events {
            ($field:ident, $enabled:expr) => {{
                let len = if $enabled { ref_length } else { 0 };
                self.$field.resize_with(len, Vec::new);
                for events in &mut self.$field {
                    events.clear();
                }
            }};
        }
        // The primary vector also defines reference length when coverage is off.
        reset_dense!(primary_reads, true);
        reset_dense!(primary_reads_plus_only, flags.coverage);
        reset_dense!(primary_reads_minus_only, flags.coverage);
        reset_dense!(secondary_reads, flags.coverage);
        reset_dense!(supplementary_reads, flags.coverage);
        reset_dense!(sum_mapq, flags.coverage);
        reset_dense!(coverage_reduced, flags.phagetermini);
        reset_dense!(reads_starts, flags.phagetermini);
        reset_dense!(reads_ends, flags.phagetermini);
        reset_dense!(start_plus, flags.phagetermini);
        reset_dense!(start_minus, flags.phagetermini);
        reset_dense!(end_plus, flags.phagetermini);
        reset_dense!(end_minus, flags.phagetermini);
        reset_dense!(deletions, flags.mapping_metrics);
        reset_dense!(mismatches, flags.mapping_metrics);
        reset_dense!(mismatch_base_counts, flags.mapping_metrics);
        reset_dense!(sum_insert_sizes, flags.paired_read_metrics);
        reset_dense!(count_insert_sizes, flags.paired_read_metrics);
        reset_dense!(non_inward_pairs, flags.paired_read_metrics);
        reset_dense!(mate_not_mapped, flags.paired_read_metrics);
        reset_dense!(mate_on_another_contig, flags.paired_read_metrics);
        reset_dense!(sum_read_lengths, flags.long_read_metrics);
        reset_dense!(count_read_lengths, flags.long_read_metrics);
        reset_dense!(splices, flags.rna);
        reset_events!(start_event_lengths, flags.phagetermini);
        reset_events!(end_event_lengths, flags.phagetermini);
        reset_events!(
            left_clipping_lengths,
            flags.mapping_metrics || flags.phagetermini
        );
        reset_events!(
            right_clipping_lengths,
            flags.mapping_metrics || flags.phagetermini
        );
        reset_events!(insertion_lengths, flags.mapping_metrics);
        reset_events!(deletion_lengths, flags.mapping_metrics);
        self.reset_read_summaries();
    }

    fn reset_read_summaries(&mut self) {
        self.insertion_sequences.clear();
        self.left_clip_sequences.clear();
        self.right_clip_sequences.clear();
        self.start_clip_sequences.clear();
        self.end_clip_sequences.clear();
        self.circularising_min_overlaps.clear();
        self.circularising_insert_sizes.clear();
        self.all_proper_insert_sizes.clear();
        self.circularising_reads_count = 0;
        self.circularising_inserts_count = 0;
        self.contig_end_unmapped_mates = 0;
        self.contig_end_mates_mapped_on_another_contig = 0;
        self.clean_reads_count = 0;
        self.circularising_confirmed = false;
    }

    /// Get the reference length (number of positions in arrays).
    #[inline]
    pub fn ref_length(&self) -> usize {
        self.primary_reads.len()
    }

    /// Calculate what percentage of the reference has at least 1x coverage.
    ///
    /// # Returns
    /// Percentage as a float (0.0 to 100.0)
    ///
    /// # Rust Concept - Iterator chain:
    /// `.iter().filter(...).count()` is like Python's:
    /// `sum(1 for x in self.primary_reads if x > 0)`
    #[inline]
    pub fn coverage_percentage(&self) -> f64 {
        // Count how many positions have at least 1 primary read
        let covered_bp = self.primary_reads.iter().filter(|&&x| x > 0).count();
        // Convert to percentage
        (covered_bp as f64 / self.ref_length() as f64) * 100.0
    }

    /// Finalize phagetermini strand arrays based on sequencing type.
    ///
    /// During processing, we track read starts/ends separately by strand.
    /// At the end, we combine them differently based on the sequencing type:
    ///
    /// - **Short reads**: For paired-end short reads, the 5' end of read1 (+ strand)
    ///   represents the true fragment start, and the 5' end of read2 (- strand)
    ///   represents the true fragment end.
    ///
    /// - **Long reads**: Both strands contribute equally, so we sum them.
    ///
    /// # Rust Concept - `std::mem::swap`:
    /// Efficiently exchanges the contents of two variables without copying.
    /// This is O(1) - just swaps pointers, doesn't copy 50,000 elements!
    pub fn finalize_strands(&mut self, seq_type: SequencingType) {
        match seq_type {
            SequencingType::ShortPaired | SequencingType::ShortSingle => {
                // Short reads: starts from + strand, ends from - strand
                // swap() is O(1) - just exchanges the Vec pointers
                std::mem::swap(&mut self.reads_starts, &mut self.start_plus);
                std::mem::swap(&mut self.reads_ends, &mut self.end_minus);
            }
            SequencingType::Long => {
                for i in 0..self.ref_length() {
                    self.reads_starts[i] = self.start_plus[i] + self.start_minus[i];
                    self.reads_ends[i] = self.end_plus[i] + self.end_minus[i];
                }
            }
        }
    }

    /// Compute mean coverage across all positions.
    /// Returns the average of primary_reads as f64.
    pub fn coverage_mean(&self) -> f64 {
        if self.primary_reads.is_empty() {
            0.0
        } else {
            self.primary_reads.iter().sum::<u64>() as f64 / self.primary_reads.len() as f64
        }
    }

    /// Compute median coverage across all positions.
    /// Returns the middle value of sorted primary_reads as f64.
    pub fn coverage_median(&self) -> f64 {
        if self.primary_reads.is_empty() {
            0.0
        } else {
            let mut sorted: Vec<u64> = self.primary_reads.clone();
            sorted.sort_unstable();
            sorted[sorted.len() / 2] as f64
        }
    }

    /// Compute trimmed mean coverage (trim `trim_fraction` from both sides).
    /// For example, trim_fraction=0.05 trims the bottom and top 5%.
    pub fn coverage_trimmed_mean(&self, trim_fraction: f64) -> f64 {
        if self.primary_reads.is_empty() {
            return 0.0;
        }
        let mut sorted: Vec<u64> = self.primary_reads.clone();
        sorted.sort_unstable();
        let n = sorted.len();
        let trim = (n as f64 * trim_fraction) as usize;
        let trimmed = &sorted[trim..n.saturating_sub(trim)];
        if trimmed.is_empty() {
            0.0
        } else {
            trimmed.iter().sum::<u64>() as f64 / trimmed.len() as f64
        }
    }

    /// Preserve the existing upper-median and trim rules, sorting only once.
    pub fn coverage_median_and_trimmed_mean(&self, trim_fraction: f64) -> (f64, f64) {
        if self.primary_reads.is_empty() {
            return (0.0, 0.0);
        }
        let mut sorted = self.primary_reads.clone();
        sorted.sort_unstable();
        let n = sorted.len();
        let median = sorted[n / 2] as f64;
        let trim = (n as f64 * trim_fraction) as usize;
        let trimmed = &sorted[trim..n.saturating_sub(trim)];
        let mean = if trimmed.is_empty() {
            0.0
        } else {
            trimmed.iter().sum::<u64>() as f64 / trimmed.len() as f64
        };
        (median, mean)
    }

    /// Compute dominant mismatch base per position.
    /// Returns Vec of (base_char, percentage_x10) for each position.
    /// base_char: b'A', b'C', b'G', b'T' or 0 if no mismatches.
    /// percentage_x10: prevalence × 1000 relative to primary_reads (e.g., 35 = 3.5%)
    /// Only includes positions where prevalence >= threshold.
    pub fn compute_dominant_mismatch_bases(
        &self,
        primary_reads: &[u64],
        threshold: f64,
    ) -> Vec<(u8, i32)> {
        self.mismatch_base_counts
            .iter()
            .enumerate()
            .map(|(pos, counts)| {
                let total: u32 = counts.iter().sum();
                if total == 0 {
                    return (0, 0);
                }
                let (max_idx, &max_count) =
                    counts.iter().enumerate().max_by_key(|(_, &c)| c).unwrap();
                let total_reads = if pos < primary_reads.len() {
                    primary_reads[pos]
                } else {
                    0
                };
                if total_reads == 0 {
                    return (0, 0);
                }
                let prevalence = max_count as f64 / total_reads as f64;
                if prevalence < threshold {
                    return (0, 0);
                }
                let base = match max_idx {
                    0 => b'A',
                    1 => b'C',
                    2 => b'G',
                    3 => b'T',
                    _ => 0,
                };
                let percentage_x10 = (prevalence * crate::types::METADATA_PREVALENCE_SCALE) as i32;
                (base, percentage_x10)
            })
            .collect()
    }

    /// Compute dominant sequence per position from a sparse HashMap.
    /// Returns HashMap<usize, (String, i32)> mapping position -> (sequence, percentage_x10)
    /// Prevalence is relative to primary_reads (total reads at that position).
    /// Only includes positions where prevalence >= threshold.
    pub fn compute_dominant_sequences(
        seqs: &HashMap<usize, HashMap<Vec<u8>, u32>>,
        primary_reads: &[u64],
        threshold: f64,
    ) -> HashMap<usize, (String, i32)> {
        seqs.iter()
            .filter_map(|(&pos, seq_counts)| {
                let (dom_seq, &max_count) = seq_counts.iter().max_by_key(|(_, &c)| c).unwrap();
                let total_reads = if pos < primary_reads.len() {
                    primary_reads[pos]
                } else {
                    0
                };
                if total_reads == 0 {
                    return None;
                }
                let prevalence = max_count as f64 / total_reads as f64;
                if prevalence < threshold {
                    return None;
                }
                let percentage_x10 = (prevalence * crate::types::METADATA_PREVALENCE_SCALE) as i32;
                let seq_str = String::from_utf8_lossy(dom_seq).into_owned();
                Some((pos, (seq_str, percentage_x10)))
            })
            .collect()
    }
}
