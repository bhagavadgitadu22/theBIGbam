//! Phage packaging mechanism classification and terminal repeat detection.

/// Peak area for phage termini detection.
/// Represents a merged region of nearby positions with significant signal.
#[derive(Clone, Debug)]
pub struct PeakArea {
    /// First position of the merged area
    pub start_pos: i32,
    /// Last position of the merged area
    pub end_pos: i32,
    /// Position with highest SPC (read starts + read ends)
    pub center_pos: i32,
    /// Total SPC (sum of read_starts + read_ends in area)
    pub total_spc: u32,
    /// Coverage at center position
    pub coverage: u32,
    /// Tau value at center position
    pub tau: f64,
    /// Number of positions merged into this area
    pub number_peaks: u32,
    /// Sum of pre-filtered clippings used for filtering
    pub sum_clippings: u64,
    /// Poisson test p-value (peak significance)
    pub pvalue: f64,
    /// Bonferroni-adjusted p-value
    pub adjusted_pvalue: f64,
    /// Whether this area passed the Poisson significance test
    pub passed_poisson_test: bool,
    /// Whether this area passed the clipping excess test
    pub passed_clipping_test: bool,
    /// Global clipped ratio for this contig/sample
    pub clipped_ratio: f64,
    /// Expected clippings (threshold from statistical test)
    pub expected_clippings: f64,
    /// Expected SPC from Poisson test (lambda_w)
    pub expected_spc: f64,
    /// Size of the area (distance between start_pos and end_pos + 1)
    pub size: i32,
    /// Median clipping length within this area (for diagnostics)
    pub median_clippings: f64,
}

/// Configuration for phage termini detection.
#[derive(Clone, Copy)]
pub struct PhageTerminiConfig {
    /// Minimum aligned fraction to evaluate the phage termini
    pub min_aligned_fraction: i32,
    /// Minimum identity (%) for considering duplications as DTR/ITR
    pub min_identity_dtr: i32,
    /// Maximum distance (bp) from reference ends for duplication regions to be considered valid.
    /// Duplications must have one region starting within this distance from position 1
    /// and the other region ending within this distance from the contig end.
    pub max_distance_duplication: i32,
    /// Minimum clipping length to count a clip as "real" for phagetermini.
    /// Reads with clips shorter than this are treated as clean (near-match).
    pub min_clipping_length: u32,
    /// Minimum event count to consider a signal significant (applies to both peaks and clippings)
    pub min_events: i32,
    /// Minimum frequence of events to consider a signal significant (applies to both peaks and clippings)
    pub min_frequency: f64,
    /// Maximum distance (bp) between peaks to merge them
    pub max_distance_peaks: i32,
    /// Significance threshold for Poisson and clipping test (p-value threshold)
    /// Lower values are more stringent (require higher confidence that peak is real terminus)
    pub threshold_significance: f64,
}

impl Default for PhageTerminiConfig {
    fn default() -> Self {
        Self {
            min_aligned_fraction: 90,
            min_identity_dtr: 90,
            max_distance_duplication: 100,
            min_clipping_length: 5,
            min_events: 10,
            min_frequency: 0.1, // 10% of coverage
            max_distance_peaks: 20,
            threshold_significance: 0.05, // 95% confidence interval
        }
    }
}

/// DTR region info for distance calculations.
/// first_start/first_end: positions of the first (kept) duplicated region
/// second_start/second_end: positions of the second (zeroed) duplicated region
#[derive(Clone, Debug)]
pub struct DtrRegion {
    pub first_start: i32,
    pub first_end: i32,
    pub second_start: i32,
    pub second_end: i32,
    /// true = DTR (direct), false = ITR (inverted)
    pub is_direct: bool,
}

mod areas;
mod classification;
mod repeats;

pub use areas::filter_and_merge_to_areas_with_diagnostics;
pub use classification::classify_packaging_areas;
pub use repeats::is_valid_terminal_repeat;

#[cfg(test)]
mod repeat_bounds_tests {
    use super::*;
    use crate::types::RepeatsData;

    #[test]
    fn terminal_repeats_must_fit_the_contig_in_both_orientations() {
        let mut repeat = RepeatsData {
            contig_name: "a".into(),
            position1: 1,
            position2: 2,
            position1prime: 9,
            position2prime: 10,
            pident: 100.0,
            is_direct: true,
        };
        assert!(is_valid_terminal_repeat(&repeat, 10, 1));
        repeat.position1prime = 10;
        repeat.position2prime = 9;
        assert!(is_valid_terminal_repeat(&repeat, 10, 1));
        repeat.position1prime = 11;
        assert!(!is_valid_terminal_repeat(&repeat, 10, 1));
        repeat.position1prime = 10;
        repeat.position1 = 0;
        assert!(!is_valid_terminal_repeat(&repeat, 10, 1));
    }

    #[test]
    fn clipping_confirmation_ignores_repeat_coordinates_outside_arrays() {
        let invalid = DtrRegion {
            first_start: 1,
            first_end: 2,
            second_start: 7,
            second_end: 8,
            is_direct: true,
        };
        let zeros = [0u64; 4];
        let (starts, ends) = filter_and_merge_to_areas_with_diagnostics(
            &zeros,
            &zeros,
            &zeros,
            &zeros,
            &zeros,
            &zeros,
            0.0,
            &PhageTerminiConfig::default(),
            8,
            false,
            &[invalid],
        );
        assert!(starts.is_empty());
        assert!(ends.is_empty());
    }
}
