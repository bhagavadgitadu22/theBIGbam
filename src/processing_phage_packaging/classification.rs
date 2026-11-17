//! Packaging classification and conversion of peak areas for storage.

use super::repeats::{
    check_itr_configuration, circular_distance, combine_duplication_status,
    deduplicate_dtr_equivalent_areas,
};
use super::{DtrRegion, PeakArea};
use crate::types::TerminusArea;

/// Convert PeakArea to TerminusArea for database storage.
fn peak_area_to_terminus_area(area: &PeakArea) -> TerminusArea {
    TerminusArea {
        start_pos: area.start_pos,
        end_pos: area.end_pos,
        center_pos: area.center_pos,
        total_spc: area.total_spc,
        coverage: area.coverage,
        tau: area.tau,
        number_peaks: area.number_peaks,
        pvalue: area.pvalue,
        adjusted_pvalue: area.adjusted_pvalue,
        passed_poisson_test: area.passed_poisson_test,
        passed_clipping_test: area.passed_clipping_test,
        sum_clippings: area.sum_clippings,
        clipped_ratio: area.clipped_ratio,
        expected_clippings: area.expected_clippings,
        expected_spc: area.expected_spc,
        size: area.size,
        median_clippings: area.median_clippings,
    }
}

/// Classify phage packaging mechanism based on peak areas.
/// Returns (mechanism, all_left_termini, all_right_termini, duplication_status, repeat_length).
///
/// DTR equivalence is handled here: areas from both DTR regions are received,
/// and we deduplicate equivalent areas to determine the "real" area count
/// for classification.
///
/// Classification uses only KEPT areas (those that passed filtering),
/// but ALL areas (kept and discarded) are returned for database storage.
///
/// `repeat_length` is the distance between start and end peak centers when there is
/// exactly 1 unique start and 1 unique end area, None otherwise.
pub fn classify_packaging_areas(
    start_areas: &[PeakArea],
    end_areas: &[PeakArea],
    genome_length: usize,
    circular: bool,
    dtr_regions: &[DtrRegion],
    max_distance_peaks: i32,
) -> (
    String,
    Vec<TerminusArea>,
    Vec<TerminusArea>,
    Option<bool>,
    Option<i32>,
    Vec<f64>,
    Vec<f64>,
) {
    // Filter to only kept areas for classification
    let kept_start_areas: Vec<&PeakArea> = start_areas
        .iter()
        .filter(|a| a.passed_poisson_test && a.passed_clipping_test)
        .collect();
    let kept_end_areas: Vec<&PeakArea> = end_areas
        .iter()
        .filter(|a| a.passed_poisson_test && a.passed_clipping_test)
        .collect();

    // Deduplicate DTR-equivalent areas from KEPT areas only
    let kept_start_clones: Vec<PeakArea> = kept_start_areas.iter().map(|&a| a.clone()).collect();
    let kept_end_clones: Vec<PeakArea> = kept_end_areas.iter().map(|&a| a.clone()).collect();
    let (unique_starts, starts_status) =
        deduplicate_dtr_equivalent_areas(&kept_start_clones, dtr_regions, max_distance_peaks);
    let (unique_ends, ends_status) =
        deduplicate_dtr_equivalent_areas(&kept_end_clones, dtr_regions, max_distance_peaks);

    // Use unique counts from KEPT areas for classification logic
    let mut repeat_length: Option<i32> = None;
    let mechanism = match (unique_starts.len(), unique_ends.len()) {
        (0, 0) => "No_packaging".to_string(),

        (1, 0) | (0, 1) => "PAC".to_string(),

        (1, 1) => classify_pair(
            &unique_starts[0],
            &unique_ends[0],
            genome_length,
            circular,
            dtr_regions,
            max_distance_peaks,
            &mut repeat_length,
        ),

        _ => "Unknown_packaging".to_string(),
    };

    // Return ALL areas (both kept and discarded) for database storage
    let all_left: Vec<TerminusArea> = start_areas.iter().map(peak_area_to_terminus_area).collect();
    let all_right: Vec<TerminusArea> = end_areas.iter().map(peak_area_to_terminus_area).collect();
    let dup_status = combine_duplication_status(
        starts_status,
        ends_status,
        !unique_starts.is_empty(),
        !unique_ends.is_empty(),
    );

    // Collect median clippings from kept termini
    let median_left: Vec<f64> = kept_start_areas
        .iter()
        .map(|a| a.median_clippings)
        .collect();
    let median_right: Vec<f64> = kept_end_areas.iter().map(|a| a.median_clippings).collect();

    (
        mechanism,
        all_left,
        all_right,
        dup_status,
        repeat_length,
        median_left,
        median_right,
    )
}

fn classify_pair(
    start: &PeakArea,
    end: &PeakArea,
    genome_length: usize,
    circular: bool,
    dtr_regions: &[DtrRegion],
    max_distance_peaks: i32,
    repeat_length: &mut Option<i32>,
) -> String {
    // Two unique areas - classify based on distance and order
    // Use center positions for classification
    let start_pos = start.center_pos;
    let end_pos = end.center_pos;

    // Calculate actual genomic distance (shortest path in circular)
    let distance = if circular {
        circular_distance(start_pos, end_pos, genome_length)
    } else {
        (start_pos - end_pos).abs()
    };

    // Store repeat_length as the distance between start and end peak centers
    *repeat_length = Some(distance);

    let genome_10pct = (genome_length as f64 * 0.1) as i32;

    // Determine order: which comes first going forward (clockwise in circular)
    let end_before_start =
        end_precedes_start(start_pos, end_pos, circular, genome_length, distance);

    // Check for ITR configuration
    let itr_config = if distance <= max_distance_peaks {
        check_itr_configuration(start_pos, end_pos, dtr_regions)
    } else {
        None
    };

    let suffix = if end_before_start { "_3'" } else { "_5'" };

    pair_label(
        itr_config,
        distance,
        max_distance_peaks,
        genome_10pct,
        suffix,
    )
}

fn end_precedes_start(
    start_pos: i32,
    end_pos: i32,
    circular: bool,
    genome_length: usize,
    distance: i32,
) -> bool {
    if circular {
        let gl = genome_length as i32;
        let forward_dist = if end_pos >= start_pos {
            end_pos - start_pos
        } else {
            (gl - start_pos) + end_pos
        };
        forward_dist != distance
    } else {
        end_pos < start_pos
    }
}

fn pair_label(
    itr_config: Option<i32>,
    distance: i32,
    max_distance_peaks: i32,
    genome_10pct: i32,
    suffix: &str,
) -> String {
    if let Some(repeat_size) = itr_config {
        if repeat_size <= 1000 {
            format!("ITR_short{}", suffix)
        } else if repeat_size <= genome_10pct {
            format!("ITR_long{}", suffix)
        } else {
            format!("ITR_outlier{}", suffix)
        }
    } else if distance < 2 {
        "COS".to_string()
    } else if distance <= max_distance_peaks {
        format!("COS{}", suffix)
    } else if distance <= 1000 {
        format!("DTR_short{}", suffix)
    } else if distance <= genome_10pct {
        format!("DTR_long{}", suffix)
    } else {
        format!("DTR_outlier{}", suffix)
    }
}
