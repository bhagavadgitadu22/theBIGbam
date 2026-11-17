//! Peak detection, clipping tests, and area merging.

use super::repeats::circular_distance;
use super::{DtrRegion, PeakArea, PhageTerminiConfig};
use statrs::distribution::{ContinuousCDF, DiscreteCDF, Normal, Poisson};

/// Statistical test for excess clippings.
/// Returns (passes_test, expected_clippings).
fn is_area_clipping_acceptable(
    total_spc: u64,
    sum_clippings: u64,
    clipped_ratio: f64,
    threshold_significance: f64,
) -> (bool, f64) {
    let expected_clippings = clipped_ratio * total_spc as f64;

    if sum_clippings == 0 {
        return (true, expected_clippings);
    }

    if (sum_clippings as f64) <= expected_clippings {
        return (true, expected_clippings);
    }

    let std_err = expected_clippings.sqrt();
    if std_err == 0.0 {
        if sum_clippings > 0 {
            return (false, expected_clippings);
        }
        return (true, expected_clippings);
    }

    let z = (sum_clippings as f64 - expected_clippings) / std_err;

    let normal = Normal::new(0.0, 1.0).unwrap();
    let z_critical = normal.inverse_cdf(1.0 - threshold_significance);

    if z > z_critical {
        (false, expected_clippings)
    } else {
        (true, expected_clippings)
    }
}

/// Sum pre-filtered clippings within an area and max_distance_peaks of its edges.
/// Uses simple circular/linear distance - DTR deduplication happens at classification.
fn sum_prefiltered_clippings_for_area(
    area: &PeakArea,
    clippings: &[u64], // already pre-filtered (zeros = insignificant)
    max_distance_peaks: i32,
    genome_length: usize,
    circular: bool,
) -> u64 {
    let mut sum = 0u64;

    for (idx, &clips) in clippings.iter().enumerate() {
        if clips == 0 {
            continue;
        }

        let pos = (idx + 1) as i32; // 1-indexed

        // Check if position is within area bounds
        let in_area = pos >= area.start_pos && pos <= area.end_pos;

        // Check if position is within max_distance_peaks of area edges
        let dist_to_start = if circular {
            circular_distance(pos, area.start_pos, genome_length)
        } else {
            (pos - area.start_pos).abs()
        };
        let dist_to_end = if circular {
            circular_distance(pos, area.end_pos, genome_length)
        } else {
            (pos - area.end_pos).abs()
        };

        let near_area = dist_to_start <= max_distance_peaks || dist_to_end <= max_distance_peaks;

        if in_area || near_area {
            sum += clips;
        }
    }

    sum
}

/// Poisson significance test for merged peak areas.
///
/// For each window W, computes:
/// - λ_W = sum(coverage_reduced[i] * p_rate) for positions i in W
/// - p-value = P(X >= observed | Poisson(λ_W))  (survival function)
/// - adjusted p-value = p-value * K (Bonferroni, K = number of areas tested)
///
/// Areas with adjusted_pvalue > 0.05 have `passed_poisson_test` set to false.
fn poisson_test_areas(
    areas: &mut [PeakArea],
    spc_array: &[u64], // reads_starts or reads_ends
    coverage_reduced: &[u64],
    genome_length: usize,
    circular: bool,
    threshold_significance: f64,
) {
    if areas.is_empty() {
        return;
    }

    // Compute background rate: p = sum(spc) / sum(coverage_reduced)
    let total_spc: f64 = spc_array.iter().sum::<u64>() as f64;
    let total_cov: f64 = coverage_reduced.iter().sum::<u64>() as f64;
    if total_cov == 0.0 || total_spc == 0.0 {
        return;
    }
    let p_rate = total_spc / total_cov;

    let k = areas.len() as f64; // number of windows for Bonferroni

    for area in areas.iter_mut() {
        test_peak_area(
            area,
            coverage_reduced,
            genome_length,
            circular,
            p_rate,
            k,
            threshold_significance,
        );
    }
}

/// Filter positions and merge nearby ones into peak areas, returning ALL areas with metadata.
///
/// This implements:
/// 1. Position Filtering: SPC >= 0.1*coverage_reduced AND SPC >= min_events
/// 2. Peak Merging: merge nearby positions into areas (DTR-aware)
/// 3. Clipping Pre-filter: identify significant clipping positions
/// 4. Area Clipping Aggregation: sum pre-filtered clippings for each area
/// 5. Statistical Test: filter areas with excess clippings
///
/// Returns ALL areas (both passed and discarded).
/// Each area has `passed_poisson_test` and `passed_clipping_test` set to indicate filtering results.
/// Sets filtering metadata on each area (sum_clippings, expected_clippings, clipped_ratio)
pub fn filter_and_merge_to_areas_with_diagnostics(
    reads_starts: &[u64],
    reads_ends: &[u64],
    left_clippings: &[u64],
    right_clippings: &[u64],
    coverage_reduced: &[u64],
    primary_reads: &[u64],
    clipped_ratio: f64,
    config: &PhageTerminiConfig,
    genome_length: usize,
    circular: bool,
    dtr_regions: &[DtrRegion],
) -> (Vec<PeakArea>, Vec<PeakArea>) {
    let min_frequency = config.min_frequency;
    let min_events = config.min_events as u64;
    let max_distance_peaks = config.max_distance_peaks;
    let threshold_significance = config.threshold_significance;

    let (mut start_areas, mut end_areas) = initial_peak_areas(
        reads_starts,
        reads_ends,
        coverage_reduced,
        min_frequency,
        min_events,
        max_distance_peaks,
        genome_length,
        circular,
    );

    // Step 2b: Poisson peak significance test
    poisson_test_areas(
        &mut start_areas,
        reads_starts,
        coverage_reduced,
        genome_length,
        circular,
        threshold_significance,
    );
    poisson_test_areas(
        &mut end_areas,
        reads_ends,
        coverage_reduced,
        genome_length,
        circular,
        threshold_significance,
    );

    let mut left_clippings_filtered =
        filter_clippings(left_clippings, primary_reads, min_events, min_frequency);
    let mut right_clippings_filtered =
        filter_clippings(right_clippings, primary_reads, min_events, min_frequency);

    // Step 3b: DTR both-copies confirmation
    // In a circular assembly with DTRs, boundary clippings are artifacts (reads
    // can't extend past the contig edge). Real biological clippings appear at
    // both DTR copies; artifacts appear at only one. Zero any clipping that
    // lacks a counterpart at the equivalent position in the other copy.
    confirm_dtr_clippings(
        dtr_regions,
        genome_length,
        &mut left_clippings_filtered,
        &mut right_clippings_filtered,
    );

    // Step 4-5: Area Left Clipping Aggregation + Statistical Test for starts
    // Update each area with filtering metadata and kept status
    update_area_clippings(
        &mut start_areas,
        &left_clippings_filtered,
        max_distance_peaks,
        genome_length,
        circular,
        clipped_ratio,
        threshold_significance,
    );
    update_area_clippings(
        &mut end_areas,
        &right_clippings_filtered,
        max_distance_peaks,
        genome_length,
        circular,
        clipped_ratio,
        threshold_significance,
    );

    (start_areas, end_areas)
}

/// Merge filtered positions into peak areas based on proximity.
fn merge_positions_to_areas(
    filtered_positions: &[(i32, u64)], // (pos, spc)
    reads_starts: &[u64],
    reads_ends: &[u64],
    coverage_reduced: &[u64],
    max_distance_peaks: i32,
    genome_length: usize,
    circular: bool,
) -> Vec<PeakArea> {
    if filtered_positions.is_empty() {
        return Vec::new();
    }

    // Sort by position
    let mut positions: Vec<(i32, u64)> = filtered_positions.to_vec();
    positions.sort_by_key(|(pos, _)| *pos);

    let mut areas: Vec<PeakArea> = Vec::new();

    // Start first area
    let (first_pos, first_spc) = positions[0];
    let mut current = PeakAccumulator::new(first_pos, first_spc);

    for &(pos, spc) in positions.iter().skip(1) {
        let dist = if circular {
            circular_distance(current.end, pos, genome_length)
        } else {
            (current.end - pos).abs()
        };

        if dist <= max_distance_peaks {
            current.extend(pos, spc);
        } else {
            // Finalize current area and start new one
            areas.push(build_peak_area(
                &current,
                reads_starts,
                reads_ends,
                coverage_reduced,
            ));

            // Start new area
            current = PeakAccumulator::new(pos, spc);
        }
    }

    areas.push(build_peak_area(
        &current,
        reads_starts,
        reads_ends,
        coverage_reduced,
    ));

    // Handle circular wrap-around merge
    merge_circular_boundary(&mut areas, circular, genome_length, max_distance_peaks);

    areas
}

fn filter_positions(
    reads: &[u64],
    coverage_reduced: &[u64],
    min_frequency: f64,
    min_events: u64,
) -> Vec<(i32, u64)> {
    let mut positions: Vec<(i32, u64)> = Vec::new();
    for (idx, &spc) in reads.iter().enumerate() {
        if spc == 0 {
            continue;
        }
        let pos = (idx + 1) as i32;
        let cov = coverage_reduced.get(idx).copied().unwrap_or(0);

        let local_threshold = (cov as f64 * min_frequency) as u64;
        if spc < local_threshold || spc < min_events {
            continue;
        }

        positions.push((pos, spc));
    }
    positions
}

fn filter_clippings(
    clippings: &[u64],
    primary_reads: &[u64],
    min_events: u64,
    min_frequency: f64,
) -> Vec<u64> {
    let mut filtered: Vec<u64> = clippings.to_vec();
    for (idx, clips) in filtered.iter_mut().enumerate() {
        if *clips < min_events {
            *clips = 0;
            continue;
        }
        let prim = primary_reads.get(idx).copied().unwrap_or(0);
        let threshold = (prim as f64 * min_frequency) as u64;
        if *clips < threshold {
            *clips = 0;
        }
    }
    filtered
}

fn confirm_dtr_clippings(
    dtr_regions: &[DtrRegion],
    genome_length: usize,
    left_clippings_filtered: &mut Vec<u64>,
    right_clippings_filtered: &mut Vec<u64>,
) {
    for dtr in dtr_regions {
        if !dtr.is_direct {
            continue; // Only DTR, not ITR
        }

        // Repeat coordinates are 1-based and must fit both clipping arrays.
        let limit = genome_length
            .min(left_clippings_filtered.len())
            .min(right_clippings_filtered.len());
        if [
            dtr.first_start,
            dtr.first_end,
            dtr.second_start,
            dtr.second_end,
        ]
        .iter()
        .any(|&p| p < 1 || p as usize > limit)
        {
            continue;
        }

        let gl = genome_length as i32;

        // Snapshot to avoid cascade: zeroing copy A shouldn't cause copy B
        // to fail the check too.
        let left_snapshot = left_clippings_filtered.clone();
        let right_snapshot = right_clippings_filtered.clone();

        confirm_repeat_copy(
            dtr.first_start,
            dtr.first_end,
            dtr.second_start,
            gl,
            &left_snapshot,
            &right_snapshot,
            left_clippings_filtered,
            right_clippings_filtered,
        );
        confirm_repeat_copy(
            dtr.second_start,
            dtr.second_end,
            dtr.first_start,
            gl,
            &left_snapshot,
            &right_snapshot,
            left_clippings_filtered,
            right_clippings_filtered,
        );
    }
}

fn update_area_clippings(
    areas: &mut [PeakArea],
    clippings: &[u64],
    max_distance_peaks: i32,
    genome_length: usize,
    circular: bool,
    clipped_ratio: f64,
    threshold_significance: f64,
) {
    for area in areas {
        let sum_clips = sum_prefiltered_clippings_for_area(
            area,
            clippings,
            max_distance_peaks,
            genome_length,
            circular,
        );
        let (passes, expected_clippings) = is_area_clipping_acceptable(
            area.total_spc as u64,
            sum_clips,
            clipped_ratio,
            threshold_significance,
        );

        area.sum_clippings = sum_clips;
        area.clipped_ratio = clipped_ratio;
        area.expected_clippings = expected_clippings;
        area.passed_clipping_test = passes;
    }
}

fn expected_window_spc(
    area: &PeakArea,
    coverage_reduced: &[u64],
    p_rate: f64,
    genome_length: usize,
    circular: bool,
) -> f64 {
    if circular {
        // In circular mode, use the minimal-distance path between start_pos and end_pos
        let lo = area.start_pos.min(area.end_pos);
        let hi = area.start_pos.max(area.end_pos);
        let lo_idx = (lo - 1) as usize;
        let hi_idx = (hi - 1) as usize;

        // Path A (direct): lo_idx..=hi_idx — spans (hi - lo + 1) positions
        let direct_span = hi_idx - lo_idx + 1;
        // Path B (wrap): 0..=lo_idx + hi_idx..genome_length — spans (genome_length - direct_span + 2) positions
        let wrap_span = genome_length - direct_span + 2;

        if direct_span <= wrap_span {
            (lo_idx..=hi_idx.min(genome_length - 1))
                .map(|i| coverage_reduced.get(i).copied().unwrap_or(0) as f64 * p_rate)
                .sum::<f64>()
        } else {
            let part1: f64 = (0..=lo_idx)
                .map(|i| coverage_reduced.get(i).copied().unwrap_or(0) as f64 * p_rate)
                .sum();
            let part2: f64 = (hi_idx..genome_length)
                .map(|i| coverage_reduced.get(i).copied().unwrap_or(0) as f64 * p_rate)
                .sum();
            part1 + part2
        }
    } else {
        // Linear: use min/max so order doesn't matter
        let start_idx = (area.start_pos.min(area.end_pos) - 1) as usize;
        let end_idx = (area.start_pos.max(area.end_pos) - 1) as usize;
        (start_idx..=end_idx.min(genome_length - 1))
            .map(|i| coverage_reduced.get(i).copied().unwrap_or(0) as f64 * p_rate)
            .sum::<f64>()
    }
}

fn build_peak_area(
    current: &PeakAccumulator,
    reads_starts: &[u64],
    reads_ends: &[u64],
    coverage_reduced: &[u64],
) -> PeakArea {
    let idx = (current.center - 1) as usize;
    let cov = coverage_reduced.get(idx).copied().unwrap_or(0) as u32;
    let starts = reads_starts.get(idx).copied().unwrap_or(0);
    let ends = reads_ends.get(idx).copied().unwrap_or(0);
    let tau = if cov > 0 {
        (starts + ends) as f64 / cov as f64
    } else {
        0.0
    };

    // Store positions
    PeakArea {
        start_pos: current.start,
        end_pos: current.end,
        center_pos: current.center,
        total_spc: current.total_spc as u32,
        coverage: cov,
        tau,
        number_peaks: current.number_peaks,
        sum_clippings: 0,           // Will be set later in filter step
        pvalue: 1.0,                // Will be set by poisson_test_areas
        adjusted_pvalue: 1.0,       // Will be set by poisson_test_areas
        passed_poisson_test: true,  // Will be set by poisson_test_areas
        passed_clipping_test: true, // Will be set later in filter step
        clipped_ratio: 0.0,         // Will be set later in filter step
        expected_clippings: 0.0,    // Will be set later in filter step
        expected_spc: 0.0,          // Will be set by poisson_test_areas
        size: 0,                    // Will be set by poisson_test_areas
        median_clippings: 0.0,      // Will be set later
    }
}

fn merge_circular_boundary(
    areas: &mut Vec<PeakArea>,
    circular: bool,
    genome_length: usize,
    max_distance_peaks: i32,
) {
    if circular && areas.len() > 1 {
        let last = areas.len() - 1;
        let distance = circular_distance(areas[last].end_pos, areas[0].start_pos, genome_length);
        if distance <= max_distance_peaks {
            let merged = boundary_peak(&areas[0], &areas[last]);
            areas.pop();
            areas[0] = merged;
        }
    }
}

fn test_peak_area(
    area: &mut PeakArea,
    coverage_reduced: &[u64],
    genome_length: usize,
    circular: bool,
    p_rate: f64,
    k: f64,
    threshold_significance: f64,
) {
    // Compute size from area positions
    let dist = if circular {
        circular_distance(area.start_pos, area.end_pos, genome_length)
    } else {
        (area.start_pos - area.end_pos).abs()
    };
    area.size = dist + 1;

    // Compute expected λ_W = sum(coverage_reduced[i] * p_rate) for positions in window
    let lambda_w = expected_window_spc(area, coverage_reduced, p_rate, genome_length, circular);

    // Store expected SPC (lambda_w) on the area
    area.expected_spc = lambda_w;

    if lambda_w <= 0.0 {
        area.pvalue = 1.0;
        area.adjusted_pvalue = 1.0;
        area.passed_poisson_test = false;
        return;
    }

    let observed = area.total_spc as u64;

    // P(X >= observed) = 1 - P(X <= observed - 1) = 1 - CDF(observed - 1)
    // For observed == 0, p-value = 1.0
    let pvalue = if observed == 0 {
        1.0
    } else if let Ok(poisson) = Poisson::new(lambda_w) {
        1.0 - poisson.cdf(observed - 1)
    } else {
        1.0
    };

    let adjusted = (pvalue * k).min(1.0);
    area.pvalue = pvalue;
    area.adjusted_pvalue = adjusted;

    if adjusted > threshold_significance {
        area.passed_poisson_test = false;
    }
}

fn initial_peak_areas(
    reads_starts: &[u64],
    reads_ends: &[u64],
    coverage_reduced: &[u64],
    min_frequency: f64,
    min_events: u64,
    max_distance_peaks: i32,
    genome_length: usize,
    circular: bool,
) -> (Vec<PeakArea>, Vec<PeakArea>) {
    let filtered_start_positions =
        filter_positions(reads_starts, coverage_reduced, min_frequency, min_events);
    let filtered_end_positions =
        filter_positions(reads_ends, coverage_reduced, min_frequency, min_events);

    // Step 2: Peak Merging into areas
    let start_areas = merge_positions_to_areas(
        &filtered_start_positions,
        reads_starts,
        reads_ends,
        coverage_reduced,
        max_distance_peaks,
        genome_length,
        circular,
    );

    let end_areas = merge_positions_to_areas(
        &filtered_end_positions,
        reads_starts,
        reads_ends,
        coverage_reduced,
        max_distance_peaks,
        genome_length,
        circular,
    );

    (start_areas, end_areas)
}

fn confirm_repeat_copy(
    source_start: i32,
    source_end: i32,
    target_start: i32,
    gl: i32,
    left_snapshot: &[u64],
    right_snapshot: &[u64],
    left_clippings_filtered: &mut [u64],
    right_clippings_filtered: &mut [u64],
) {
    for p in source_start..=source_end {
        let q = target_start + (p - source_start);
        if q < 1 || q > gl {
            continue;
        }
        let pi = (p - 1) as usize;
        let qi = (q - 1) as usize;
        if left_snapshot[pi] > 0 && left_snapshot[qi] == 0 {
            left_clippings_filtered[pi] = 0;
        }
        if right_snapshot[pi] > 0 && right_snapshot[qi] == 0 {
            right_clippings_filtered[pi] = 0;
        }
    }
}

fn boundary_peak(first: &PeakArea, last: &PeakArea) -> PeakArea {
    let merged_total_spc = first.total_spc + last.total_spc;
    let merged_number_peaks = first.number_peaks + last.number_peaks;
    let (merged_center, merged_cov, merged_tau) = if first.total_spc >= last.total_spc {
        (first.center_pos, first.coverage, first.tau)
    } else {
        (last.center_pos, last.coverage, last.tau)
    };

    PeakArea {
        start_pos: last.start_pos,
        end_pos: first.end_pos,
        center_pos: merged_center,
        total_spc: merged_total_spc,
        coverage: merged_cov,
        tau: merged_tau,
        number_peaks: merged_number_peaks,
        sum_clippings: 0,
        pvalue: 1.0,
        adjusted_pvalue: 1.0,
        passed_poisson_test: true,
        passed_clipping_test: true,
        clipped_ratio: 0.0,
        expected_clippings: 0.0,
        expected_spc: 0.0,
        size: 0,
        median_clippings: 0.0,
    }
}

struct PeakAccumulator {
    start: i32,
    end: i32,
    center: i32,
    max_spc: u64,
    total_spc: u64,
    number_peaks: u32,
}
impl PeakAccumulator {
    fn extend(&mut self, pos: i32, spc: u64) {
        // Extend current area
        self.end = pos;
        self.total_spc += spc;
        self.number_peaks += 1;
        if spc > self.max_spc {
            self.max_spc = spc;
            self.center = pos;
        }
    }

    fn new(position: i32, spc: u64) -> Self {
        Self {
            start: position,
            end: position,
            center: position,
            max_spc: spc,
            total_spc: spc,
            number_peaks: 1,
        }
    }
}
