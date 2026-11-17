//! Repeat bounds and repeat-aware coordinate equivalence.

use super::{DtrRegion, PeakArea};
use crate::types::RepeatsData;

/// Calculate circular distance between two positions.
pub(super) fn circular_distance(pos1: i32, pos2: i32, genome_length: usize) -> i32 {
    let gl = genome_length as i32;
    let dist_forward = if pos2 >= pos1 {
        pos2 - pos1
    } else {
        (gl - pos1) + pos2
    };
    let dist_backward = if pos1 >= pos2 {
        pos1 - pos2
    } else {
        (gl - pos2) + pos1
    };
    dist_forward.min(dist_backward)
}

/// Check if a repeat is valid for phage termini analysis.
/// A valid repeat must have:
/// - One region starting within max_distance from position 1 (beginning)
/// - The other region ending within max_distance from contig_length (end)
pub fn is_valid_terminal_repeat(
    dup: &RepeatsData,
    contig_length: usize,
    max_distance: i32,
) -> bool {
    if [
        dup.position1,
        dup.position2,
        dup.position1prime,
        dup.position2prime,
    ]
    .iter()
    .any(|&p| p < 1 || p as usize > contig_length)
    {
        return false;
    }
    let first_start = dup.position1.min(dup.position2);
    let first_end = dup.position1.max(dup.position2);
    let second_start = dup.position1prime.min(dup.position2prime);
    let second_end = dup.position1prime.max(dup.position2prime);

    let contig_end = contig_length as i32;

    // Check if first region is at beginning and second region is at end
    let first_at_start = first_start <= max_distance;
    let second_at_end = second_end >= (contig_end - max_distance);

    // Check the reverse: first at end, second at beginning
    let first_at_end = first_end >= (contig_end - max_distance);
    let second_at_start = second_start <= max_distance;

    (first_at_start && second_at_end) || (first_at_end && second_at_start)
}

/// Translate a position from second DTR region to first DTR region.
/// Only applies to DTR (direct), not ITR (inverted).
/// Returns the translated position (or original if not in a DTR second region).
fn translate_to_first_dtr_region(pos: i32, dtr_regions: &[DtrRegion]) -> i32 {
    for dtr in dtr_regions {
        // Only translate for DTR (direct), not ITR (inverted)
        if !dtr.is_direct {
            continue;
        }
        // Check if pos is in second region
        if pos >= dtr.second_start && pos <= dtr.second_end {
            return dtr.first_start + pos - dtr.second_start;
        }
    }
    // Not in any DTR second region, return as-is
    pos
}

/// Check if positions are in ITR regions: one in first, other in second.
/// Returns Some(repeat_size) if this is an ITR configuration, None otherwise.
pub(super) fn check_itr_configuration(
    pos1: i32,
    pos2: i32,
    dtr_regions: &[DtrRegion],
) -> Option<i32> {
    for dtr in dtr_regions {
        // Only check ITR regions (is_direct = false)
        if dtr.is_direct {
            continue;
        }

        let in_first_1 = pos1 >= dtr.first_start && pos1 <= dtr.first_end;
        let in_second_1 = pos1 >= dtr.second_start && pos1 <= dtr.second_end;
        let in_first_2 = pos2 >= dtr.first_start && pos2 <= dtr.first_end;
        let in_second_2 = pos2 >= dtr.second_start && pos2 <= dtr.second_end;

        // One position in first ITR region, other in second ITR region
        if (in_first_1 && in_second_2) || (in_second_1 && in_first_2) {
            let repeat_size = dtr.first_end - dtr.first_start + 1;
            return Some(repeat_size);
        }
    }
    None
}

/// Combine duplication status from start and end peaks.
/// Returns Some(true) if all in DTR, Some(false) if all in ITR, None otherwise.
pub(super) fn combine_duplication_status(
    starts_status: Option<bool>,
    ends_status: Option<bool>,
    has_starts: bool,
    has_ends: bool,
) -> Option<bool> {
    match (starts_status, ends_status, has_starts, has_ends) {
        // Both have same status
        (Some(true), Some(true), _, _) => Some(true), // All DTR
        (Some(false), Some(false), _, _) => Some(false), // All ITR
        // Only one side has peaks - use that status
        (s, _, true, false) => s,
        (_, s, false, true) => s,
        // Mixed or no peaks
        _ => None,
    }
}

/// Deduplicate peak areas that are DTR-equivalent and determine duplication status.
/// Groups areas by equivalence (using center_pos) and keeps the canonical (first region) position.
/// Only applies to DTR (direct repeats), not ITR (inverted repeats).
///
/// Returns (unique_areas, duplication_status):
/// - unique_areas: areas with center_pos translated to first region
/// - duplication_status: Some(true) if all in DTR, Some(false) if all in ITR, None otherwise
pub(super) fn deduplicate_dtr_equivalent_areas(
    areas: &[PeakArea],
    dtr_regions: &[DtrRegion],
    max_distance_peaks: i32,
) -> (Vec<PeakArea>, Option<bool>) {
    if areas.is_empty() {
        return (Vec::new(), None);
    }

    if dtr_regions.is_empty() {
        return (areas.to_vec(), None);
    }

    let mut unique: Vec<PeakArea> = Vec::new();
    let mut all_in_dtr = true;
    let mut all_in_itr = true;
    let mut any_in_repeat = false;

    for area in areas {
        let pos = area.center_pos;

        let (in_dtr, in_itr, in_repeat) = repeat_membership(pos, dtr_regions);
        any_in_repeat |= in_repeat;

        if !in_dtr {
            all_in_dtr = false;
        }
        if !in_itr {
            all_in_itr = false;
        }

        // Translate center_pos to canonical (first region) position - only for DTR
        let canonical_pos = translate_to_first_dtr_region(pos, dtr_regions);

        // Check if this canonical position already exists (within tolerance)
        let is_duplicate = unique
            .iter()
            .any(|existing| (existing.center_pos - canonical_pos).abs() <= max_distance_peaks);

        if !is_duplicate {
            // Store area with canonical position for correct distance calculation
            let mut translated_area = area.clone();
            translated_area.center_pos = canonical_pos;
            unique.push(translated_area);
        }
    }

    // Determine duplication status
    let status = duplication_status(any_in_repeat, all_in_dtr, all_in_itr);

    (unique, status)
}

fn repeat_membership(pos: i32, dtr_regions: &[DtrRegion]) -> (bool, bool, bool) {
    let mut in_repeat = false;
    let mut in_dtr = false;
    let mut in_itr = false;

    for dtr in dtr_regions {
        let in_first = pos >= dtr.first_start && pos <= dtr.first_end;
        let in_second = pos >= dtr.second_start && pos <= dtr.second_end;

        if in_first || in_second {
            in_repeat = true;
            if dtr.is_direct {
                in_dtr = true;
            } else {
                in_itr = true;
            }
        }
    }

    (in_dtr, in_itr, in_repeat)
}

fn duplication_status(any_in_repeat: bool, all_in_dtr: bool, all_in_itr: bool) -> Option<bool> {
    if !any_in_repeat {
        None
    } else if all_in_dtr && !all_in_itr {
        Some(true) // All in DTR
    } else if all_in_itr && !all_in_dtr {
        Some(false) // All in ITR
    } else {
        None // Mixed or unclear
    }
}
