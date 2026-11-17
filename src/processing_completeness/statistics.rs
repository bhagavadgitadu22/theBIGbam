//! Existing integer and floating median conventions used by quality metrics.

/// Compute median from a slice of u32 values. Returns 0 if empty.
pub(super) fn compute_median(lengths: &[u32]) -> i64 {
    if lengths.is_empty() {
        return 0;
    }
    let mut sorted = lengths.to_vec();
    sorted.sort_unstable();
    let mid = sorted.len() / 2;
    if sorted.len() % 2 == 0 {
        (sorted[mid - 1] as i64 + sorted[mid] as i64) / 2
    } else {
        sorted[mid] as i64
    }
}

/// Compute median from an i32 slice. Returns 0.0 if empty.
pub(super) fn median_i32(slice: &[i32]) -> f64 {
    if slice.is_empty() {
        return 0.0;
    }
    let mut sorted = slice.to_vec();
    sorted.sort_unstable();
    let mid = sorted.len() / 2;
    if sorted.len() % 2 == 0 {
        (sorted[mid - 1] + sorted[mid]) as f64 / 2.0
    } else {
        sorted[mid] as f64
    }
}
