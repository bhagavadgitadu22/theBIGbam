//! Batch summaries for 0-based, half-open CDS spans. Byte inputs are native f64s.
use anyhow::{ensure, Result};
use pyo3::prelude::*;

fn floats(bytes: &[u8]) -> Result<impl Iterator<Item = f64> + '_> {
    ensure!(bytes.len() % 8 == 0, "Invalid f64 array");
    Ok(bytes
        .chunks_exact(8)
        .map(|b| f64::from_ne_bytes(b.try_into().unwrap())))
}

fn median(data: &mut [f64]) -> f64 {
    if data.is_empty() {
        return f64::NAN;
    }
    let n = data.len();
    let (lower, mid, _) = data.select_nth_unstable_by(n / 2, f64::total_cmp);
    if n % 2 == 1 {
        *mid
    } else {
        (lower.iter().copied().fold(f64::NEG_INFINITY, f64::max) + *mid) / 2.0
    }
}

type Events = (Vec<u32>, Vec<f64>);
type Span = (usize, usize);
type Summary = (f64, f64, usize, Vec<(usize, f64)>);

#[pyfunction]
pub fn cds_mapping_stats(
    py: Python<'_>,
    spans: Vec<Span>,
    primary: &[u8],
    secondary: &[u8],
    events: Vec<Events>,
    categories: Vec<u8>,
) -> PyResult<Vec<Summary>> {
    py.allow_threads(|| -> Result<_> {
        ensure!(
            primary.len() == secondary.len() && primary.len() % 8 == 0,
            "Invalid depth arrays"
        );
        ensure!(events.len() == 5, "Expected five event tracks");
        ensure!(
            categories.is_empty() || categories.len() == events[0].0.len(),
            "Inconsistent mismatch metadata"
        );
        for (positions, values) in &events {
            ensure!(
                positions.len() == values.len() && positions.windows(2).all(|w| w[0] <= w[1]),
                "Invalid event track"
            );
        }
        let mut buffer = Vec::new();
        let mut rows = Vec::with_capacity(spans.len());
        for (start, end) in spans {
            ensure!(
                start <= end && end <= primary.len() / 8,
                "CDS outside contig"
            );
            buffer.clear();
            buffer.extend(floats(&primary[start * 8..end * 8])?);
            let covered = buffer.iter().filter(|&&x| x != 0.0).count();
            let depth = median(&mut buffer);
            buffer.clear();
            buffer.extend(floats(&secondary[start * 8..end * 8])?);
            let sec = median(&mut buffer);
            // Bin 0 is all mismatches, 1 and 2 are their coding categories.
            let mut bins = vec![(0usize, 0f64); 7];
            for (track, (xs, ys)) in events.iter().enumerate() {
                let lo = xs.partition_point(|&x| (x as usize) < start);
                let hi = xs.partition_point(|&x| (x as usize) < end);
                let index = if track == 0 { 0 } else { track + 2 };
                bins[index] = (hi - lo, ys[lo..hi].iter().sum());
                if track == 0 && !categories.is_empty() {
                    for i in lo..hi {
                        let cat = categories[i] as usize;
                        if cat == 1 || cat == 2 {
                            bins[cat].0 += 1;
                            bins[cat].1 += ys[i];
                        }
                    }
                }
            }
            rows.push((depth, sec, covered, bins));
        }
        Ok(rows)
    })
    .map_err(Into::into)
}

// Weight partial windows by their overlap with each CDS. Missing windows are
// skipped just like NaNs in the base-resolution representation.
#[pyfunction]
pub fn cds_gc_means(
    py: Python<'_>,
    spans: Vec<Span>,
    positions: Vec<usize>,
    values: Vec<f64>,
    window: usize,
) -> PyResult<Vec<Option<f64>>> {
    py.allow_threads(|| -> Result<_> {
        ensure!(
            window > 0
                && positions.len() == values.len()
                && positions.windows(2).all(|w| w[0] < w[1]),
            "Invalid GC windows"
        );
        let mut means = Vec::with_capacity(spans.len());
        for (start, end) in spans {
            ensure!(start <= end, "Invalid CDS coordinates");
            let lo = positions.partition_point(|&x| x < start / window);
            let mut sum = 0.0;
            let mut count = 0;
            for (&index, &value) in positions[lo..].iter().zip(&values[lo..]) {
                let left = index.saturating_mul(window);
                if left >= end {
                    break;
                }
                if value.is_nan() {
                    continue;
                }
                let overlap = end.min(left.saturating_add(window)) - start.max(left);
                sum += value * overlap as f64;
                count += overlap;
            }
            means.push((count > 0).then(|| sum / count as f64));
        }
        Ok(means)
    })
    .map_err(Into::into)
}
