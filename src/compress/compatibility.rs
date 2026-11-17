//! Legacy feature adapter; production callers pass compression policy explicitly.
//! Statistics arguments remain accepted for compatibility and are still ignored.

use super::{compress_signal_with_reference, Run};
use crate::processing::ProcessConfig;
use crate::types::get_plot_type;

/// Compress a feature signal with statistics (for clippings/insertions).
///
/// Returns the compressed runs (used for clipping run metrics).
#[inline]
pub fn add_compressed_feature_with_stats(
    counts: &[f64],
    _means: &[f64],
    _medians: &[f64],
    _stds: &[f64],
    reference: Option<&[f64]>,
    feature: &str,
    config: &ProcessConfig,
) -> Vec<Run> {
    let plot_type = get_plot_type(feature);
    compress_signal_with_reference(
        counts,
        reference,
        plot_type,
        config.bar_ratio,
        config.bar_ratio,
    )
}
