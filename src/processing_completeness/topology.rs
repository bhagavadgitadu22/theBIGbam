//! Junction coverage and circularising read/insert summaries.

use super::statistics::median_i32;
use crate::types::TopologyData;

pub(super) fn compute(
    primary_reads: &[u64],
    contig_name: &str,
    contig_id: i64,
    circularising_reads_count: u64,
    circularising_inserts_count: u64,
    circularising_insert_sizes: &[i32],
    all_proper_insert_sizes: &[i32],
    circularising_confirmed: bool,
    circularising_min_overlaps: &[usize],
    is_circular: bool,
) -> TopologyData {
    // === Topology ===
    // Circularising reads percentage based on mean coverage at junction
    let circularising_reads = if circularising_confirmed && circularising_reads_count > 0 {
        Some(circularising_reads_count)
    } else if is_circular {
        Some(0)
    } else {
        None
    };

    let circularising_reads_percentage = circularising_reads_percentage(
        primary_reads,
        circularising_confirmed,
        circularising_reads_count,
        is_circular,
    );

    let circularising_inserts = if circularising_inserts_count > 0 {
        Some(circularising_inserts_count)
    } else {
        None
    };

    // Circularising insert size deviation: median(circ) - median(all_proper)
    let circ_insert_deviation =
        circ_insert_deviation(circularising_insert_sizes, all_proper_insert_sizes);

    let median_circularising_len =
        median_circularising_len(circularising_confirmed, circularising_min_overlaps);

    let topology = TopologyData {
        contig_id,
        contig_name: contig_name.to_string(),
        circularising_reads,
        circularising_reads_percentage,
        median_circularising_len,
        circularising_inserts,
        circularising_insert_size_deviation: circ_insert_deviation,
    };

    topology
}

fn circularising_reads_percentage(
    primary_reads: &[u64],
    circularising_confirmed: bool,
    circularising_reads_count: u64,
    is_circular: bool,
) -> Option<i32> {
    if circularising_confirmed && circularising_reads_count > 0 && !primary_reads.is_empty() {
        let first = primary_reads[0] as f64;
        let last = primary_reads[primary_reads.len() - 1] as f64;
        let mean_junction_coverage = (first + last) / 2.0;
        if mean_junction_coverage > 0.0 {
            Some(
                ((circularising_reads_count as f64 / mean_junction_coverage) * 100.0).round()
                    as i32,
            )
        } else if is_circular {
            Some(0)
        } else {
            None
        }
    } else if is_circular {
        Some(0)
    } else {
        None
    }
}

fn circ_insert_deviation(
    circularising_insert_sizes: &[i32],
    all_proper_insert_sizes: &[i32],
) -> Option<i32> {
    if !circularising_insert_sizes.is_empty() && !all_proper_insert_sizes.is_empty() {
        let circ_median = median_i32(circularising_insert_sizes);
        let all_median = median_i32(all_proper_insert_sizes);
        Some((circ_median - all_median).round() as i32)
    } else {
        None
    }
}

fn median_circularising_len(
    circularising_confirmed: bool,
    circularising_min_overlaps: &[usize],
) -> Option<i64> {
    if circularising_confirmed && !circularising_min_overlaps.is_empty() {
        let mut sorted = circularising_min_overlaps.to_vec();
        sorted.sort_unstable();
        let mid = sorted.len() / 2;
        if sorted.len() % 2 == 0 {
            Some(((sorted[mid - 1] + sorted[mid]) / 2) as i64)
        } else {
            Some(sorted[mid] as i64)
        }
    } else {
        None
    }
}
