//! Aggregation of collected contig and MAG results.

use super::diagnostics::SampleTimings;
use super::MagGroupResult;
use crate::types::{
    MicrodiversityData, MisassemblyData, PackagingData, PresenceData, SideMisassemblyData,
    TopologyData,
};

/// Collected payloads and retained-only counts. Whole-sample counts come from
/// `ProcessConfig::primary_reads_seen`, including reads from filtered contigs.
#[derive(Default)]
pub(super) struct SampleFeatureResults {
    pub(super) feature_blobs: Vec<(String, i64, crate::blob::EncodedBlob)>,
    pub(super) presences: Vec<PresenceData>,
    pub(super) packaging: Vec<PackagingData>,
    pub(super) misassembly: Vec<MisassemblyData>,
    pub(super) microdiversity: Vec<MicrodiversityData>,
    pub(super) side_misassembly: Vec<SideMisassemblyData>,
    pub(super) topology: Vec<TopologyData>,
    pub(super) retained_mapped_reads: u64,
    pub(super) mag_results: Vec<(String, i64, crate::types::MagCoverageStats)>,
}

pub(super) fn merge_mag_results(
    results: Vec<MagGroupResult>,
    time_on: bool,
    timings: &mut Option<SampleTimings>,
) -> SampleFeatureResults {
    let started = time_on.then(std::time::Instant::now);
    let mut merged = SampleFeatureResults::default();
    for result in results {
        merged.feature_blobs.extend(result.contig_blobs);
        merged.presences.extend(result.presences);
        merged.packaging.extend(result.packaging);
        merged.misassembly.extend(result.misassembly);
        merged.microdiversity.extend(result.microdiversity);
        merged.side_misassembly.extend(result.side_misassembly);
        merged.topology.extend(result.topology);
        merged.retained_mapped_reads += result.mapped_reads;
        merged
            .mag_results
            .push((result.mag_name, result.mag_id, result.mag_cov_stats));
    }
    record_merge_time(timings, started);
    merged
}

pub(super) fn merge_contig_results(
    results: Vec<(
        Vec<(String, i64, crate::blob::EncodedBlob)>,
        PresenceData,
        Option<PackagingData>,
        Option<(
            MisassemblyData,
            MicrodiversityData,
            SideMisassemblyData,
            TopologyData,
        )>,
        u64,
    )>,
    time_on: bool,
    timings: &mut Option<SampleTimings>,
) -> SampleFeatureResults {
    let started = time_on.then(std::time::Instant::now);
    let mut merged = SampleFeatureResults::default();
    for (blobs, presence, packaging, metrics, primary_count) in results {
        merged.feature_blobs.extend(blobs);
        merged.presences.push(presence);
        merged.retained_mapped_reads += primary_count;
        if let Some(packaging) = packaging {
            merged.packaging.push(packaging);
        }
        if let Some((misassembly, microdiversity, side_misassembly, topology)) = metrics {
            merged.misassembly.push(misassembly);
            merged.microdiversity.push(microdiversity);
            merged.side_misassembly.push(side_misassembly);
            merged.topology.push(topology);
        }
    }
    record_merge_time(timings, started);
    merged
}

fn record_merge_time(timings: &mut Option<SampleTimings>, started: Option<std::time::Instant>) {
    if let (Some(timings), Some(started)) = (timings.as_mut(), started) {
        timings.merge_results = started.elapsed();
    }
}
