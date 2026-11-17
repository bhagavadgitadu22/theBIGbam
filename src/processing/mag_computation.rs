//! MAG member processing and coverage accumulation.

use super::annotation_data::{needs_codon_annotations, CdsSource};
use super::config::ProcessConfig;
use super::contig::build_presence;
use super::diagnostics::TimingAccum;
use super::feature_processing::add_features_from_arrays;
use super::worker_runtime::record_streaming_timing;
use super::{MagContigJob, MagGroupResult, MagJobGroup};
use crate::bam_reader::{process_contig_streaming_counted, BamPhaseTimings};
use crate::features::{FeatureArrays, ModuleFlags};
use crate::types::{
    MicrodiversityData, MisassemblyData, PackagingData, PresenceData, RepeatsData, SequencingType,
    SideMisassemblyData, TopologyData,
};
use anyhow::{Context, Result};
use rust_htslib::bam::IndexedReader;
use std::sync::atomic::Ordering;

/// Keep MAG coordinates independent of BAM access order.
pub(super) fn mag_members_in_bam_order(group: &MagJobGroup) -> Vec<&MagContigJob> {
    let mut members: Vec<_> = group.members.iter().collect();
    members.sort_unstable_by_key(|member| member.tid);
    members
}

fn process_mag_member_features(
    mut arrays: FeatureArrays,
    member: &MagContigJob,
    coverage_pct: f64,
    primary_count: u64,
    config: &ProcessConfig,
    is_circular: bool,
    seq_type: SequencingType,
    flags: ModuleFlags,
    repeats: &[RepeatsData],
    cds_indexes: &dyn CdsSource,
    accum: Option<&TimingAccum>,
) -> (
    PresenceData,
    Vec<(String, i64, crate::blob::EncodedBlob)>,
    Option<PackagingData>,
    Option<(
        MisassemblyData,
        MicrodiversityData,
        SideMisassemblyData,
        TopologyData,
    )>,
    Option<std::time::Instant>,
) {
    let coverage_mean = arrays.coverage_mean() as f32;
    let presence = build_presence(
        &arrays,
        member.contig_id,
        &member.ref_name,
        coverage_pct,
        primary_count,
        coverage_mean,
    );
    let (blobs, packaging, metrics, started) = encode_mag_member_features(
        &mut arrays,
        member,
        primary_count,
        config,
        is_circular,
        seq_type,
        flags,
        repeats,
        cds_indexes,
        accum,
    );
    crate::features::recycle_feature_arrays(arrays);
    (presence, blobs, packaging, metrics, started)
}

fn encode_mag_member_features(
    arrays: &mut FeatureArrays,
    member: &MagContigJob,
    primary_count: u64,
    config: &ProcessConfig,
    is_circular: bool,
    seq_type: SequencingType,
    flags: ModuleFlags,
    repeats: &[RepeatsData],
    cds_indexes: &dyn CdsSource,
    accum: Option<&TimingAccum>,
) -> (
    Vec<(String, i64, crate::blob::EncodedBlob)>,
    Option<PackagingData>,
    Option<(
        MisassemblyData,
        MicrodiversityData,
        SideMisassemblyData,
        TopologyData,
    )>,
    Option<std::time::Instant>,
) {
    let started = accum.map(|_| std::time::Instant::now());
    let mut blobs = Vec::new();
    let cds_index =
        if flags.mapping_metrics && needs_codon_annotations(&arrays, config.bar_ratio * 0.01) {
            cds_indexes.lookup(member.contig_id)
        } else {
            None
        };
    let (packaging, metrics) = add_features_from_arrays(
        arrays,
        &member.ref_name,
        member.contig_id,
        config,
        is_circular,
        seq_type,
        flags,
        primary_count,
        repeats,
        cds_index.as_deref(),
        &mut blobs,
        accum,
    );
    (blobs, packaging, metrics, started)
}

/// Process one MAG group: all member contigs in sequence with one BAM reader.
/// Keeps primary coverage in MAG coordinates for summary statistics. Other
/// feature arrays are encoded per contig, without duplicate MAG accumulators.
#[derive(Default)]
struct MagGroupAccumulation {
    primary_reads: Vec<i32>,
    blobs: Vec<(String, i64, crate::blob::EncodedBlob)>,
    presences: Vec<PresenceData>,
    packaging: Vec<PackagingData>,
    misassembly: Vec<MisassemblyData>,
    microdiversity: Vec<MicrodiversityData>,
    side_misassembly: Vec<SideMisassemblyData>,
    topology: Vec<TopologyData>,
    mapped_reads: u64,
}

pub(super) fn process_mag_group(
    bam: &mut IndexedReader,
    group: &MagJobGroup,
    seq_type: SequencingType,
    flags: ModuleFlags,
    config: &ProcessConfig,
    is_circular: bool,
    repeats: &[RepeatsData],
    cds_indexes: &dyn CdsSource,
    accum_ref: Option<&TimingAccum>,
) -> Result<Option<MagGroupResult>> {
    let mag_len = group.mag_length as usize;
    if mag_len == 0 || group.members.is_empty() {
        return Ok(None);
    }
    let mut output = MagGroupAccumulation {
        primary_reads: vec![0; mag_len],
        ..MagGroupAccumulation::default()
    };
    for member in mag_members_in_bam_order(group) {
        process_mag_member(
            bam,
            group,
            member,
            seq_type,
            flags,
            config,
            is_circular,
            repeats,
            cds_indexes,
            accum_ref,
            &mut output,
        )?;
    }
    if output.presences.is_empty() {
        return Ok(None);
    }
    let contig_lengths: Vec<u32> = group
        .members
        .iter()
        .map(|member| member.ref_length as u32)
        .collect();
    let total_reads = output
        .presences
        .iter()
        .map(|presence| presence.read_count)
        .sum();
    let coverage = crate::processing_completeness::compute_mag_coverage_stats_from_raw(
        &output.primary_reads,
        group.mag_length,
        &contig_lengths,
        total_reads,
    );
    Ok(Some(MagGroupResult {
        mag_name: group.mag_name.clone(),
        mag_id: group.mag_id,
        contig_blobs: output.blobs,
        mag_cov_stats: coverage,
        presences: output.presences,
        packaging: output.packaging,
        misassembly: output.misassembly,
        microdiversity: output.microdiversity,
        side_misassembly: output.side_misassembly,
        topology: output.topology,
        mapped_reads: output.mapped_reads,
    }))
}

fn process_mag_member(
    bam: &mut IndexedReader,
    group: &MagJobGroup,
    member: &MagContigJob,
    seq_type: SequencingType,
    flags: ModuleFlags,
    config: &ProcessConfig,
    is_circular: bool,
    repeats: &[RepeatsData],
    cds_indexes: &dyn CdsSource,
    accum: Option<&TimingAccum>,
    output: &mut MagGroupAccumulation,
) -> Result<()> {
    let started = accum.map(|_| std::time::Instant::now());
    let mut phase = accum.map(|_| BamPhaseTimings::default());
    let result = process_contig_streaming_counted(
        bam,
        member.tid,
        &member.ref_name,
        member.ref_length,
        seq_type,
        flags,
        is_circular,
        0.0,
        config.phagetermini_config.min_clipping_length,
        &mut phase,
    )
    .map(|(result, count)| {
        config
            .primary_reads_seen
            .fetch_add(count, Ordering::Relaxed);
        result
    })
    .with_context(|| {
        format!(
            "Processing contig {} in MAG {}",
            member.ref_name, group.mag_name
        )
    })?;
    let (arrays, coverage_pct, primary_count) = match result {
        Some(result) => result,
        None => {
            record_streaming_timing(accum, phase.as_ref(), started);
            return Ok(());
        }
    };
    record_streaming_timing(accum, phase.as_ref(), started);
    let offset = member.offset_in_mag as usize;
    let end = (offset + member.ref_length).min(output.primary_reads.len());
    let count = (end - offset).min(arrays.primary_reads.len());
    for index in 0..count {
        output.primary_reads[offset + index] = arrays.primary_reads[index] as i32;
    }
    let (presence, blobs, packaging, metrics, feature_started) = process_mag_member_features(
        arrays,
        member,
        coverage_pct,
        primary_count,
        config,
        is_circular,
        seq_type,
        flags,
        repeats,
        cds_indexes,
        accum,
    );
    output.presences.push(presence);
    output.mapped_reads += primary_count;
    output.blobs.extend(blobs);
    if let Some(packaging) = packaging {
        output.packaging.push(packaging);
    }
    if let Some((mis, micro, side, topology)) = metrics {
        output.misassembly.push(mis);
        output.microdiversity.push(micro);
        output.side_misassembly.push(side);
        output.topology.push(topology);
    }
    if let (Some(accum), Some(started)) = (accum, feature_started) {
        accum
            .feature_calc_ns
            .fetch_add(started.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }
    Ok(())
}
