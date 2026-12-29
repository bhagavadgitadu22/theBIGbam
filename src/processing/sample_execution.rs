//! Parallel execution of one sample.
//!
//! A shared worker context carries borrowed calculation inputs. MAG mode adds
//! its bounded sink and streamed-contig counter. Payload results are distinct
//! from whole-sample counters, which include reads discarded by filtering.
//! Reader preparation precedes parallel work; validation precedes result return.

use super::annotation_data::{needs_codon_annotations, CdsSource};
use super::config::ProcessConfig;
use super::contig::build_presence;
use super::diagnostics::{SampleTimings, TimingAccum};
use super::feature_processing::add_features_from_arrays;
use super::inputs::ContigLookup;
use super::mag_computation::process_mag_group;
use super::sample_results::{merge_contig_results, merge_mag_results, SampleFeatureResults};
use super::worker_runtime::{group_mag_jobs, open_worker_bam, record_streaming_timing};
use super::{sample_setup, MagGroupResult, MagJobGroup, MagStreamMessage, SampleProcessResult};
use crate::bam_reader::{process_contig_streaming_counted, BamPhaseTimings};
use crate::features::{FeatureArrays, ModuleFlags};
use crate::types::{
    MagMemberLookup, MicrodiversityData, MisassemblyData, PackagingData, PresenceData, RepeatsData,
    SequencingType, SideMisassemblyData, TopologyData,
};
use anyhow::Result;
use rayon::prelude::*;
use rust_htslib::bam::IndexedReader;
use std::path::Path;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::Arc;

#[derive(Clone, Copy)]
struct WorkerContext<'a> {
    bam_path: &'a Path,
    config: &'a ProcessConfig,
    seq_type: SequencingType,
    flags: ModuleFlags,
    is_circular: bool,
    repeats: &'a [RepeatsData],
    cds_indexes: &'a dyn CdsSource,
    accum: Option<&'a TimingAccum>,
    stream_error: &'a std::sync::Mutex<Option<anyhow::Error>>,
}

impl WorkerContext<'_> {
    fn should_stop(&self) -> bool {
        let mut failure = self.stream_error.lock().unwrap();
        if failure.is_none() {
            // A CDS lookup can fail in another worker. Stop dispatching jobs
            // as soon as the source reports it, even with a large BAM open.
            *failure = self.cds_indexes.check_error().err();
        }
        failure.is_some()
    }
}

#[derive(Clone, Copy)]
struct MagWorkerContext<'a> {
    worker: WorkerContext<'a>,
    sink: Option<&'a (dyn Fn(MagStreamMessage) -> Result<()> + Sync)>,
    streamed_contigs: &'a AtomicUsize,
}

fn execute_mag_jobs(
    jobs: Vec<sample_setup::ContigJob>,
    lookup: &MagMemberLookup,
    context: MagWorkerContext<'_>,
    reader_workers: usize,
    time_on: bool,
    timings: &mut Option<SampleTimings>,
    parallel_started: Option<std::time::Instant>,
) -> SampleFeatureResults {
    let groups = group_mag_jobs(jobs, lookup);
    let chunk_size = groups.len().div_ceil(reader_workers).max(1);
    let results: Vec<MagGroupResult> = groups
        .par_chunks(chunk_size)
        .flat_map_iter(|chunk| {
            let mut bam = open_worker_bam(
                context.worker.bam_path,
                context.worker.accum,
                context.worker.stream_error,
            );
            chunk
                .iter()
                .filter_map(move |group| process_mag_job_group(bam.as_mut()?, group, context))
        })
        .collect();
    update_mag_worker_timings(timings, parallel_started, context, &results);
    merge_mag_results(results, time_on, timings)
}

fn process_mag_job_group(
    bam: &mut IndexedReader,
    group: &MagJobGroup,
    context: MagWorkerContext<'_>,
) -> Option<MagGroupResult> {
    if context.worker.should_stop() {
        return None;
    }
    let result = match process_mag_group(
        bam,
        group,
        context.worker.seq_type,
        context.worker.flags,
        context.worker.config,
        context.worker.is_circular,
        context.worker.repeats,
        context.worker.cds_indexes,
        context.worker.accum,
    ) {
        Ok(Some(result)) => result,
        Ok(None) => return None,
        Err(error) => {
            *context.worker.stream_error.lock().unwrap() = Some(error);
            return None;
        }
    };
    stream_mag_result(result, context)
}

fn stream_mag_result(
    result: MagGroupResult,
    context: MagWorkerContext<'_>,
) -> Option<MagGroupResult> {
    let Some(sink) = context.sink else {
        return Some(result);
    };
    context
        .streamed_contigs
        .fetch_add(result.presences.len(), Ordering::Relaxed);
    let summary = mag_result_summary(&result);
    let started = context.worker.accum.map(|_| std::time::Instant::now());
    let sent = sink(MagStreamMessage::Group(result));
    if let (Some(accum), Some(started)) = (context.worker.accum, started) {
        accum
            .mag_queue_wait_ns
            .fetch_add(started.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }
    if let Err(error) = sent {
        *context.worker.stream_error.lock().unwrap() = Some(error);
        None
    } else {
        Some(summary)
    }
}

fn mag_result_summary(result: &MagGroupResult) -> MagGroupResult {
    MagGroupResult {
        mag_name: result.mag_name.clone(),
        mag_id: result.mag_id,
        mag_cov_stats: result.mag_cov_stats.clone(),
        mapped_reads: result.mapped_reads,
        contig_blobs: Vec::new(),
        presences: Vec::new(),
        packaging: Vec::new(),
        misassembly: Vec::new(),
        microdiversity: Vec::new(),
        side_misassembly: Vec::new(),
        topology: Vec::new(),
    }
}

fn update_mag_worker_timings(
    timings: &mut Option<SampleTimings>,
    started: Option<std::time::Instant>,
    context: MagWorkerContext<'_>,
    results: &[MagGroupResult],
) {
    if let (Some(timings), Some(started)) = (timings.as_mut(), started) {
        timings.par_iter_wall = started.elapsed();
        timings.n_contigs_processed = if context.sink.is_some() {
            context.streamed_contigs.load(Ordering::Relaxed)
        } else {
            results.iter().map(|result| result.presences.len()).sum()
        };
    }
}

fn execute_contig_jobs(
    jobs: Vec<sample_setup::ContigJob>,
    context: WorkerContext<'_>,
    reader_workers: usize,
    time_on: bool,
    timings: &mut Option<SampleTimings>,
    parallel_started: Option<std::time::Instant>,
) -> SampleFeatureResults {
    let chunk_size = jobs.len().div_ceil(reader_workers).max(1);
    let results: Vec<_> = jobs
        .par_chunks(chunk_size)
        .flat_map_iter(|chunk| {
            let mut bam = open_worker_bam(context.bam_path, context.accum, context.stream_error);
            chunk
                .iter()
                .filter_map(move |job| process_contig_job(bam.as_mut()?, job, &context))
        })
        .collect();
    if let (Some(timings), Some(started)) = (timings.as_mut(), parallel_started) {
        timings.par_iter_wall = started.elapsed();
        timings.n_contigs_processed = results.len();
    }
    merge_contig_results(results, time_on, timings)
}

type ContigWorkerResult = (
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
);

fn process_contig_job(
    bam: &mut IndexedReader,
    job: &sample_setup::ContigJob,
    context: &WorkerContext<'_>,
) -> Option<ContigWorkerResult> {
    let (tid, contig_id, ref_name, ref_length) = job;
    if context.should_stop() {
        return None;
    }
    let started = context.accum.map(|_| std::time::Instant::now());
    let mut phase = context.accum.map(|_| BamPhaseTimings::default());
    let result = process_contig_streaming_counted(
        bam,
        *tid,
        ref_name,
        *ref_length,
        context.seq_type,
        context.flags,
        context.is_circular,
        context.config.min_aligned_fraction,
        context.config.phagetermini_config.min_clipping_length,
        &mut phase,
    )
    .map(|(result, count)| {
        context
            .config
            .primary_reads_seen
            .fetch_add(count, Ordering::Relaxed);
        (result, count)
    });
    let (arrays, coverage_pct, primary_count) = match result {
        Ok((Some(result), _)) => result,
        Ok((None, _)) => {
            record_streaming_timing(context.accum, phase.as_ref(), started);
            if context.config.min_aligned_fraction > 0.0 {
                context
                    .config
                    .contig_drops_counter
                    .fetch_add(1, Ordering::Relaxed);
            }
            return None;
        }
        Err(error) => {
            *context.stream_error.lock().unwrap() = Some(anyhow::anyhow!(
                "Processing contig {} in {}: {}",
                ref_name,
                context.bam_path.display(),
                error
            ));
            return None;
        }
    };
    record_streaming_timing(context.accum, phase.as_ref(), started);
    process_contig_features(
        arrays,
        *contig_id,
        ref_name,
        coverage_pct,
        primary_count,
        context,
    )
}

fn process_contig_features(
    mut arrays: FeatureArrays,
    contig_id: i64,
    ref_name: &str,
    coverage_pct: f64,
    primary_count: u64,
    context: &WorkerContext<'_>,
) -> Option<ContigWorkerResult> {
    let coverage_mean = arrays.coverage_mean() as f32;
    if context.config.min_coverage_depth > 0.0
        && (coverage_mean as f64) < context.config.min_coverage_depth
    {
        context
            .config
            .contig_drops_counter
            .fetch_add(1, Ordering::Relaxed);
        crate::features::recycle_feature_arrays(arrays);
        return None;
    }
    let started = context.accum.map(|_| std::time::Instant::now());
    let mut blobs = Vec::new();
    let cds_index = if context.flags.mapping_metrics
        && needs_codon_annotations(&arrays, context.config.bar_ratio * 0.01)
    {
        context.cds_indexes.lookup(contig_id)
    } else {
        None
    };
    let (packaging, metrics) = add_features_from_arrays(
        &mut arrays,
        ref_name,
        contig_id,
        context.config,
        context.is_circular,
        context.seq_type,
        context.flags,
        primary_count,
        context.repeats,
        cds_index.as_deref(),
        &mut blobs,
        context.accum,
    );
    let presence = build_presence(
        &arrays,
        contig_id,
        ref_name,
        coverage_pct,
        primary_count,
        coverage_mean,
    );
    if let (Some(accum), Some(started)) = (context.accum, started) {
        accum
            .feature_calc_ns
            .fetch_add(started.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }
    crate::features::recycle_feature_arrays(arrays);
    Some((blobs, presence, packaging, metrics, primary_count))
}

pub(super) fn run(
    bam_path: &Path,
    flags: ModuleFlags,
    config: &ProcessConfig,
    is_circular: bool,
    repeats: &[RepeatsData],
    contig_by_name: &dyn ContigLookup,
    cds_indexes: &dyn CdsSource,
    mag_member_lookup: Option<&MagMemberLookup>,
    mag_sink: Option<&(dyn Fn(MagStreamMessage) -> Result<()> + Sync)>,
) -> Result<SampleProcessResult> {
    cds_indexes.check_error()?;
    if let Some(search) = &config.terminal_repeats {
        search.check_error()?;
    }
    let sample_name = bam_path
        .file_stem()
        .unwrap_or_default()
        .to_string_lossy()
        .replace("_with_MD", "");

    let mut sample_config = config.clone();
    sample_config.sample_name = sample_name.clone();
    sample_config.primary_reads_seen = Arc::new(AtomicU64::new(0));
    let config = &sample_config;
    let time_on = config.enable_timing;
    let mut st = if time_on {
        Some(SampleTimings::default())
    } else {
        None
    };
    if let Some(s) = st.as_mut() {
        s.sample_name = sample_name.clone();
        s.bam_path = bam_path.display().to_string();
    }

    let sample_setup::PreparedSample {
        jobs,
        seq_type,
        n_refs,
        unmapped_reads,
        bai_mapped_reads,
        measured_reader_mib,
    } = sample_setup::prepare(
        sample_setup::SetupInputs {
            bam_path,
            config,
            contig_by_name,
            mag_member_lookup,
            mag_sink,
            sample_name: &sample_name,
            is_circular,
        },
        &mut st,
    )?;

    // --- Phase: par_iter ---
    let accum = if time_on {
        Some(TimingAccum::new())
    } else {
        None
    };
    let accum_ref = accum.as_ref();
    let streamed_contigs = AtomicUsize::new(0);
    let stream_error = std::sync::Mutex::new(None);
    let streamed_contigs_ref = &streamed_contigs;
    let stream_error_ref = &stream_error;
    let t_par = if time_on {
        Some(std::time::Instant::now())
    } else {
        None
    };

    // Headers/indexes are replicated per reader. Reserve half the remaining
    // headroom for feature arrays, result batches, and writer allocations.
    let reader_workers =
        sample_setup::reader_workers(config, n_refs, measured_reader_mib, &sample_name, &mut st);

    let worker = WorkerContext {
        bam_path,
        config,
        seq_type,
        flags,
        is_circular,
        repeats,
        cds_indexes,
        accum: accum_ref,
        stream_error: stream_error_ref,
    };

    // MAG mode: group jobs by MAG, process MAG-by-MAG (one BAM open per chunk).
    // Contig mode: par_chunks over individual jobs (unchanged).
    let results = if let Some(lookup) = mag_member_lookup {
        execute_mag_jobs(
            jobs,
            lookup,
            MagWorkerContext {
                worker,
                sink: mag_sink,
                streamed_contigs: streamed_contigs_ref,
            },
            reader_workers,
            time_on,
            &mut st,
            t_par,
        )
    } else {
        execute_contig_jobs(jobs, worker, reader_workers, time_on, &mut st, t_par)
    };

    finish_sample(
        results,
        config,
        cds_indexes,
        sample_name,
        seq_type,
        unmapped_reads,
        bai_mapped_reads,
        is_circular,
        accum,
        stream_error,
        st,
    )
}

fn finish_sample(
    results: SampleFeatureResults,
    config: &ProcessConfig,
    cds_indexes: &dyn CdsSource,
    sample_name: String,
    seq_type: SequencingType,
    unmapped_reads: u64,
    bai_mapped_reads: u64,
    is_circular: bool,
    accum: Option<TimingAccum>,
    stream_error: std::sync::Mutex<Option<anyhow::Error>>,
    mut timings: Option<SampleTimings>,
) -> Result<SampleProcessResult> {
    let SampleFeatureResults {
        feature_blobs: blobs,
        presences,
        packaging,
        misassembly,
        microdiversity,
        side_misassembly,
        topology,
        mag_results,
        ..
    } = results;
    for (_, _, blob) in &blobs {
        blob.ensure_valid()?;
    }
    if let Some(error) = stream_error.into_inner().unwrap() {
        return Err(error);
    }
    let mapped_reads = config.primary_reads_seen.load(Ordering::Relaxed);
    let total_reads = mapped_reads + unmapped_reads;
    update_sample_timings(&mut timings, accum.as_ref(), total_reads);
    finish_sample_search(config, cds_indexes, &sample_name, &mut timings)?;
    Ok(SampleProcessResult {
        feature_blobs: blobs,
        presences,
        packaging,
        misassembly,
        microdiversity,
        side_misassembly,
        topology,
        sample_name,
        seq_type,
        total_reads,
        mapped_reads,
        bai_mapped_reads,
        is_circular,
        timings,
        mag_results,
    })
}

fn update_sample_timings(
    timings: &mut Option<SampleTimings>,
    accum: Option<&TimingAccum>,
    total_reads: u64,
) {
    if let Some(timings) = timings.as_mut() {
        timings.total_reads = total_reads;
        if let Some(accum) = accum {
            timings.bam_open_ns = accum.bam_open_ns.load(Ordering::Relaxed);
            timings.streaming_ns = accum.streaming_ns.load(Ordering::Relaxed);
            timings.feature_calc_ns = accum.feature_calc_ns.load(Ordering::Relaxed);
            timings.mag_queue_wait_ns = accum.mag_queue_wait_ns.load(Ordering::Relaxed);
            timings.sparse_encode_ns = accum.sparse_encode_ns.load(Ordering::Relaxed);
            timings.dense_encode_ns = accum.dense_encode_ns.load(Ordering::Relaxed);
            timings.stream_fetch_seek_ns = accum.stream_fetch_seek_ns.load(Ordering::Relaxed);
            timings.stream_records_ns = accum.stream_records_ns.load(Ordering::Relaxed);
            timings.stream_process_read_ns = accum.stream_process_read_ns.load(Ordering::Relaxed);
            timings.stream_finalize_ns = accum.stream_finalize_ns.load(Ordering::Relaxed);
        }
    }
}

fn finish_sample_search(
    config: &ProcessConfig,
    cds_indexes: &dyn CdsSource,
    sample_name: &str,
    timings: &mut Option<SampleTimings>,
) -> Result<()> {
    if let Some(search) = &config.terminal_repeats {
        search.check_error()?;
        let phases = search.finish_sample(sample_name);
        if let Some(timings) = timings.as_mut() {
            timings.terminal = phases;
        }
    }
    cds_indexes.check_error()
}
