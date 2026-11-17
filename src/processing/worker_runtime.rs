//! Shared worker reader setup, MAG job ordering, and streaming timing.

use super::diagnostics::TimingAccum;
use super::{sample_setup, MagContigJob, MagJobGroup};
use crate::bam_reader::BamPhaseTimings;
use crate::types::MagMemberLookup;
use rust_htslib::bam::IndexedReader;
use std::collections::HashMap;
use std::path::Path;
use std::sync::atomic::Ordering;

pub(super) fn open_worker_bam(
    bam_path: &Path,
    accum: Option<&TimingAccum>,
    stream_error: &std::sync::Mutex<Option<anyhow::Error>>,
) -> Option<IndexedReader> {
    let started = accum.map(|_| std::time::Instant::now());
    let bam = match IndexedReader::from_path(bam_path) {
        Ok(bam) => Some(bam),
        Err(error) => {
            *stream_error.lock().unwrap() = Some(anyhow::anyhow!(
                "Opening BAM worker for {}: {}",
                bam_path.display(),
                error
            ));
            None
        }
    };
    if let (Some(accum), Some(started)) = (accum, started) {
        accum
            .bam_open_ns
            .fetch_add(started.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }
    bam
}

pub(super) fn group_mag_jobs(
    jobs: Vec<sample_setup::ContigJob>,
    lookup: &MagMemberLookup,
) -> Vec<MagJobGroup> {
    let mut groups_by_name: HashMap<String, MagJobGroup> = HashMap::new();
    for (tid, contig_id, ref_name, ref_length) in &jobs {
        if let Some((mag_name, mag_id, offset, mag_length)) = lookup.get(ref_name.as_str()) {
            let group = groups_by_name
                .entry(mag_name.clone())
                .or_insert_with(|| MagJobGroup {
                    mag_name: mag_name.clone(),
                    mag_id: *mag_id,
                    mag_length: *mag_length,
                    members: Vec::new(),
                });
            group.members.push(MagContigJob {
                tid: *tid,
                contig_id: *contig_id,
                ref_name: ref_name.clone(),
                ref_length: *ref_length,
                offset_in_mag: *offset,
            });
        }
    }
    drop(jobs);

    let mut groups: Vec<_> = groups_by_name.into_values().collect();
    for group in &mut groups {
        group.members.sort_by_key(|member| member.offset_in_mag);
    }
    groups.sort_unstable_by_key(|group| {
        group
            .members
            .iter()
            .map(|member| member.tid)
            .min()
            .unwrap_or(u32::MAX)
    });
    groups
}

pub(super) fn record_streaming_timing(
    accum: Option<&TimingAccum>,
    phase: Option<&BamPhaseTimings>,
    started: Option<std::time::Instant>,
) {
    if let (Some(accum), Some(phase)) = (accum, phase) {
        accum
            .stream_fetch_seek_ns
            .fetch_add(phase.fetch_seek_ns, Ordering::Relaxed);
        accum
            .stream_records_ns
            .fetch_add(phase.records_ns, Ordering::Relaxed);
        accum
            .stream_process_read_ns
            .fetch_add(phase.process_read_ns, Ordering::Relaxed);
        accum
            .stream_finalize_ns
            .fetch_add(phase.finalize_ns, Ordering::Relaxed);
    }
    if let (Some(accum), Some(started)) = (accum, started) {
        accum
            .streaming_ns
            .fetch_add(started.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }
}
