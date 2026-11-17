//! Bounded per-MAG producer/writer coordination and checkpoint accounting.

use super::annotation_data::CdsSource;
use super::writing::MagResultVec;
use super::{
    mag_coverage_fails, process_sample_with_mag_sink, ContigLookup, MagGroupResult,
    MagMemberLookup, MagStreamMessage, ProcessConfig, SampleProcessResult,
};
use crate::db::{DbWriter};
use crate::types::{MicrodiversityData, MisassemblyData, RepeatsData, SideMisassemblyData, TopologyData};
use crate::features::ModuleFlags;
use crate::types::{PackagingData, PresenceData, SequencingType};
use anyhow::{Context, Result};
use std::path::Path;
use std::sync::mpsc::{sync_channel, Receiver};
use std::thread;

#[derive(Default)]
struct MagWriteBatch {
    presences: Vec<PresenceData>,
    packaging: Vec<PackagingData>,
    misassembly: Vec<MisassemblyData>,
    microdiversity: Vec<MicrodiversityData>,
    side_misassembly: Vec<SideMisassemblyData>,
    topology: Vec<TopologyData>,
    blobs: Vec<(String, i64, crate::blob::EncodedBlob)>,
    mags: MagResultVec,
    payload_bytes: usize,
}

impl MagWriteBatch {
    fn push(&mut self, r: MagGroupResult) {
        self.payload_bytes += r
            .contig_blobs
            .iter()
            .map(|(_, _, b)| b.zoom.len() + b.chunks.iter().map(Vec::len).sum::<usize>())
            .sum::<usize>();
        self.presences.extend(r.presences);
        self.packaging.extend(r.packaging);
        self.misassembly.extend(r.misassembly);
        self.microdiversity.extend(r.microdiversity);
        self.side_misassembly.extend(r.side_misassembly);
        self.topology.extend(r.topology);
        self.blobs.extend(r.contig_blobs);
        self.mags.push((r.mag_name, r.mag_id, r.mag_cov_stats));
    }
    fn is_full(&self) -> bool {
        self.mags.len() >= 64
            || self.presences.len() >= 32768
            || self.payload_bytes >= 128 * 1024 * 1024
    }
}

#[derive(Default)]
pub(super) struct MagStreamWrites {
    pub(super) sample_id: Option<i64>,
    pub(super) insert_ns: u64,
    pub(super) contig_ns: u64,
    pub(super) mag_ns: u64,
    pub(super) detail: crate::db::SampleWriteTimings,
    pub(super) write_time: std::time::Duration,
    pub(super) coverage_rows: usize,
    pub(super) mag_drops: usize,
}

fn checkpoint_byte_limit() -> Result<usize> {
    let mib = std::env::var("THEBIGBAM_CHECKPOINT_MIB")
        .ok()
        .map(|s| s.parse::<usize>())
        .transpose()?
        .unwrap_or(1024);
    anyhow::ensure!(mib > 0, "THEBIGBAM_CHECKPOINT_MIB must be positive");
    mib.checked_mul(1024 * 1024)
        .context("Checkpoint byte budget overflow")
}

fn flush_mag_batch(
    writer: &DbWriter,
    sample_name: &str,
    sample_id: i64,
    circular: bool,
    timing: bool,
    batch: &mut MagWriteBatch,
    writes: &mut MagStreamWrites,
) -> Result<()> {
    if batch.mags.is_empty() {
        return Ok(());
    }
    let start = std::time::Instant::now();
    let detail = writer.write_sample_batch_timed(
        sample_name,
        &batch.presences,
        &batch.packaging,
        &batch.misassembly,
        &batch.microdiversity,
        &batch.side_misassembly,
        &batch.topology,
        &batch.blobs,
        circular,
        timing,
        false,
    )?;
    writes.contig_ns += start.elapsed().as_nanos() as u64;
    writes.detail.add(&detail);
    let start = std::time::Instant::now();
    {
        let conn = writer.lock_conn()?;
        writer.write_mag_coverages(&conn, sample_id, &batch.mags)?;
    }
    writes.mag_ns += start.elapsed().as_nanos() as u64;
    writes.coverage_rows += batch.presences.len();
    *batch = MagWriteBatch::default();
    Ok(())
}

pub(super) fn process_mag_sample_streamed(
    bam_path: &Path,
    flags: ModuleFlags,
    config: &ProcessConfig,
    circular: bool,
    repeats: &[RepeatsData],
    contig_by_name: &dyn ContigLookup,
    cds_indexes: &dyn CdsSource,
    lookup: &MagMemberLookup,
    writer: &DbWriter,
) -> Result<(SampleProcessResult, MagStreamWrites)> {
    let outcome: Result<(SampleProcessResult, MagStreamWrites)> = thread::scope(|scope| {
        let (tx, rx) = sync_channel::<MagStreamMessage>(2);
        let write_handle =
            scope.spawn(move || StreamWriter::new(writer, config, circular)?.run(rx));
        let sink = move |message| {
            tx.send(message)
                .map_err(|_| anyhow::anyhow!("MAG database writer stopped"))
        };
        let result = process_sample_with_mag_sink(
            bam_path,
            flags,
            config,
            circular,
            repeats,
            contig_by_name,
            cds_indexes,
            Some(lookup),
            Some(&sink),
        );
        drop(sink);
        let writes = write_handle
            .join()
            .map_err(|_| anyhow::anyhow!("MAG database writer panicked"))??;
        let result = result?;
        complete_read_counts(writer, result, writes)
    });
    if let Err(error) = &outcome {
        let name = bam_path
            .file_stem()
            .unwrap_or_default()
            .to_string_lossy()
            .replace("_with_MD", "");
        writer.sample_failed(&name, &error.to_string())?;
    }
    outcome
}

fn complete_read_counts(
    writer: &DbWriter,
    result: SampleProcessResult,
    mut writes: MagStreamWrites,
) -> Result<(SampleProcessResult, MagStreamWrites)> {
    let id = writes.sample_id.context("MAG stream did not start")?;
    let (total, mapped) = (result.total_reads, result.mapped_reads);
    let start = std::time::Instant::now();
    writer.update_sample_read_counts(id, total, mapped)?;
    writes.write_time += start.elapsed();
    Ok((result, writes))
}

struct StreamWriter<'a> {
    writer: &'a DbWriter,
    config: &'a ProcessConfig,
    writes: MagStreamWrites,
    sample_name: String,
    sample_circular: bool,
    batch: MagWriteBatch,
    checkpoint_limit: usize,
    checkpoint_bytes: usize,
    checkpoint_rows: usize,
}

impl<'a> StreamWriter<'a> {
    fn new(writer: &'a DbWriter, config: &'a ProcessConfig, circular: bool) -> Result<Self> {
        Ok(Self {
            writer,
            config,
            writes: MagStreamWrites::default(),
            sample_name: String::new(),
            sample_circular: circular,
            batch: MagWriteBatch::default(),
            checkpoint_limit: checkpoint_byte_limit()?,
            checkpoint_bytes: 0,
            checkpoint_rows: 0,
        })
    }

    fn run(mut self, rx: Receiver<MagStreamMessage>) -> Result<MagStreamWrites> {
        for message in rx {
            match message {
                MagStreamMessage::Start {
                    sample_name: name,
                    seq_type,
                    is_circular,
                } => self.start_sample(name, seq_type, is_circular)?,
                MagStreamMessage::Group(group) => self.push_group(group)?,
            }
        }
        self.finish()
    }

    fn start_sample(
        &mut self,
        name: String,
        seq_type: SequencingType,
        is_circular: bool,
    ) -> Result<()> {
        let start = std::time::Instant::now();
        let id = self
            .writer
            .insert_sample(&name, seq_type.as_str(), 0, 0, is_circular)?;
        self.writes.insert_ns = start.elapsed().as_nanos() as u64;
        self.writes.write_time += start.elapsed();
        self.writes.sample_id = Some(id);
        self.sample_name = name;
        self.sample_circular = is_circular;
        Ok(())
    }

    fn push_group(&mut self, group: MagGroupResult) -> Result<()> {
        let af = group.mag_cov_stats.aligned_fraction_pct_x10 as f64
            / crate::types::get_column_scale("Coverage", "Aligned_fraction_percentage");
        let mean = group.mag_cov_stats.coverage_mean_x10 as f64
            / crate::types::get_column_scale("Coverage", "Coverage_mean");
        if mag_coverage_fails(
            af,
            mean,
            self.config.min_aligned_fraction,
            self.config.min_coverage_depth,
        ) {
            self.writes.mag_drops += 1;
            return Ok(());
        }
        if group.presences.is_empty() {
            return Ok(());
        }
        self.batch.push(group);
        if self.batch.is_full() {
            self.flush_ready_batch()?;
        }
        Ok(())
    }

    fn flush_ready_batch(&mut self) -> Result<()> {
        let start = std::time::Instant::now();
        self.checkpoint_bytes += self.batch.payload_bytes;
        self.checkpoint_rows += self.batch.presences.len();
        flush_mag_batch(
            self.writer,
            &self.sample_name,
            self.writes.sample_id.context("Missing sample start")?,
            self.sample_circular,
            self.config.enable_timing,
            &mut self.batch,
            &mut self.writes,
        )?;
        if self.checkpoint_bytes >= self.checkpoint_limit || self.checkpoint_rows >= 1_000_000 {
            let checkpoint = std::time::Instant::now();
            self.writer.checkpoint()?;
            if self.config.enable_timing {
                self.writes.detail.checkpoint_ns += checkpoint.elapsed().as_nanos() as u64;
            }
            self.checkpoint_bytes = 0;
            self.checkpoint_rows = 0;
        }
        self.writes.write_time += start.elapsed();
        Ok(())
    }

    fn finish(mut self) -> Result<MagStreamWrites> {
        if let Some(id) = self.writes.sample_id {
            let start = std::time::Instant::now();
            flush_mag_batch(
                self.writer,
                &self.sample_name,
                id,
                self.sample_circular,
                self.config.enable_timing,
                &mut self.batch,
                &mut self.writes,
            )?;
            self.writes.write_time += start.elapsed();
        }
        Ok(self.writes)
    }
}

#[cfg(test)]
mod tests;
