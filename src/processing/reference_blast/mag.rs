//! Per-MAG all-versus-all BLAST with disk-backed output and bounded hit writes.

use super::super::BLAST_ARGS;
use super::local_hit::{InterHit, LocalAlignment};
use crate::reference_sequences::SequenceStore;
use crate::db::{DbWriter};
use crate::types::{RepeatsData};
use crate::types::ContigInfo;
use anyhow::{Context, Result};
use rayon::prelude::*;
use std::borrow::Cow;
use std::collections::HashMap;
use std::fs;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::sync::{
    atomic::{AtomicU64, AtomicUsize, Ordering},
    Mutex,
};
use std::time::{Duration, Instant};

struct MagRun<'a> {
    contigs: &'a [ContigInfo],
    sequences: Option<&'a SequenceStore>,
    db_writer: &'a DbWriter,
    name_to_contig: HashMap<&'a str, usize>,
    total_mags: usize,
    started: Instant,
    total_inter_count: AtomicUsize,
    mags_done: AtomicUsize,
    timing_ns: [AtomicU64; 7],
    all_repeats: Mutex<Vec<RepeatsData>>,
}

pub(in crate::processing) fn run_mag_interblast(
    contigs: &[ContigInfo],
    mag_manifest: &[(String, Vec<String>)],
    db_writer: &DbWriter,
    sequences: Option<&SequenceStore>,
) -> Result<(Vec<RepeatsData>, usize)> {
    if !tools_available() {
        return Ok((Vec::new(), 0));
    }
    let name_to_contig = contigs
        .iter()
        .enumerate()
        .map(|(i, c)| (c.name.as_str(), i))
        .collect();
    eprintln!();
    eprintln!("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
    eprintln!(
        "### Reference BLAST within MAGs on {} MAGs...",
        mag_manifest.len()
    );
    eprintln!("  Hit writes: batches of at most 10,000; timing totals are summed worker seconds");
    let run = MagRun {
        contigs,
        sequences,
        db_writer,
        name_to_contig,
        total_mags: mag_manifest.len(),
        started: Instant::now(),
        total_inter_count: AtomicUsize::new(0),
        mags_done: AtomicUsize::new(0),
        timing_ns: std::array::from_fn(|_| AtomicU64::new(0)),
        all_repeats: Mutex::new(Vec::new()),
    };
    mag_manifest
        .par_iter()
        .try_for_each(|(name, members)| run.process_mag(name, members))?;
    let reps = run
        .all_repeats
        .into_inner()
        .map_err(|e| anyhow::anyhow!("Repeat collection lock: {e}"))?;
    let inter_count = run.total_inter_count.load(Ordering::Relaxed);
    eprintln!(
        "MAG BLAST: {} intra-contig repeat hits, {} inter-contig hits",
        reps.len(),
        inter_count
    );
    Ok((reps, inter_count))
}

fn tools_available() -> bool {
    for tool in &["blastn", "makeblastdb"] {
        match std::process::Command::new(tool).arg("-version").output() {
            Ok(output) if output.status.success() => {}
            _ => {
                eprintln!(
                    "Warning: {} not found on PATH. Skipping MAG inter-contig BLAST.",
                    tool
                );
                return false;
            }
        }
    }
    true
}

impl MagRun<'_> {
    fn process_mag(&self, mag_name: &str, member_names: &[String]) -> Result<()> {
        let mag_started = Instant::now();
        let t = Instant::now();
        let members = self.load_members(member_names)?;
        let load_time = t.elapsed();
        let mut phases = [Duration::ZERO; 7];
        phases[0] = load_time;
        if !members.is_empty() {
            self.search_members(mag_name, members, &mut phases)?;
        }
        self.report_progress(mag_name, mag_started, phases);
        Ok(())
    }

    fn load_members(&self, member_names: &[String]) -> Result<Vec<Cow<'_, ContigInfo>>> {
        let members: Vec<std::borrow::Cow<'_, ContigInfo>> = member_names
            .iter()
            .filter_map(|n| self.name_to_contig.get(n.as_str()).copied())
            .filter(|&i| {
                self.sequences
                    .map_or(self.contigs[i].sequence.is_some(), |s| s.has_sequence(i))
            })
            .map(|i| match self.sequences {
                Some(store) => store.load(i, &self.contigs[i]).map(std::borrow::Cow::Owned),
                None => Ok(std::borrow::Cow::Borrowed(&self.contigs[i])),
            })
            .collect::<Result<_>>()?;
        Ok(members)
    }

    fn search_members(
        &self,
        mag_name: &str,
        members: Vec<Cow<'_, ContigInfo>>,
        phases: &mut [Duration; 7],
    ) -> Result<()> {
        // One directory owns all BLAST sidecars and output, including on failure.
        let temporary = tempfile::Builder::new()
            .prefix("thebigbam-mag-blast-")
            .tempdir()?;
        let fasta_path = temporary.path().join("members.fasta");
        let hits_path = temporary.path().join("hits.tsv");
        let t = Instant::now();
        write_fasta(&fasta_path, &members)?;
        phases[1] = t.elapsed();
        drop(members);
        let t = Instant::now();
        make_database(&fasta_path, mag_name)?;
        phases[2] = t.elapsed();
        let t = Instant::now();
        search_database(&fasta_path, &hits_path, mag_name)?;
        phases[3] = t.elapsed();
        let [parse, wait, write] = self.ingest_hits(&hits_path, mag_name)?;
        phases[4] = parse;
        phases[5] = wait;
        phases[6] = write;
        Ok(())
    }

    fn ingest_hits(&self, hits_path: &Path, mag_name: &str) -> Result<[Duration; 3]> {
        let t = Instant::now();
        let mut batch = HitBatch {
            run: self,
            mag_name,
            repeats: Vec::new(),
            inter: Vec::new(),
            db_wait: Duration::ZERO,
            db_write: Duration::ZERO,
        };
        for line in BufReader::new(fs::File::open(hits_path)?).lines() {
            let line = line?;
            let f: Vec<&str> = line.split('\t').collect();
            if !batch.push(&f) {
                continue;
            }
            if batch.repeats.len() + batch.inter.len() >= 10_000 {
                batch.flush()?;
            }
        }
        batch.flush()?;
        Ok([
            t.elapsed().saturating_sub(batch.db_wait + batch.db_write),
            batch.db_wait,
            batch.db_write,
        ])
    }

    fn report_progress(&self, mag_name: &str, mag_started: Instant, phases: [Duration; 7]) {
        for (total, elapsed) in self.timing_ns.iter().zip(phases) {
            total.fetch_add(elapsed.as_nanos() as u64, Ordering::Relaxed);
        }
        if mag_started.elapsed().as_secs() >= 300 {
            eprintln!("  Slow MAG '{}': load {:.1}s, FASTA {:.1}s, makeblastdb {:.1}s, blastn {:.1}s, parse {:.1}s, DB wait {:.1}s, DB write {:.1}s",
        mag_name, phases[0].as_secs_f64(), phases[1].as_secs_f64(), phases[2].as_secs_f64(),
        phases[3].as_secs_f64(), phases[4].as_secs_f64(), phases[5].as_secs_f64(), phases[6].as_secs_f64());
        }
        let done = self.mags_done.fetch_add(1, Ordering::Relaxed) + 1;
        if done <= 5 || done % 100 == 0 || done == self.total_mags {
            let seconds = self
                .timing_ns
                .each_ref()
                .map(|v| v.load(Ordering::Relaxed) as f64 / 1e9);
            eprintln!("  Reference MAG BLAST: {}/{} MAGs, {:.1} min elapsed; worker totals: load {:.0}s, FASTA {:.0}s, makeblastdb {:.0}s, blastn {:.0}s, parse {:.0}s, DB wait {:.0}s, DB write {:.0}s",
        done, self.total_mags, self.started.elapsed().as_secs_f64() / 60.0,
        seconds[0], seconds[1], seconds[2], seconds[3], seconds[4], seconds[5], seconds[6]);
        }
    }
}

struct HitBatch<'a, 'b> {
    run: &'a MagRun<'b>,
    mag_name: &'a str,
    repeats: Vec<RepeatsData>,
    inter: Vec<InterHit>,
    db_wait: Duration,
    db_write: Duration,
}

impl HitBatch<'_, '_> {
    fn push(&mut self, f: &[&str]) -> bool {
        let Some(hit) = LocalAlignment::parse(f) else {
            return false;
        };
        if f[0] == f[1] {
            if hit.is_exact_self() {
                return false;
            }
            self.repeats.push(hit.repeat(f[0].to_owned()));
        } else {
            self.inter
                .push(hit.inter_hit(f[0].to_owned(), f[1].to_owned()));
        }
        true
    }

    fn flush(&mut self) -> Result<()> {
        let (waited, written) = self
            .run
            .db_writer
            .write_mag_blast_batch(&self.repeats, &self.inter)
            .with_context(|| format!("Writing BLAST hits for MAG '{}'", self.mag_name))?;
        self.db_wait += waited;
        self.db_write += written;
        self.run
            .total_inter_count
            .fetch_add(self.inter.len(), Ordering::Relaxed);
        self.inter.clear();
        self.run
            .all_repeats
            .lock()
            .map_err(|e| anyhow::anyhow!("Repeat collection lock: {e}"))?
            .extend(self.repeats.drain(..));
        Ok(())
    }
}

fn write_fasta(fasta_path: &Path, members: &[Cow<'_, ContigInfo>]) -> Result<()> {
    let mut fasta = BufWriter::with_capacity(1024 * 1024, fs::File::create(&fasta_path)?);
    for contig in members {
        writeln!(fasta, ">{}", contig.name)?;
        if let Some(sequence) = &contig.sequence {
            for chunk in sequence.chunks(80) {
                fasta.write_all(chunk)?;
                fasta.write_all(b"\n")?;
            }
        }
    }
    fasta.flush()?;
    Ok(())
}

fn make_database(fasta_path: &Path, mag_name: &str) -> Result<()> {
    let output = std::process::Command::new("makeblastdb")
        .arg("-in")
        .arg(&fasta_path)
        .arg("-dbtype")
        .arg("nucl")
        .output()
        .with_context(|| format!("Starting makeblastdb for MAG '{mag_name}'"))?;
    anyhow::ensure!(
        output.status.success(),
        "makeblastdb failed for MAG '{}': {}",
        mag_name,
        String::from_utf8_lossy(&output.stderr)
    );
    Ok(())
}

fn search_database(fasta_path: &Path, hits_path: &Path, mag_name: &str) -> Result<()> {
    let output = std::process::Command::new("blastn")
        .arg("-query")
        .arg(&fasta_path)
        .arg("-db")
        .arg(&fasta_path)
        .args(BLAST_ARGS)
        .arg("-outfmt")
        .arg("6")
        .arg("-out")
        .arg(&hits_path)
        .output()
        .with_context(|| format!("Starting blastn for MAG '{mag_name}'"))?;
    anyhow::ensure!(
        output.status.success(),
        "blastn failed for MAG '{}': {}",
        mag_name,
        String::from_utf8_lossy(&output.stderr)
    );
    Ok(())
}

#[cfg(test)]
mod tests;
