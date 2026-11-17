//! Per-contig self-BLAST with parallel sequence loading and repeat collection.

use super::super::BLAST_ARGS;
use super::local_hit::LocalAlignment;
use crate::reference_sequences::SequenceStore;
use crate::types::RepeatsData;
use crate::types::ContigInfo;
use anyhow::{Context, Result};
use rayon::prelude::*;

pub(in crate::processing) fn run_autoblast(
    contigs: &[ContigInfo],
    sequences: Option<&SequenceStore>,
) -> Result<Vec<RepeatsData>> {
    let contigs_with_seq: Vec<usize> = contigs
        .iter()
        .enumerate()
        .filter(|(i, c)| sequences.map_or(c.sequence.is_some(), |s| s.has_sequence(*i)))
        .map(|(i, _)| i)
        .collect();
    if contigs_with_seq.is_empty() {
        return Ok(Vec::new());
    }

    require_blastn()?;

    let total_contigs = contigs_with_seq.len();
    eprintln!();
    eprintln!("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
    eprintln!(
        "### Reference BLAST repeat detection on {} contigs...",
        total_contigs
    );

    let done = std::sync::atomic::AtomicUsize::new(0);
    let all_repeats: Vec<Vec<RepeatsData>> = contigs_with_seq
        .par_iter()
        .map(|&i| -> Result<Vec<RepeatsData>> {
            let repeats = search_contig(i, contigs, sequences)?;
            let n = done.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
            if n % 500 == 0 || n == total_contigs {
                eprintln!("  Reference BLAST: {}/{} contigs", n, total_contigs);
            }
            Ok(repeats)
        })
        .collect::<Result<_>>()?;
    let total: Vec<RepeatsData> = all_repeats.into_iter().flatten().collect();
    eprintln!(
        "Found {} repeat hits across {} contigs",
        total.len(),
        contigs_with_seq.len()
    );
    Ok(total)
}

fn search_contig(
    i: usize,
    contigs: &[ContigInfo],
    sequences: Option<&SequenceStore>,
) -> Result<Vec<RepeatsData>> {
    let loaded;
    let contig = if let Some(store) = sequences {
        loaded = store.load(i, &contigs[i])?;
        &loaded
    } else {
        &contigs[i]
    };
    let temp_file = write_contigs_fasta(&[contig])?;
    let temp_path = temp_file.path().to_path_buf();
    let output = std::process::Command::new("blastn")
        .arg("-query")
        .arg(&temp_path)
        .arg("-subject")
        .arg(&temp_path)
        .args(BLAST_ARGS)
        .arg("-outfmt")
        .arg("6")
        .output()
        .with_context(|| format!("Starting reference BLAST for '{}'", contig.name))?;
    anyhow::ensure!(
        output.status.success(),
        "Reference BLAST failed for '{}': {}",
        contig.name,
        String::from_utf8_lossy(&output.stderr)
    );
    let stdout = String::from_utf8_lossy(&output.stdout);
    Ok(parse_repeats(&stdout, &contig.name))
}

fn parse_repeats(stdout: &str, contig_name: &str) -> Vec<RepeatsData> {
    let mut repeats = Vec::new();
    for line in stdout.lines() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let Some(hit) = LocalAlignment::parse(&f) else {
            continue;
        };
        if hit.is_exact_self() {
            continue;
        }
        repeats.push(hit.repeat(contig_name.to_owned()));
    }
    repeats
}

fn write_contigs_fasta(contigs: &[&ContigInfo]) -> Result<tempfile::NamedTempFile> {
    let mut temp_file = tempfile::NamedTempFile::new().context("Failed to create temp FASTA")?;
    use std::io::Write;
    for contig in contigs {
        if let Some(seq) = contig.sequence.as_ref() {
            writeln!(temp_file, ">{}", contig.name)?;
            for chunk in seq.chunks(80) {
                temp_file.write_all(chunk)?;
                writeln!(temp_file)?;
            }
        }
    }
    temp_file.flush()?;
    Ok(temp_file)
}

fn require_blastn() -> Result<()> {
    match std::process::Command::new("blastn")
        .arg("-version")
        .output()
    {
        Ok(o) if o.status.success() => {}
        _ => {
            anyhow::bail!("blastn not found on PATH. Install BLAST+ (e.g. `conda install -c bioconda blast`).");
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests;
