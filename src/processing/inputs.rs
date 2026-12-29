//! Input validation, BAM header discovery, and reference-name/sequence lookup.

use anyhow::{Context, Result};
use rust_htslib::bam::{IndexedReader, Read as BamRead};
use std::collections::HashMap;
use std::path::{Path, PathBuf};

use crate::db::DbWriter;
use crate::features::ModuleFlags;
use crate::types::ContigInfo;

#[cfg(test)]
mod tests;

/// Public callers may supply positional metadata; pipeline maps carry actual DB IDs.
pub trait ContigLookup: Sync {
    fn find(&self, name: &str) -> Option<(usize, i64)>;
}
impl ContigLookup for HashMap<&str, usize> {
    fn find(&self, name: &str) -> Option<(usize, i64)> {
        self.get(name).map(|&i| (i, i as i64 + 1))
    }
}
impl ContigLookup for HashMap<&str, (usize, i64)> {
    fn find(&self, name: &str) -> Option<(usize, i64)> {
        self.get(name).copied()
    }
}
pub(super) fn database_contig_lookup<'a>(
    contigs: &'a [ContigInfo],
    writer: &DbWriter,
) -> Result<HashMap<&'a str, (usize, i64)>> {
    let mut map = HashMap::new();
    for (index, contig) in contigs.iter().enumerate() {
        let id = writer
            .get_contig_id(&contig.name)
            .with_context(|| format!("Missing DB contig ID for '{}'", contig.name))?;
        map.insert(contig.name.as_str(), (index, id));
        for alias in &contig.aliases {
            map.entry(alias.as_str()).or_insert((index, id));
        }
    }
    Ok(map)
}

/// Check if a BAM file is missing MD tags by sampling first few reads.
/// Returns true if MD tags are missing, false otherwise.
pub(super) fn check_missing_md_tags(bam: &mut IndexedReader) -> bool {
    let header = bam.header().clone();
    let target_names = header.target_names();
    let first_tid = target_names.first();

    if first_tid.is_none() {
        return false;
    }

    let contig_name = match std::str::from_utf8(first_tid.unwrap()) {
        Ok(s) => s,
        Err(_) => return false,
    };

    if bam.fetch(contig_name).is_err() {
        return false;
    }

    let mut checked = 0;
    let mut missing_md = 0;

    for result in bam.records() {
        let record = match result {
            Ok(r) => r,
            Err(_) => continue,
        };

        if record.is_unmapped() || record.is_secondary() || record.is_supplementary() {
            continue;
        }

        checked += 1;
        if record.aux(b"MD").is_err() {
            missing_md += 1;
        }

        if checked >= 10 {
            break;
        }
    }

    checked > 0 && missing_md == checked
}

fn mapping_metadata(header: &[u8]) -> Result<(bool, Option<crate::types::FastqStats>)> {
    let mut circular = None;
    let mut stats = None;
    for line in String::from_utf8_lossy(header).lines() {
        if let Some(value) = line.strip_prefix("@CO\ttheBIGbam:circular=") {
            circular = circular.or_else(|| value.trim().parse().ok());
        }
        if let Some(value) = line.strip_prefix("@CO\ttheBIGbam:fastq=") {
            anyhow::ensure!(stats.is_none(), "Multiple FASTQ totals in BAM header");
            let mut fields = value.split(',');
            let mut count = || -> Result<i64> {
                let n = fields.next().context("Missing FASTQ count")?.parse::<i64>()?;
                anyhow::ensure!(n >= 0, "Negative FASTQ count");
                Ok(n)
            };
            let (reads, bases, pairs) = (count()?, count()?, count()?);
            anyhow::ensure!(fields.next().is_none() && pairs <= reads / 2, "Invalid FASTQ totals");
            stats = Some(crate::types::FastqStats { reads, bases, pairs });
        }
    }
    Ok((circular.unwrap_or(false), stats))
}

/// Strict upfront validation of all inputs.
/// Collects all errors across all samples, prints them, and returns Err if any found.
/// This runs as the very first step before any parsing or database creation.
pub(super) fn validate_inputs(bam_files: &[PathBuf], modules: &[String]) -> Result<()> {
    let flags = ModuleFlags::from_modules(modules);
    let needs_md = flags.needs_md();
    let mut errors: Vec<String> = Vec::new();

    collect_bam_index_errors(bam_files, &mut errors);

    // 2. MD tag check (only when modules include Misalignment or Phage termini)
    if needs_md {
        let samples_missing_md = find_samples_missing_md(bam_files);
        if !samples_missing_md.is_empty() {
            errors.push(format!(
                "ERROR: Sample(s) missing MD tags (required by Misalignment, Phage termini modules): {}\n\
                 MD tags encode reference base information needed for mismatch and soft-clipping analysis.\n\
                 Add MD tags with:\n\
                 \x20 samtools calmd -b <input>.bam reference.fa > <output>_md.bam && samtools index <output>_md.bam\n\
                 Or remove these modules from -m/--modules.",
                samples_missing_md.join(", "),
            ));
        }
    }

    if !errors.is_empty() {
        // Include full error details in the anyhow error so they propagate
        // through PyO3 into the Python exception message (visible without RUST_BACKTRACE)
        let combined = errors.join("\n\n");
        return Err(anyhow::anyhow!(
            "Validation failed with {} error(s):\n\n{}",
            errors.len(),
            combined,
        ));
    }

    Ok(())
}

pub(super) fn read_mapping_headers(
    bam_files: &[PathBuf],
    writer: &mut DbWriter,
) -> Result<HashMap<PathBuf, bool>> {
    eprintln!();
    eprintln!("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
    eprintln!("### Auto-detecting circularity per sample...");
    eprintln!();
    let mut result = HashMap::new();
    for bam_path in bam_files {
        let sample_name = bam_sample_name(bam_path);

        let bam = IndexedReader::from_path(bam_path).with_context(|| {
            format!(
                "Failed to open BAM for circularity detection: {}",
                bam_path.display()
            )
        })?;

        let (is_circular, stats) = mapping_metadata(bam.header().as_bytes())
            .with_context(|| format!("Invalid mapping metadata in {}", bam_path.display()))?;
        if let Some(stats) = stats {
            writer.fastq_stats.insert(sample_name, stats);
        }
        result.insert(bam_path.clone(), is_circular);
    }
    Ok(result)
}

/// Merge sequences from a FASTA file into existing contig info.
/// For each FASTA record, finds matching contig by name and sets contig.sequence.
/// Contigs present in the FASTA but not in the annotation are added automatically
/// so they still get coverage tracking (they just won't have annotations).
pub(super) fn merge_sequences_from_fasta(
    contigs: &mut Vec<ContigInfo>,
    fasta_path: &Path,
) -> Result<()> {
    let records = crate::parser::parse_fasta(fasta_path)?;
    let name_to_idx: HashMap<String, usize> = contigs
        .iter()
        .enumerate()
        .map(|(i, c)| (c.name.clone(), i))
        .collect();
    let mut matched = 0usize;
    let mut added = 0usize;
    for (name, seq) in &records {
        if let Some(&idx) = name_to_idx.get(name) {
            contigs[idx].sequence = Some(seq.clone());
            matched += 1;
        } else {
            contigs.push(ContigInfo {
                name: name.clone(),
                aliases: vec![],
                length: seq.len(),
                sequence: Some(seq.clone()),
            });
            added += 1;
        }
    }
    if added > 0 {
        contigs.sort_by(|a, b| a.name.cmp(&b.name));
        eprintln!("Added {} contigs from FASTA that had no annotations", added);
    }
    eprintln!(
        "Merged sequences for {}/{} contigs from FASTA",
        matched + added,
        contigs.len()
    );
    Ok(())
}

/// Extract contig information from BAM file headers.
/// Deduplicates contigs across all BAM files.
pub(super) fn extract_contigs_from_bams(bam_files: &[PathBuf]) -> Result<Vec<ContigInfo>> {
    let mut contig_map: HashMap<String, usize> = HashMap::new();

    // Scan all BAM files to collect unique contigs
    for bam_path in bam_files {
        let bam = IndexedReader::from_path(bam_path)
            .with_context(|| format!("Failed to open BAM file: {}", bam_path.display()))?;
        let header = bam.header();

        for tid in 0..header.target_count() {
            let ref_name = std::str::from_utf8(header.tid2name(tid))
                .context("Invalid UTF-8 in reference name")?
                .to_string();
            let actual_length = header.target_len(tid).unwrap_or(0) as usize;

            // Use the contig if not seen, or verify length matches
            contig_map.entry(ref_name.clone())
                .and_modify(|existing_len| {
                    if *existing_len != actual_length {
                        eprintln!("Warning: Contig '{}' has different lengths across BAM files ({} vs {})",
                                  ref_name, *existing_len, actual_length);
                    }
                })
                .or_insert(actual_length);
        }
    }

    // Convert to sorted vector of ContigInfo
    let mut contigs: Vec<ContigInfo> = contig_map
        .into_iter()
        .map(|(name, length)| ContigInfo {
            name,
            aliases: vec![],
            length,
            sequence: None, // BAM headers don't contain sequence data
        })
        .collect();

    // Sort by name for consistent ordering
    contigs.sort_by(|a, b| a.name.cmp(&b.name));

    Ok(contigs)
}

fn bam_sample_name(bam_path: &Path) -> String {
    bam_path
        .file_stem()
        .unwrap_or_default()
        .to_string_lossy()
        .replace("_with_MD", "")
}

fn has_bam_index(bam_path: &Path) -> bool {
    let bai_path1 = bam_path.with_extension("bam.bai");
    let bai_path2 = bam_path.with_extension("bai");
    bai_path1.exists() || bai_path2.exists()
}

fn collect_bam_index_errors(bam_files: &[PathBuf], errors: &mut Vec<String>) {
    // 1. BAM index check — for each BAM file, check .bam.bai or .bai exists on disk
    for bam_path in bam_files {
        let sample_name = bam_sample_name(bam_path);

        if !has_bam_index(bam_path) {
            errors.push(format!(
                "ERROR: Sample '{}' is missing a BAM index (.bai).\n\
                 If the file is coordinate-sorted, create the index with:\n\
                 \x20 samtools index {}\n\
                 Otherwise, sort and index with:\n\
                 \x20 samtools sort {} -o {}_sorted.bam && samtools index {}_sorted.bam",
                sample_name,
                bam_path.display(),
                bam_path.display(),
                sample_name,
                sample_name,
            ));
        }
    }
}

fn find_samples_missing_md(bam_files: &[PathBuf]) -> Vec<String> {
    let mut samples_missing_md: Vec<String> = Vec::new();
    for bam_path in bam_files {
        let sample_name = bam_sample_name(bam_path);

        // Only check BAMs that have an index (otherwise we already reported the error)
        if !has_bam_index(bam_path) {
            continue;
        }

        let mut check_bam = match IndexedReader::from_path(bam_path) {
            Ok(b) => b,
            Err(_) => continue,
        };
        if check_missing_md_tags(&mut check_bam) {
            samples_missing_md.push(sample_name);
        }
    }
    samples_missing_md
}
