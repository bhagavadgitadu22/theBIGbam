//! Reference preparation for streamed, per-MAG, directory, and single-file inputs.

use super::diagnostics::get_rss_mb;
use super::inputs::{extract_contigs_from_bams, merge_sequences_from_fasta};
use super::{MagInput, ProcessConfig, ViewMode};
use crate::reference_sequences::SequenceStore;
use crate::db::DbWriter;
use crate::parser::{compute_annotation_sequences, parse_annotations};
use crate::types::{ContigInfo, FeatureAnnotation};
use anyhow::Result;
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

type AnnotationBatch = (
    Vec<ContigInfo>,
    Vec<FeatureAnnotation>,
    Vec<(i64, HashMap<String, String>)>,
);

#[derive(Default)]
struct ReferenceAnnotations {
    contigs: Vec<ContigInfo>,
    annotations: Vec<FeatureAnnotation>,
    qualifiers: Vec<(i64, HashMap<String, String>)>,
}

impl ReferenceAnnotations {
    /// Parser IDs are one-based within each file; offset them before appending.
    fn append(&mut self, batch: AnnotationBatch) {
        let (contigs, annotations, qualifiers) = batch;
        let base_global = self.contigs.len() as i64;
        for mut ann in annotations {
            ann.contig_id += base_global;
            self.annotations.push(ann);
        }
        for (qid, qmap) in qualifiers {
            self.qualifiers.push((qid + base_global, qmap));
        }
        self.contigs.extend(contigs);
    }
}

pub(super) struct PreparedReferences {
    pub(super) contigs: Vec<ContigInfo>,
    pub(super) annotations: Vec<FeatureAnnotation>,
    pub(super) contig_qualifiers: Vec<(i64, HashMap<String, String>)>,
    pub(super) mag_contig_map: Vec<(String, Vec<String>)>,
    pub(super) streamed_writer: Option<DbWriter>,
    pub(super) sequence_store: Option<SequenceStore>,
    pub(super) streamed_annotation_count: Option<usize>,
}

pub(super) fn prepare_references(
    genbank_path: &Path,
    assembly_path: &Path,
    bam_files: &[PathBuf],
    output_db: &Path,
    config: &ProcessConfig,
    is_extending: bool,
    timing_file: &mut Option<fs::File>,
) -> Result<PreparedReferences> {
    let streaming =
        !is_extending && crate::annotation_import::can_stream(genbank_path, assembly_path, config);
    let (mut prepared, annotation_count) = if streaming {
        stream_references(
            genbank_path,
            output_db,
            config,
            !bam_files.is_empty(),
            timing_file,
        )?
    } else {
        let (batch, mags) = collect_references(genbank_path, bam_files, config)?;
        let count = batch.annotations.len();
        (
            PreparedReferences {
                contigs: batch.contigs,
                annotations: batch.annotations,
                contig_qualifiers: batch.qualifiers,
                mag_contig_map: mags,
                streamed_writer: None,
                sequence_store: None,
                streamed_annotation_count: None,
            },
            count,
        )
    };
    eprintln!(
        "Found {} contigs with {} annotations",
        prepared.contigs.len(),
        annotation_count
    );
    eprintln!("Found {} BAM files", bam_files.len());
    if config.view_mode != ViewMode::Mag && !assembly_path.as_os_str().is_empty() {
        merge_assembly(&mut prepared.contigs, assembly_path)?;
    }
    if !streaming && !prepared.annotations.is_empty() {
        compute_annotation_sequences(&prepared.contigs, &mut prepared.annotations);
    }
    Ok(prepared)
}

fn stream_references(
    genbank_path: &Path,
    output_db: &Path,
    config: &ProcessConfig,
    has_bam: bool,
    timing_file: &mut Option<fs::File>,
) -> Result<(PreparedReferences, usize)> {
    eprintln!("Streaming annotations one file at a time; temporary sequences stored beside the output database");
    let imported = crate::annotation_import::import_annotations(
        genbank_path,
        output_db,
        config,
        has_bam,
        false,
        |done, total, count| {
            let rss = get_rss_mb();
            eprintln!(
                "Annotation import: {done}/{total} files, {count} annotations [RSS: {rss:.0} MiB]"
            );
            if let Some(ref mut f) = timing_file {
                use std::io::Write;
                let _ = writeln!(f, "  Annotation import: {done}/{total} files, {count} annotations [RSS: {rss:.0} MiB]");
                let _ = f.flush();
            }
        },
    )?;
    let count = imported.annotation_count;
    Ok((
        PreparedReferences {
            contigs: imported.contigs,
            annotations: imported.cds,
            contig_qualifiers: Vec::new(),
            mag_contig_map: imported.mags,
            streamed_writer: Some(imported.writer),
            sequence_store: Some(imported.sequences),
            streamed_annotation_count: Some(count),
        },
        count,
    ))
}

fn collect_references(
    genbank_path: &Path,
    bam_files: &[PathBuf],
    config: &ProcessConfig,
) -> Result<(ReferenceAnnotations, Vec<(String, Vec<String>)>)> {
    if config.view_mode == ViewMode::Mag {
        return collect_mags(genbank_path, &config.mag_manifest);
    }
    let batch = if genbank_path.as_os_str().is_empty() {
        eprintln!("No GenBank file provided - extracting contigs from BAM headers");
        let contigs = extract_contigs_from_bams(bam_files)?;
        eprintln!("Found {} contigs from BAM files", contigs.len());
        (contigs, Vec::new(), Vec::new())
    } else if genbank_path.is_dir() {
        return Ok((collect_annotation_directory(genbank_path)?, Vec::new()));
    } else {
        parse_annotations(genbank_path)?
    };
    let (contigs, annotations, qualifiers) = batch;
    Ok((
        ReferenceAnnotations {
            contigs,
            annotations,
            qualifiers,
        },
        Vec::new(),
    ))
}

fn collect_mags(
    genbank_path: &Path,
    manifest: &[MagInput],
) -> Result<(ReferenceAnnotations, Vec<(String, Vec<String>)>)> {
    // Input contig names have already been validated as globally unique by Python.
    let mut all = ReferenceAnnotations::default();
    let mut mag_contig_map = Vec::new();
    for mag in manifest {
        let mut member_names = Vec::new();
        if let Some(gb) = &mag.gb_path {
            let batch = parse_annotations(gb)?;
            for c in &batch.0 {
                member_names.push(c.name.clone());
            }
            all.append(batch);
        }
        if let Some(asm) = &mag.asm_path {
            if mag.gb_path.is_some() {
                merge_mag_fasta(&mut all.contigs, &mut member_names, asm, &mag.name)?;
            } else {
                append_mag_fasta(&mut all.contigs, &mut member_names, asm)?;
            }
        }
        mag_contig_map.push((mag.name.clone(), member_names));
    }
    if all.annotations.is_empty() && !genbank_path.as_os_str().is_empty() && genbank_path.is_file()
    {
        eprintln!("No per-MAG annotation files; parsing global annotation file for all MAGs...");
        distribute_global_annotations(&mut all, genbank_path)?;
    }
    Ok((all, mag_contig_map))
}

fn merge_mag_fasta(
    contigs: &mut Vec<ContigInfo>,
    member_names: &mut Vec<String>,
    asm: &Path,
    mag_name: &str,
) -> Result<()> {
    let fasta_records = crate::parser::parse_fasta(asm)?;
    let name_to_idx: HashMap<String, usize> = contigs
        .iter()
        .enumerate()
        .map(|(i, c)| (c.name.clone(), i))
        .collect();
    let mut unmatched_count = 0usize;
    for (name, seq) in fasta_records {
        if let Some(&idx) = name_to_idx.get(&name) {
            if contigs[idx].sequence.is_none() {
                contigs[idx].sequence = Some(seq);
            }
        } else {
            // FASTA contig name doesn't match any annotation contig (e.g.
            // annotation used the MAG bin name while the assembly uses
            // assembler node names). Add as a real contig and include in
            // this MAG's member list so BAM coverage is attributed to the MAG.
            member_names.push(name.clone());
            contigs.push(ContigInfo {
                name,
                aliases: vec![],
                length: seq.len(),
                sequence: Some(seq),
            });
            unmatched_count += 1;
        }
    }
    if unmatched_count > 0 {
        eprintln!(
            "WARNING: MAG '{}': {} assembly FASTA contigs not found in annotation \
             file — added as contigs for BAM matching. Annotation seqids and \
             assembly contig names differ (check your annotation pipeline).",
            mag_name, unmatched_count
        );
    }
    Ok(())
}

fn append_mag_fasta(
    contigs: &mut Vec<ContigInfo>,
    member_names: &mut Vec<String>,
    asm: &Path,
) -> Result<()> {
    let fasta_records = crate::parser::parse_fasta(asm)?;
    for (name, seq) in fasta_records {
        member_names.push(name.clone());
        contigs.push(ContigInfo {
            name,
            aliases: vec![],
            length: seq.len(),
            sequence: Some(seq),
        });
    }
    Ok(())
}

fn distribute_global_annotations(
    all: &mut ReferenceAnnotations,
    genbank_path: &Path,
) -> Result<()> {
    let (parser_contigs, global_anns, global_quals) = parse_annotations(genbank_path)?;

    let local_to_name: HashMap<i64, &str> = parser_contigs
        .iter()
        .enumerate()
        .map(|(i, c)| ((i + 1) as i64, c.name.as_str()))
        .collect();

    let name_to_global: HashMap<&str, i64> = all
        .contigs
        .iter()
        .enumerate()
        .map(|(i, c)| (c.name.as_str(), (i + 1) as i64))
        .collect();

    for mut ann in global_anns {
        if let Some(name) = local_to_name.get(&ann.contig_id) {
            if let Some(&global_id) = name_to_global.get(name) {
                ann.contig_id = global_id;
                all.annotations.push(ann);
            }
        }
    }
    for (qid, qmap) in global_quals {
        if let Some(name) = local_to_name.get(&qid) {
            if let Some(&global_id) = name_to_global.get(name) {
                all.qualifiers.push((global_id, qmap));
            }
        }
    }
    eprintln!(
        "Distributed {} annotations across {} contigs from global annotation file",
        all.annotations.len(),
        all.contigs.len()
    );
    Ok(())
}

fn collect_annotation_directory(genbank_path: &Path) -> Result<ReferenceAnnotations> {
    let mut all = ReferenceAnnotations::default();
    let mut entries: Vec<_> = std::fs::read_dir(genbank_path)?
        .filter_map(|e| e.ok())
        .map(|e| e.path())
        .filter(|p| p.is_file() && crate::parser::is_annotation_file(p))
        .collect();
    entries.sort();

    if entries.is_empty() {
        return Err(anyhow::anyhow!(
            "No annotation files found in directory: {}",
            genbank_path.display()
        ));
    }
    for path in &entries {
        all.append(parse_annotations(path)?);
    }
    Ok(all)
}

fn merge_assembly(contigs: &mut Vec<ContigInfo>, assembly_path: &Path) -> Result<()> {
    if assembly_path.is_file() {
        eprintln!();
        eprintln!("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
        eprintln!("### Merging sequences from assembly FASTA...");
        merge_sequences_from_fasta(contigs, assembly_path)?;
    } else if assembly_path.is_dir() {
        eprintln!();
        eprintln!("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
        eprintln!("### Merging sequences from assembly FASTA directory...");
        let mut fasta_entries: Vec<_> = std::fs::read_dir(assembly_path)?
            .filter_map(|e| e.ok())
            .map(|e| e.path())
            .filter(|p| p.is_file() && crate::parser::is_fasta_file(p))
            .collect();
        fasta_entries.sort();
        for path in &fasta_entries {
            merge_sequences_from_fasta(contigs, path)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests;
