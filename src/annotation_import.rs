//! File-at-a-time annotation ingestion using shared reference-sequence storage.
//! Persisted annotations are loaded in bounded batches during BAM processing.
use anyhow::{Context, Result};
use std::collections::HashMap;
use std::path::Path;

use crate::db::DbWriter;
use crate::reference_sequences::SequenceStore;
use crate::parser::{compute_annotation_sequences, parse_annotations, parse_fasta};
use crate::processing::{ProcessConfig, ViewMode};
use crate::types::{ContigInfo, FeatureAnnotation};

pub(crate) struct ImportedAnnotations {
    pub writer: DbWriter,
    pub contigs: Vec<ContigInfo>,
    pub cds: Vec<FeatureAnnotation>,
    pub sequences: SequenceStore,
    pub mags: Vec<(String, Vec<String>)>,
    pub annotation_count: usize,
}

/// Streaming is available for per-MAG inputs and annotation directories with
/// embedded sequences. The global annotation + separate assembly fallback keeps
/// its existing matching behavior.
pub(crate) fn can_stream(genbank: &Path, assembly: &Path, config: &ProcessConfig) -> bool {
    if config.view_mode == ViewMode::Mag {
        !genbank.is_file()
            && !config.mag_manifest.is_empty()
            && config.mag_manifest.iter().any(|m| m.gb_path.is_some())
    } else {
        genbank.is_dir() && assembly.as_os_str().is_empty()
    }
}

pub(crate) fn import_annotations(
    genbank: &Path,
    output: &Path,
    config: &ProcessConfig,
    has_bam: bool,
    keep_cds: bool,
    mut progress: impl FnMut(usize, usize, usize),
) -> Result<ImportedAnnotations> {
    let directory = output
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    std::fs::create_dir_all(directory)?;
    let mut imported = ImportedAnnotations {
        writer: DbWriter::create_streaming(output, has_bam, config.view_mode == ViewMode::Mag)?,
        contigs: Vec::new(),
        cds: Vec::new(),
        sequences: SequenceStore::new(directory)?,
        mags: Vec::new(),
        annotation_count: 0,
    };
    if config.enable_timing { imported.writer.enable_size_report(output)?; }
    let inputs = if config.view_mode == ViewMode::Mag {
        config
            .mag_manifest
            .iter()
            .map(|m| (Some(m.name.clone()), m.gb_path.clone(), m.asm_path.clone()))
            .collect::<Vec<_>>()
    } else {
        let mut paths = std::fs::read_dir(genbank)?
            .map(|e| e.map(|e| e.path()))
            .collect::<std::io::Result<Vec<_>>>()?;
        paths.retain(|p| p.is_file() && crate::parser::is_annotation_file(p));
        paths.sort();
        anyhow::ensure!(
            !paths.is_empty(),
            "No annotation files found in {}",
            genbank.display()
        );
        paths.into_iter().map(|p| (None, Some(p), None)).collect()
    };
    let total = inputs.len();
    for (batch, (mag, annotation_path, assembly_path)) in inputs.into_iter().enumerate() {
        let (mut contigs, mut annotations, mut qualifiers) = match annotation_path {
            Some(path) => {
                parse_annotations(&path).with_context(|| format!("Parsing {}", path.display()))?
            }
            None => (Vec::new(), Vec::new(), Vec::new()),
        };
        if let Some(assembly) = assembly_path {
            let by_name: HashMap<String, usize> = contigs
                .iter()
                .enumerate()
                .map(|(i, c)| (c.name.clone(), i))
                .collect();
            for (name, sequence) in parse_fasta(&assembly)? {
                if let Some(&index) = by_name.get(&name) {
                    if contigs[index].sequence.is_none() {
                        contigs[index].sequence = Some(sequence);
                    }
                } else {
                    contigs.push(ContigInfo {
                        name,
                        aliases: vec![],
                        length: sequence.len(),
                        sequence: Some(sequence),
                    });
                }
            }
        }
        compute_annotation_sequences(&contigs, &mut annotations);
        let offset = imported.contigs.len() as i64;
        for ann in &mut annotations {
            ann.contig_id += offset;
        }
        for (id, _) in &mut qualifiers {
            *id += offset;
        }
        imported.writer.append_annotation_batch(
            &contigs,
            &annotations,
            &qualifiers,
            offset,
            imported.annotation_count as i64,
        )?;
        imported.annotation_count += annotations.len();
        if let Some(name) = mag {
            imported
                .mags
                .push((name, contigs.iter().map(|c| c.name.clone()).collect()));
        }
        // Persisted qualifiers and proteins have no consumers in BAM processing.
        if keep_cds {
            imported
                .cds
                .extend(annotations.into_iter().filter_map(|mut ann| {
                    if ann.feature_type != "CDS" || ann.nucleotide_sequence.is_none() {
                        return None;
                    }
                    ann.qualifiers = HashMap::new();
                    ann.protein_sequence = None;
                    ann.parent_key = None;
                    ann.self_key = None;
                    ann.segments = Vec::new();
                    Some(ann)
                }));
        }
        imported.sequences.push_batch(&mut contigs)?;
        imported.contigs.extend(contigs);
        // Progress at file boundaries; avoid forcing a checkpoint per small MAG.
        if (batch + 1) % 100 == 0 || batch + 1 == total {
            progress(batch + 1, total, imported.annotation_count);
        }
    }
    imported.writer.finish_annotation_import()?;
    eprintln!(
        "Annotation import complete: {} contigs, {} annotations",
        imported.contigs.len(),
        imported.annotation_count
    );
    Ok(imported)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sequence_store_releases_dna_and_supports_out_of_order_reads() {
        let directory = tempfile::tempdir().unwrap();
        let mut store = SequenceStore::new(directory.path()).unwrap();
        let mut contigs = vec![
            ContigInfo {
                name: "a".into(),
                aliases: vec!["alias".into()],
                length: 6,
                sequence: Some(b"ATGCAA".to_vec()),
            },
            ContigInfo {
                name: "b".into(),
                aliases: vec![],
                length: 3,
                sequence: None,
            },
            ContigInfo {
                name: "c".into(),
                aliases: vec![],
                length: 3,
                sequence: Some(b"GCC".to_vec()),
            },
        ];
        store.push_batch(&mut contigs[..2]).unwrap();
        store.push_batch(&mut contigs[2..]).unwrap();
        assert!(contigs.iter().all(|c| c.sequence.is_none()));
        assert!(!store.has_sequence(1));
        assert_eq!(
            store.load(2, &contigs[2]).unwrap().sequence.unwrap(),
            b"GCC"
        );
        let first = store.load(0, &contigs[0]).unwrap();
        assert_eq!(first.sequence.unwrap(), b"ATGCAA");
        assert_eq!(first.aliases, vec!["alias"]);
        use rayon::prelude::*;
        (0..100).into_par_iter().for_each(|i| {
            let index = if i % 2 == 0 { 0 } else { 2 };
            let expected: &[u8] = if index == 0 { b"ATGCAA" } else { b"GCC" };
            assert_eq!(
                store
                    .load(index, &contigs[index])
                    .unwrap()
                    .sequence
                    .unwrap(),
                expected
            );
        });
        drop(store);
        assert_eq!(std::fs::read_dir(directory.path()).unwrap().count(), 0);
    }
    fn config(view_mode: ViewMode) -> ProcessConfig {
        ProcessConfig {
            threads: 2,
            min_aligned_fraction: 0.0,
            min_coverage_depth: 0.0,
            bar_ratio: 0.0,
            sequencing_type: None,
            phagetermini_config: Default::default(),
            gc_params: Default::default(),
            variation_percentage: 0.0,
            min_occurrences: 2,
            enable_timing: true,
            blast: crate::processing::BlastMode::None,
            sample_name: String::new(),
            primary_reads_seen: std::sync::Arc::new(std::sync::atomic::AtomicU64::new(0)),
            drop_empty: Default::default(),
            terminal_repeats: None,
            view_mode,
            mag_manifest: Vec::new(),
            contig_drops_counter: std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0)),
        }
    }

    fn fixture(directory: &Path, name: &str) -> std::path::PathBuf {
        let path = directory.join(format!("{name}.gff3"));
        std::fs::write(&path, format!(
            "##gff-version 3\n##sequence-region {name} 1 12\n{name}\ttest\tCDS\t1\t9\t.\t+\t0\tID={name}_cds;product=example;locus_tag={name}_gene\n##FASTA\n>{name}\nATGAAATAAGCC\n"
        )).unwrap();
        path
    }

    #[test]
    fn file_import_retains_only_required_cds_and_preserves_sequences() {
        let directory = tempfile::tempdir().unwrap();
        let inputs = directory.path().join("inputs");
        std::fs::create_dir(&inputs).unwrap();
        fixture(&inputs, "a");
        fixture(&inputs, "b");
        let config = config(ViewMode::Contig);
        let imported = import_annotations(
            &inputs,
            &directory.path().join("with_cds.db"),
            &config,
            true,
            true,
            |_, _, _| {},
        )
        .unwrap();
        assert_eq!(imported.annotation_count, 2);
        assert_eq!(imported.cds.len(), 2);
        assert_eq!(imported.cds[1].contig_id, 2);
        assert_eq!(
            imported.cds[1].nucleotide_sequence.as_deref(),
            Some("ATGAAATAA")
        );
        assert!(imported
            .cds
            .iter()
            .all(|a| a.qualifiers.is_empty() && a.protein_sequence.is_none()));
        assert!(imported.contigs.iter().all(|c| c.sequence.is_none()));
        assert_eq!(
            imported
                .sequences
                .load(1, &imported.contigs[1])
                .unwrap()
                .sequence
                .unwrap(),
            b"ATGAAATAAGCC"
        );
        let conn = imported.writer.lock_conn().unwrap();
        assert_eq!(
            conn.query_row(
                "SELECT Protein_sequence FROM Annotation_sequence WHERE Annotation_id = 2",
                [],
                |r| r.get::<_, String>(0)
            )
            .unwrap(),
            "MK*"
        );
        let without_cds = import_annotations(
            &inputs,
            &directory.path().join("without_cds.db"),
            &config,
            false,
            false,
            |_, _, _| {},
        )
        .unwrap();
        assert!(without_cds.cds.is_empty());
    }

    #[test]
    fn mag_pipeline_reads_spooled_sequences_for_gc_and_cleans_up() {
        let directory = tempfile::tempdir().unwrap();
        let inputs = directory.path().join("inputs");
        std::fs::create_dir(&inputs).unwrap();
        let mut config = config(ViewMode::Mag);
        for name in ["a", "b"] {
            config.mag_manifest.push(crate::processing::MagInput {
                name: name.into(),
                gb_path: Some(fixture(&inputs, name)),
                asm_path: None,
            });
        }
        let output = directory.path().join("mag.db");
        crate::processing::run_all_samples(
            &inputs,
            Path::new(""),
            &[],
            &output,
            &[],
            &config,
            false,
            Path::new(""),
            "test",
        )
        .unwrap();
        let conn = duckdb::Connection::open(&output).unwrap();
        assert_eq!(
            conn.query_row("SELECT count(*) FROM MAG", [], |r| r.get::<_, i64>(0))
                .unwrap(),
            2
        );
        assert_eq!(
            conn.query_row(
                "SELECT count(*) FROM Contig WHERE GC_mean IS NOT NULL",
                [],
                |r| r.get::<_, i64>(0)
            )
            .unwrap(),
            2
        );
        assert_eq!(
            conn.query_row(
                "SELECT count(*) FROM Annotation_sequence WHERE Nucleotide_sequence = 'ATGAAATAA'",
                [],
                |r| r.get::<_, i64>(0)
            )
            .unwrap(),
            2
        );
        assert!(!std::fs::read_dir(directory.path()).unwrap().any(|e| e
            .unwrap()
            .file_name()
            .to_string_lossy()
            .starts_with(".thebigbam-sequences-")));
    }
}

