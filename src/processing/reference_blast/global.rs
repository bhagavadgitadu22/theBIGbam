//! Global all-versus-all reference search, with replacement only after subprocess success.

use super::super::BLAST_ARGS;
use crate::db::DbWriter;
use crate::types::ContigInfo;
use anyhow::{Context, Result};
use rayon::prelude::*;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

mod export;
mod hits;

pub(in crate::processing) fn run_global(
    writer: &DbWriter,
    contigs: &[ContigInfo],
) -> Result<(Vec<i64>, usize)> {
    let references = export::export_references(writer)?;
    make_database(&references.subject)?;
    eprintln!("Reference BLAST all: {} references, {} bounded query shards; comparisons include different contigs", references.ids.len(), references.query_files.len());
    let outputs = search_shards(&references)?;
    // Do not replace existing tracks until every subprocess has succeeded.
    writer.reset_reference_blast()?;
    let hit_count = hits::import_outputs(writer, contigs, &outputs)?;
    writer.update_duplication_from_database()?;
    writer.write_blast_parameters()?;
    writer.lock_conn()?.execute_batch("INSERT OR REPLACE INTO Database_metadata VALUES ('Blast_scope','all_reference_collection'),('Blast_state','complete')")?;
    Ok((references.ids, hit_count))
}

fn make_database(subject: &Path) -> Result<()> {
    let output = std::process::Command::new("makeblastdb")
        .arg("-in")
        .arg(&subject)
        .args(["-dbtype", "nucl", "-parse_seqids"])
        .output()
        .context("Building global reference BLAST database")?;
    anyhow::ensure!(
        output.status.success(),
        "Global makeblastdb failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    Ok(())
}

fn search_shards(references: &export::ExportedReferences) -> Result<Vec<PathBuf>> {
    let done = AtomicUsize::new(0);
    references
        .query_files
        .par_iter()
        .enumerate()
        .map(|(index, query)| {
            let path = references
                .temporary
                .path()
                .join(format!("hits-{index}.tsv"));
            search_shard(
                index,
                query,
                &references.subject,
                &path,
                references.ids.len(),
            )?;
            let completed = done.fetch_add(1, Ordering::Relaxed) + 1;
            if completed % 10 == 0 || completed == references.query_files.len() {
                eprintln!(
                    "Reference BLAST all: {completed}/{} query shards finished",
                    references.query_files.len()
                );
            }
            Ok(path)
        })
        .collect::<Result<Vec<_>>>()
}

fn search_shard(
    index: usize,
    query: &Path,
    subject: &Path,
    path: &Path,
    reference_count: usize,
) -> Result<()> {
    let output = std::process::Command::new("blastn")
        .arg("-query")
        .arg(query)
        .arg("-db")
        .arg(&subject)
        .args(BLAST_ARGS)
        .args(["-outfmt", "6"])
        .arg("-max_target_seqs")
        .arg(reference_count.to_string())
        .arg("-out")
        .arg(&path)
        .output()
        .context("Running global reference BLAST")?;
    anyhow::ensure!(
        output.status.success(),
        "Global BLAST shard {index} failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::hits::numeric_id;
    use super::*;
    #[test]
    fn numeric_labels_accept_blast_local_ids_and_reject_unknown_names() {
        assert_eq!(numeric_id("c7").unwrap(), 7);
        assert_eq!(numeric_id("lcl|c7").unwrap(), 7);
        assert!(numeric_id("other").is_err());
    }
    #[test]
    #[ignore = "requires BLAST+ on PATH"]
    fn global_search_stores_cross_mag_hits_without_polluting_within_mag_tracks() {
        let directory = tempfile::tempdir().unwrap();
        let dna=b"TGAGGGTGAGCTTTTGTGCACCTCGCCTATAGACTTAAGCTAACGCCTGAAGCTCATTTCACGCTGATTAGGGGATTGTAATCAATGCGAAGCGTAACCAATGGCAGCGCTGGTCACGCGGATGGTGCCAATTAACTGTGTGTGTTATACCAACTGCGATAGCACTGCTGCTACTCCCGCGGCTTCATCATAGCGGTCATGCAGAAACAACTATCGATTCGATCGACGGGTAGCATTCGTACGGTGCTCCCCCGGGTCGAGGGCGCGCAACAGCGGACTTCAAGTTGCTATCCGCCTACGCGG";
        let contigs = ["a", "b"]
            .iter()
            .map(|name| ContigInfo {
                name: name.to_string(),
                aliases: vec![],
                length: dna.len(),
                sequence: Some(dna.to_vec()),
            })
            .collect::<Vec<_>>();
        let writer = DbWriter::create(
            &directory.path().join("global.db"),
            &contigs,
            &[],
            &[],
            true,
            true,
        )
        .unwrap();
        writer
            .write_mags(&[
                ("one".into(), vec!["a".into()]),
                ("two".into(), vec!["b".into()]),
            ])
            .unwrap();
        let (ids, hits) = run_global(&writer, &contigs).unwrap();
        assert_eq!(ids, vec![1, 2]);
        assert!(hits >= 2);
        writer.write_intercontig_hit_features().unwrap();
        let conn = writer.lock_conn().unwrap();
        assert!(
            conn.query_row(
                "SELECT count(*) FROM Contig_blast_hits WHERE Contig_id_1=1 AND Contig_id_2=2",
                [],
                |r| r.get::<_, u64>(0)
            )
            .unwrap()
                > 0
        );
        assert_eq!(
            conn.query_row(
                "SELECT count(*) FROM Contig_blob WHERE Feature_id IN (?,?)",
                duckdb::params![
                    crate::types::feature_name_to_id("hit_count_within_mag").unwrap(),
                    crate::types::feature_name_to_id("hit_identity_within_mag").unwrap()
                ],
                |r| r.get::<_, u64>(0)
            )
            .unwrap(),
            0
        );
        assert_eq!(
            conn.query_row(
                "SELECT count(*) FROM Contig_blob WHERE Feature_id IN (?,?)",
                duckdb::params![
                    crate::types::feature_name_to_id("hit_count").unwrap(),
                    crate::types::feature_name_to_id("hit_identity").unwrap()
                ],
                |r| r.get::<_, u64>(0)
            )
            .unwrap(),
            4
        );
    }
}
