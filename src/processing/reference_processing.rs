//! Reference sequence spooling and ordered BLAST/GC/repeat/MAG preparation.

use super::diagnostics::get_rss_mb;
use super::reference_blast::{run_autoblast, run_mag_interblast};
use super::{reference_blast, reference_gc, BlastMode, ProcessConfig, ViewMode, BLAST_PARAMETERS};
use crate::reference_sequences::SequenceStore;
use crate::db::{DbWriter};
use crate::types::{RepeatsData};
use crate::types::ContigInfo;
use anyhow::Result;
use std::collections::HashSet;
use std::fs;
use std::path::Path;

pub(super) struct ReferenceProcessing {
    pub(super) repeats: Vec<RepeatsData>,
    pub(super) general_assessed_ids: Vec<i64>,
    pub(super) autoblast_secs: f64,
    pub(super) autoblast_rss_mb: f64,
    pub(super) gc_secs: [f64; 4],
    pub(super) gc_rss_mb: f64,
    pub(super) repeat_blob_secs: f64,
    pub(super) repeat_rss_mb: f64,
    pub(super) write_mags_secs: f64,
    pub(super) write_mags_rss_mb: f64,
}

pub(super) fn spool_sequences(
    contigs: &mut [ContigInfo],
    new_contigs_for_blast: &mut Option<Vec<ContigInfo>>,
    sequence_store: &mut Option<SequenceStore>,
    output_db: &Path,
) -> Result<()> {
    if sequence_store.is_none() {
        let directory = output_db
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let mut store = SequenceStore::new(directory)?;
        match new_contigs_for_blast.as_mut() {
            Some(new_contigs) => {
                store.push_batch(new_contigs)?;
                for contig in contigs.iter_mut() {
                    contig.sequence = None;
                }
            }
            None => store.push_batch(contigs)?,
        }
        *sequence_store = Some(store);
    }
    Ok(())
}

pub(super) fn has_sequence(
    index: usize,
    contig: &ContigInfo,
    store: Option<&SequenceStore>,
) -> bool {
    store.map_or(contig.sequence.is_some(), |store| store.has_sequence(index))
}

/// Shared writer/configuration/log ownership for the reference stages only.
pub(super) struct ReferenceProcessor<'a> {
    pub(super) writer: &'a DbWriter,
    pub(super) config: &'a ProcessConfig,
    pub(super) timing_file: &'a mut Option<fs::File>,
}

impl ReferenceProcessor<'_> {
    pub(super) fn process(
        mut self,
        contigs: &[ContigInfo],
        blast_contigs: &[ContigInfo],
        sequence_store: &mut Option<SequenceStore>,
        mag_contig_map: &[(String, Vec<String>)],
        keep_sequences: bool,
        is_extending: bool,
        repeats_from_db: Vec<RepeatsData>,
    ) -> Result<ReferenceProcessing> {
        let (n_contigs_with_seq, mut general_assessed_ids) =
            self.sequence_availability(blast_contigs, sequence_store.as_ref());
        let (repeats, autoblast_secs, autoblast_rss_mb) = self.run_blast(
            contigs,
            blast_contigs,
            sequence_store.as_ref(),
            mag_contig_map,
            n_contigs_with_seq,
            &mut general_assessed_ids,
            repeats_from_db,
        )?;
        self.write_blast_parameters(n_contigs_with_seq > 0, is_extending)?;
        let (gc_secs, gc_rss_mb) = reference_gc::write_gc(
            self.writer,
            blast_contigs,
            sequence_store,
            self.config,
            keep_sequences,
            self.timing_file,
        )?;
        self.checkpoint("GC", "  checkpoint (post-GC) ");
        let (repeat_blob_secs, repeat_rss_mb) =
            self.convert_repeat_blobs(blast_contigs, &general_assessed_ids)?;
        self.checkpoint("repeat blobs", "  checkpoint (post-rep)");
        let (write_mags_secs, write_mags_rss_mb) =
            self.write_mags(mag_contig_map, n_contigs_with_seq > 0)?;
        Ok(ReferenceProcessing {
            repeats,
            general_assessed_ids,
            autoblast_secs,
            autoblast_rss_mb,
            gc_secs,
            gc_rss_mb,
            repeat_blob_secs,
            repeat_rss_mb,
            write_mags_secs,
            write_mags_rss_mb,
        })
    }

    fn sequence_availability(
        &self,
        blast_contigs: &[ContigInfo],
        sequence_store: Option<&SequenceStore>,
    ) -> (usize, Vec<i64>) {
        let n_contigs_with_seq = blast_contigs
            .iter()
            .enumerate()
            .filter(|(i, c)| has_sequence(*i, c, sequence_store))
            .count();
        let general_assessed_ids = if self.config.blast.reference_search() {
            blast_contigs
                .iter()
                .enumerate()
                .filter(|(i, c)| has_sequence(*i, c, sequence_store))
                .filter_map(|(_, c)| self.writer.get_contig_id(&c.name))
                .collect::<Vec<_>>()
        } else {
            Vec::new()
        };
        (n_contigs_with_seq, general_assessed_ids)
    }

    fn run_blast(
        &mut self,
        contigs: &[ContigInfo],
        blast_contigs: &[ContigInfo],
        sequence_store: Option<&SequenceStore>,
        mag_contig_map: &[(String, Vec<String>)],
        n_contigs_with_seq: usize,
        general_assessed_ids: &mut Vec<i64>,
        repeats_from_db: Vec<RepeatsData>,
    ) -> Result<(Vec<RepeatsData>, f64, f64)> {
        let t_autoblast = if self.config.enable_timing {
            Some(std::time::Instant::now())
        } else {
            None
        };
        let repeats = self.search_repeats(
            contigs,
            blast_contigs,
            sequence_store,
            mag_contig_map,
            n_contigs_with_seq > 0,
            general_assessed_ids,
        )?;
        let autoblast_secs = t_autoblast
            .map(|t| t.elapsed().as_secs_f64())
            .unwrap_or(0.0);
        let autoblast_rss_mb = if self.config.enable_timing {
            get_rss_mb()
        } else {
            0.0
        };
        if let Some(ref mut f) = self.timing_file {
            use std::io::Write;
            let _ = writeln!(f, "  Contigs with sequence: {}", n_contigs_with_seq);
            let _ = writeln!(
                f,
                "  Autoblast            : {:>10.3} s  [RSS: {:.0} MB]",
                autoblast_secs, autoblast_rss_mb
            );
            let _ = f.flush();
        }
        let repeats = if repeats.is_empty() && !repeats_from_db.is_empty() {
            repeats_from_db
        } else {
            repeats
        };
        Ok((repeats, autoblast_secs, autoblast_rss_mb))
    }

    fn search_repeats(
        &self,
        contigs: &[ContigInfo],
        blast_contigs: &[ContigInfo],
        sequence_store: Option<&SequenceStore>,
        mag_contig_map: &[(String, Vec<String>)],
        has_sequences: bool,
        general_assessed_ids: &mut Vec<i64>,
    ) -> Result<Vec<RepeatsData>> {
        Ok(if self.config.blast == BlastMode::All {
            let (assessed, hit_count) = reference_blast::run_global(self.writer, contigs)?;
            *general_assessed_ids = assessed;
            eprintln!("Reference BLAST all: {hit_count} inter-contig hits read (including matches between contigs)");
            Vec::new()
        } else if self.config.blast.reference_search() && has_sequences {
            if self.config.blast == BlastMode::Mag {
                self.search_mags(blast_contigs, mag_contig_map, sequence_store)?
            } else {
                let reps = run_autoblast(blast_contigs, sequence_store)?;
                self.writer.write_repeats(&reps)?;
                self.writer.compute_duplication_percentages(&reps)?;
                reps
            }
        } else {
            if !self.config.blast.reference_search() && has_sequences {
                eprintln!();
                eprintln!("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
                eprintln!("### BLAST repeat detection: skipped (use --blast all to enable)");
            }
            Vec::new()
        })
    }

    fn search_mags(
        &self,
        blast_contigs: &[ContigInfo],
        mag_contig_map: &[(String, Vec<String>)],
        sequence_store: Option<&SequenceStore>,
    ) -> Result<Vec<RepeatsData>> {
        let filtered_manifest = filtered_mag_manifest(blast_contigs, mag_contig_map);
        let (reps, inter_count) = run_mag_interblast(
            blast_contigs,
            &filtered_manifest,
            self.writer,
            sequence_store,
        )?;
        self.writer.compute_duplication_percentages(&reps)?;
        eprintln!("Reference MAG BLAST: {inter_count} inter-contig hits read");
        Ok(reps)
    }

    fn write_blast_parameters(&self, has_sequences: bool, is_extending: bool) -> Result<()> {
        if self.config.blast.reference_search() && has_sequences {
            let compatible: bool = self
                .writer
                .lock_conn()?
                .query_row(
                    "SELECT Value=? FROM Database_metadata WHERE Key='Blast_parameters'",
                    duckdb::params![BLAST_PARAMETERS],
                    |r| r.get(0),
                )
                .unwrap_or(false);
            if !is_extending || compatible {
                self.writer.write_blast_parameters()?;
            }
        }
        Ok(())
    }

    fn convert_repeat_blobs(
        &mut self,
        blast_contigs: &[ContigInfo],
        general_assessed_ids: &[i64],
    ) -> Result<(f64, f64)> {
        let global_collection = self.config.blast == BlastMode::All;
        let t_repeat_blob = if self.config.enable_timing {
            Some(std::time::Instant::now())
        } else {
            None
        };
        let new_contig_ids: Vec<i64> = blast_contigs
            .iter()
            .filter_map(|c| self.writer.get_contig_id(&c.name))
            .collect();
        self.writer.convert_repeat_blobs(if global_collection {
            general_assessed_ids
        } else {
            &new_contig_ids
        })?;
        let repeat_blob_secs = t_repeat_blob
            .map(|t| t.elapsed().as_secs_f64())
            .unwrap_or(0.0);
        let repeat_rss_mb = if self.config.enable_timing {
            get_rss_mb()
        } else {
            0.0
        };
        if let Some(ref mut f) = self.timing_file {
            use std::io::Write;
            let _ = writeln!(
                f,
                "  Repeat blob conversion: {:>9.3} s  [RSS: {:.0} MB]",
                repeat_blob_secs, repeat_rss_mb
            );
            let _ = f.flush();
        }
        Ok((repeat_blob_secs, repeat_rss_mb))
    }

    fn checkpoint(&mut self, phase: &str, label: &str) {
        let rss_before = if self.config.enable_timing {
            get_rss_mb()
        } else {
            0.0
        };
        let t_ckpt = std::time::Instant::now();
        if let Err(e) = self.writer.checkpoint() {
            eprintln!("WARNING: checkpoint after {} failed: {}", phase, e);
        }
        if self.config.enable_timing {
            let rss_after = get_rss_mb();
            let ckpt_secs = t_ckpt.elapsed().as_secs_f64();
            if let Some(ref mut f) = self.timing_file {
                use std::io::Write;
                let _ = writeln!(
                    f,
                    "{}: {:>10.3} s  [RSS: {:.0} → {:.0} MB]",
                    label, ckpt_secs, rss_before, rss_after
                );
            }
        }
    }

    fn write_mags(
        &mut self,
        mag_contig_map: &[(String, Vec<String>)],
        has_sequences: bool,
    ) -> Result<(f64, f64)> {
        let global_collection = self.config.blast == BlastMode::All;
        let t_write_mags = if self.config.enable_timing {
            Some(std::time::Instant::now())
        } else {
            None
        };
        if self.config.view_mode == ViewMode::Mag && !mag_contig_map.is_empty() {
            eprintln!();
            eprintln!("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
            eprintln!(
                "### Writing {} MAGs ({} associations)...",
                mag_contig_map.len(),
                mag_contig_map.iter().map(|(_, v)| v.len()).sum::<usize>(),
            );
            self.writer.write_mags(mag_contig_map)?;
        }
        // Membership must exist before deriving explicitly within-MAG tracks.
        if self.config.blast.reference_search() && (global_collection || has_sequences) {
            self.writer.write_intercontig_hit_features()?;
        }
        let write_mags_secs = t_write_mags
            .map(|t| t.elapsed().as_secs_f64())
            .unwrap_or(0.0);
        let write_mags_rss_mb = if self.config.enable_timing {
            get_rss_mb()
        } else {
            0.0
        };
        if let Some(ref mut f) = self.timing_file {
            use std::io::Write;
            let _ = writeln!(
                f,
                "  Write MAGs           : {:>10.3} s  [RSS: {:.0} MB]",
                write_mags_secs, write_mags_rss_mb
            );
            let _ = f.flush();
        }
        Ok((write_mags_secs, write_mags_rss_mb))
    }
}

fn filtered_mag_manifest(
    blast_contigs: &[ContigInfo],
    mag_contig_map: &[(String, Vec<String>)],
) -> Vec<(String, Vec<String>)> {
    let blast_names: HashSet<&str> = blast_contigs.iter().map(|c| c.name.as_str()).collect();
    let filtered_manifest: Vec<(String, Vec<String>)> = mag_contig_map
        .iter()
        .map(|(mn, members)| {
            let kept: Vec<String> = members
                .iter()
                .filter(|n| blast_names.contains(n.as_str()))
                .cloned()
                .collect();
            (mn.clone(), kept)
        })
        .filter(|(_, m)| !m.is_empty())
        .collect();

    filtered_manifest
}

#[cfg(test)]
mod tests;
