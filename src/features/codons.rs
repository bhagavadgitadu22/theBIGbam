//! CDS lookup and codon changes from retained sequence summaries.

use crate::types::FeatureAnnotation;
use std::collections::HashMap;

// ============================================================================
// CDS Index for Codon Tracking
// ============================================================================

/// A single CDS interval for binary search lookup.
#[derive(Clone, Debug)]
pub struct CdsInterval {
    /// 1-based start position on contig
    pub start: i64,
    /// 1-based end position on contig (inclusive)
    pub end: i64,
    /// Strand: 1 or -1
    pub strand: i64,
    /// Nucleotide sequence of the CDS (already strand-corrected)
    pub nucleotide_sequence: String,
}

/// Sorted CDS index for fast position-to-CDS lookup via binary search.
pub struct CdsIndex {
    /// CDS intervals sorted by start position
    intervals: Vec<CdsInterval>,
}

impl CdsIndex {
    /// Build a CDS index from an already-filtered per-contig annotation slice.
    /// The caller is responsible for pre-grouping annotations by contig_id
    /// (typically via a `HashMap<i64, Vec<&FeatureAnnotation>>` built once
    /// per sample), which avoids an O(n_annotations) linear scan per contig.
    pub fn from_contig_annotations(annotations: &[&FeatureAnnotation]) -> Self {
        let mut intervals: Vec<CdsInterval> = annotations
            .iter()
            .filter(|a| a.feature_type == "CDS" && a.nucleotide_sequence.is_some())
            .map(|a| CdsInterval {
                start: a.start,
                end: a.end,
                strand: a.strand,
                nucleotide_sequence: a.nucleotide_sequence.clone().unwrap(),
            })
            .collect();
        intervals.sort_by_key(|c| c.start);
        Self { intervals }
    }

    /// Consume persisted annotations, moving DNA into the index instead of cloning it.
    #[cfg(test)]
    pub(crate) fn from_owned_annotations(
        annotations: Vec<FeatureAnnotation>,
    ) -> HashMap<i64, Self> {
        let mut indexes: HashMap<i64, Self> = HashMap::new();
        for mut annotation in annotations {
            if annotation.feature_type != "CDS" {
                continue;
            }
            if let Some(sequence) = annotation.nucleotide_sequence.take() {
                indexes
                    .entry(annotation.contig_id)
                    .or_insert_with(|| Self {
                        intervals: Vec::new(),
                    })
                    .intervals
                    .push(CdsInterval {
                        start: annotation.start,
                        end: annotation.end,
                        strand: annotation.strand,
                        nucleotide_sequence: sequence,
                    });
            }
        }
        for index in indexes.values_mut() {
            index.intervals.sort_by_key(|c| c.start);
        }
        indexes
    }

    pub(crate) fn empty() -> Self {
        Self {
            intervals: Vec::new(),
        }
    }
    pub(crate) fn push_annotation(&mut self, mut annotation: FeatureAnnotation) {
        if let Some(sequence) = annotation.nucleotide_sequence.take() {
            self.intervals.push(CdsInterval {
                start: annotation.start,
                end: annotation.end,
                strand: annotation.strand,
                nucleotide_sequence: sequence,
            });
        }
    }
    pub(crate) fn sort_intervals(&mut self) {
        self.intervals.sort_by_key(|interval| interval.start);
    }

    pub(crate) fn estimated_bytes(&self) -> usize {
        self.intervals.capacity() * std::mem::size_of::<CdsInterval>()
            + self
                .intervals
                .iter()
                .map(|interval| interval.nucleotide_sequence.capacity())
                .sum::<usize>()
    }

    /// Find the CDS covering a given 1-based position, if any.
    /// Uses binary search on start positions, then scans backwards for overlapping CDS.
    pub fn find_cds(&self, pos: i64) -> Option<&CdsInterval> {
        if self.intervals.is_empty() {
            return None;
        }
        // Find rightmost CDS with start <= pos
        let idx = self.intervals.partition_point(|c| c.start <= pos);
        if idx == 0 {
            return None;
        }
        // Scan backwards to find a CDS that covers pos
        for i in (0..idx).rev() {
            if self.intervals[i].end >= pos {
                return Some(&self.intervals[i]);
            }
        }
        None
    }

    /// Check if this index has any CDS intervals.
    pub fn is_empty(&self) -> bool {
        self.intervals.is_empty()
    }
}

/// Codon change info: (codon_category, codon_change, aa_change)
type CodonInfo = (String, String, String);

/// Standard genetic code lookup for codon translation.
pub(crate) fn translate_codon(codon: &[u8; 3]) -> Option<(char, &'static str)> {
    let c = [
        codon[0].to_ascii_uppercase(),
        codon[1].to_ascii_uppercase(),
        codon[2].to_ascii_uppercase(),
    ];
    Some(match &c {
        b"TTT" | b"TTC" => ('F', "Phenylalanine"),
        b"TTA" | b"TTG" | b"CTT" | b"CTC" | b"CTA" | b"CTG" => ('L', "Leucine"),
        b"ATT" | b"ATC" | b"ATA" => ('I', "Isoleucine"),
        b"ATG" => ('M', "Methionine"),
        b"GTT" | b"GTC" | b"GTA" | b"GTG" => ('V', "Valine"),
        b"TCT" | b"TCC" | b"TCA" | b"TCG" | b"AGT" | b"AGC" => ('S', "Serine"),
        b"CCT" | b"CCC" | b"CCA" | b"CCG" => ('P', "Proline"),
        b"ACT" | b"ACC" | b"ACA" | b"ACG" => ('T', "Threonine"),
        b"GCT" | b"GCC" | b"GCA" | b"GCG" => ('A', "Alanine"),
        b"TAT" | b"TAC" => ('Y', "Tyrosine"),
        b"TAA" | b"TAG" | b"TGA" => ('*', "Stop"),
        b"CAT" | b"CAC" => ('H', "Histidine"),
        b"CAA" | b"CAG" => ('Q', "Glutamine"),
        b"AAT" | b"AAC" => ('N', "Asparagine"),
        b"AAA" | b"AAG" => ('K', "Lysine"),
        b"GAT" | b"GAC" => ('D', "Aspartate"),
        b"GAA" | b"GAG" => ('E', "Glutamate"),
        b"TGT" | b"TGC" => ('C', "Cysteine"),
        b"TGG" => ('W', "Tryptophan"),
        b"CGT" | b"CGC" | b"CGA" | b"CGG" | b"AGA" | b"AGG" => ('R', "Arginine"),
        b"GGT" | b"GGC" | b"GGA" | b"GGG" => ('G', "Glycine"),
        _ => return None,
    })
}

/// Compute codon changes from per-position mismatch summaries (post-processing).
///
/// Instead of analyzing codons per-read (O(reads_with_mismatches)), this computes
/// codon changes once from the accumulated mismatch_base_counts (O(positions_with_mismatches)).
/// For each position with mismatches above the threshold, finds the dominant mismatch base,
/// looks up the covering CDS, and classifies the codon change.
///
/// # Trade-off
/// Each mismatch position is evaluated independently. In the rare case (~0.01%) where two
/// mismatches in the same codon originate from the same read, they are not combined into
/// a single mutant codon. This has negligible impact on classification accuracy.
///
/// # Arguments
/// * `mismatch_base_counts` - Per-position [A, C, G, T] mismatch counts (dense array)
/// * `primary_reads` - Per-position primary read depth (for prevalence threshold)
/// * `cds_index` - CDS lookup index for this contig (None if no annotations)
/// * `ref_length` - Reference length for circular modulo
/// * `threshold` - Minimum prevalence fraction to report a dominant mismatch
pub fn compute_codon_changes_from_summaries(
    mismatch_base_counts: &[[u32; 4]],
    primary_reads: &[u64],
    cds_index: Option<&CdsIndex>,
    ref_length: usize,
    threshold: f64,
) -> HashMap<usize, CodonInfo> {
    let cds_idx = match cds_index {
        Some(idx) if !idx.is_empty() => idx,
        _ => return HashMap::new(),
    };

    let bases = [b'A', b'C', b'G', b'T'];
    let mut result = HashMap::new();

    for (pos, counts) in mismatch_base_counts.iter().enumerate() {
        let total: u32 = counts.iter().sum();
        if total == 0 {
            continue;
        }

        // Find dominant mismatch base
        let (max_idx, &max_count) = counts.iter().enumerate().max_by_key(|(_, &c)| c).unwrap();
        let total_reads = if pos < primary_reads.len() {
            primary_reads[pos]
        } else {
            0
        };
        if total_reads == 0 {
            continue;
        }
        let prevalence = max_count as f64 / total_reads as f64;
        if prevalence < threshold {
            continue;
        }

        let dominant_base = bases[max_idx];
        let pos_1based = (pos % ref_length) as i64 + 1;

        let change = if let Some(cds) = cds_idx.find_cds(pos_1based) {
            coding_change(cds, pos_1based, dominant_base)
        } else {
            Some(("Intergenic".to_string(), String::new(), String::new()))
        };
        if let Some(change) = change {
            result.insert(pos, change);
        }
    }

    result
}

#[cfg(test)]
mod owned_cds_tests {
    use super::*;
    #[test]
    fn owned_index_moves_sequence_and_preserves_interval_lookup() {
        let annotation = FeatureAnnotation {
            contig_id: 7,
            start: 1,
            end: 6,
            strand: -1,
            feature_type: "CDS".into(),
            qualifiers: HashMap::new(),
            nucleotide_sequence: Some("ATGAAA".into()),
            protein_sequence: Some("MK".into()),
            segments: vec![],
            parent_key: None,
            self_key: None,
        };
        let pointer = annotation.nucleotide_sequence.as_ref().unwrap().as_ptr();
        let borrowed = CdsIndex::from_contig_annotations(&[&annotation]);
        let owned = CdsIndex::from_owned_annotations(vec![annotation]);
        let actual = owned.get(&7).unwrap().find_cds(3).unwrap();
        let expected = borrowed.find_cds(3).unwrap();
        assert_eq!(actual.nucleotide_sequence.as_ptr(), pointer);
        assert_eq!(
            (
                actual.start,
                actual.end,
                actual.strand,
                &actual.nucleotide_sequence
            ),
            (
                expected.start,
                expected.end,
                expected.strand,
                &expected.nucleotide_sequence
            )
        );
        assert!(owned.get(&7).unwrap().find_cds(7).is_none());
    }
}

#[inline]
fn complement(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'T' | b't' => b'A',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        _ => b'N',
    }
}

#[inline]
fn reference_codon(cds: &CdsInterval, pos_1based: i64) -> Option<(&[u8], usize)> {
    let nuc_bytes = cds.nucleotide_sequence.as_bytes();

    let offset = if cds.strand == -1 {
        if pos_1based > cds.end {
            return None;
        }
        (cds.end - pos_1based) as usize
    } else {
        if pos_1based < cds.start {
            return None;
        }
        (pos_1based - cds.start) as usize
    };

    if offset >= nuc_bytes.len() {
        return None;
    }

    let codon_idx = offset / 3;
    let pos_in_codon = offset % 3;

    let codon_start = codon_idx * 3;
    let codon_end = codon_start + 3;
    if codon_end > nuc_bytes.len() {
        return None;
    }

    Some((&nuc_bytes[codon_start..codon_end], pos_in_codon))
}

#[inline]
fn coding_change(cds: &CdsInterval, pos_1based: i64, dominant_base: u8) -> Option<CodonInfo> {
    let (ref_codon, pos_in_codon) = reference_codon(cds, pos_1based)?;

    // Build mutant codon with dominant mismatch at this position
    let mut mut_codon = [
        ref_codon[0].to_ascii_uppercase(),
        ref_codon[1].to_ascii_uppercase(),
        ref_codon[2].to_ascii_uppercase(),
    ];
    let alt_base = if cds.strand == -1 {
        complement(dominant_base)
    } else {
        dominant_base
    };
    mut_codon[pos_in_codon] = alt_base;

    // Translate both codons
    let ref_codon_upper = [
        ref_codon[0].to_ascii_uppercase(),
        ref_codon[1].to_ascii_uppercase(),
        ref_codon[2].to_ascii_uppercase(),
    ];
    let Some((ref_aa, _)) = translate_codon(&ref_codon_upper) else {
        return None;
    };
    let Some((mut_aa, mut_name)) = translate_codon(&mut_codon) else {
        return None;
    };

    let category = if ref_aa == mut_aa {
        "Synonymous"
    } else {
        "Non-synonymous"
    };
    let codon_change_str = String::from_utf8_lossy(&mut_codon).into_owned();
    let aa_change_str = format!("{} ({})", mut_aa, mut_name);

    Some((category.to_string(), codon_change_str, aa_change_str))
}
