//! Standard genetic-code metadata and synonymous/nonsynonymous site counts.

use anyhow::{Context, Result};
use duckdb::{params, Connection};

use crate::features::translate_codon;

// Standard genetic code: (codon, 1-letter AA, full name, 3-letter label, color)
// Colors by biochemical property:
//   Hydrophobic aliphatic (G,A,V,L,I,P): #2d6a4f
//   Aromatic (F,W,Y): #b5838d
//   Polar uncharged (S,T,N,Q,C,M): #457b9d
//   Positively charged (K,R,H): #9b2226
//   Negatively charged (D,E): #e9c46a
//   Stop (*): #6a3d9a
const CODONS: &[(&str, &str, &str, &str, &str)] = &[
    ("TTT", "F", "Phenylalanine", "Phe", "#b5838d"),
    ("TTC", "F", "Phenylalanine", "Phe", "#b5838d"),
    ("TTA", "L", "Leucine", "Leu", "#2d6a4f"),
    ("TTG", "L", "Leucine", "Leu", "#2d6a4f"),
    ("TCT", "S", "Serine", "Ser", "#457b9d"),
    ("TCC", "S", "Serine", "Ser", "#457b9d"),
    ("TCA", "S", "Serine", "Ser", "#457b9d"),
    ("TCG", "S", "Serine", "Ser", "#457b9d"),
    ("TAT", "Y", "Tyrosine", "Tyr", "#b5838d"),
    ("TAC", "Y", "Tyrosine", "Tyr", "#b5838d"),
    ("TAA", "*", "Stop", "*", "#6a3d9a"),
    ("TAG", "*", "Stop", "*", "#6a3d9a"),
    ("TGT", "C", "Cysteine", "Cys", "#457b9d"),
    ("TGC", "C", "Cysteine", "Cys", "#457b9d"),
    ("TGA", "*", "Stop", "*", "#6a3d9a"),
    ("TGG", "W", "Tryptophan", "Trp", "#b5838d"),
    ("CTT", "L", "Leucine", "Leu", "#2d6a4f"),
    ("CTC", "L", "Leucine", "Leu", "#2d6a4f"),
    ("CTA", "L", "Leucine", "Leu", "#2d6a4f"),
    ("CTG", "L", "Leucine", "Leu", "#2d6a4f"),
    ("CCT", "P", "Proline", "Pro", "#2d6a4f"),
    ("CCC", "P", "Proline", "Pro", "#2d6a4f"),
    ("CCA", "P", "Proline", "Pro", "#2d6a4f"),
    ("CCG", "P", "Proline", "Pro", "#2d6a4f"),
    ("CAT", "H", "Histidine", "His", "#9b2226"),
    ("CAC", "H", "Histidine", "His", "#9b2226"),
    ("CAA", "Q", "Glutamine", "Gln", "#457b9d"),
    ("CAG", "Q", "Glutamine", "Gln", "#457b9d"),
    ("CGT", "R", "Arginine", "Arg", "#9b2226"),
    ("CGC", "R", "Arginine", "Arg", "#9b2226"),
    ("CGA", "R", "Arginine", "Arg", "#9b2226"),
    ("CGG", "R", "Arginine", "Arg", "#9b2226"),
    ("ATT", "I", "Isoleucine", "Ile", "#2d6a4f"),
    ("ATC", "I", "Isoleucine", "Ile", "#2d6a4f"),
    ("ATA", "I", "Isoleucine", "Ile", "#2d6a4f"),
    ("ATG", "M", "Methionine", "Met", "#457b9d"),
    ("ACT", "T", "Threonine", "Thr", "#457b9d"),
    ("ACC", "T", "Threonine", "Thr", "#457b9d"),
    ("ACA", "T", "Threonine", "Thr", "#457b9d"),
    ("ACG", "T", "Threonine", "Thr", "#457b9d"),
    ("AAT", "N", "Asparagine", "Asn", "#457b9d"),
    ("AAC", "N", "Asparagine", "Asn", "#457b9d"),
    ("AAA", "K", "Lysine", "Lys", "#9b2226"),
    ("AAG", "K", "Lysine", "Lys", "#9b2226"),
    ("AGT", "S", "Serine", "Ser", "#457b9d"),
    ("AGC", "S", "Serine", "Ser", "#457b9d"),
    ("AGA", "R", "Arginine", "Arg", "#9b2226"),
    ("AGG", "R", "Arginine", "Arg", "#9b2226"),
    ("GTT", "V", "Valine", "Val", "#2d6a4f"),
    ("GTC", "V", "Valine", "Val", "#2d6a4f"),
    ("GTA", "V", "Valine", "Val", "#2d6a4f"),
    ("GTG", "V", "Valine", "Val", "#2d6a4f"),
    ("GCT", "A", "Alanine", "Ala", "#2d6a4f"),
    ("GCC", "A", "Alanine", "Ala", "#2d6a4f"),
    ("GCA", "A", "Alanine", "Ala", "#2d6a4f"),
    ("GCG", "A", "Alanine", "Ala", "#2d6a4f"),
    ("GAT", "D", "Aspartate", "Asp", "#e9c46a"),
    ("GAC", "D", "Aspartate", "Asp", "#e9c46a"),
    ("GAA", "E", "Glutamate", "Glu", "#e9c46a"),
    ("GAG", "E", "Glutamate", "Glu", "#e9c46a"),
    ("GGT", "G", "Glycine", "Gly", "#2d6a4f"),
    ("GGC", "G", "Glycine", "Gly", "#2d6a4f"),
    ("GGA", "G", "Glycine", "Gly", "#2d6a4f"),
    ("GGG", "G", "Glycine", "Gly", "#2d6a4f"),
];

pub(crate) fn insert_codon_table(conn: &Connection) -> Result<()> {
    let mut appender = conn
        .appender("Codon_table")
        .context("Failed to create Codon_table appender")?;
    for &(codon, aa, name, label, color) in CODONS {
        appender.append_row(params![codon, aa, name, label, color])?;
    }
    appender
        .flush()
        .context("Failed to flush Codon_table appender")?;
    Ok(())
}

/// Count possible single-base changes, skipping ambiguous and stop codons.
pub(super) fn compute_sn_sites(nuc_seq: &str) -> (i64, i64) {
    nuc_seq
        .as_bytes()
        .chunks_exact(3)
        .map(codon_site_counts)
        .fold((0, 0), |(syn, nonsyn), (s, n)| (syn + s, nonsyn + n))
}

fn codon_site_counts(chunk: &[u8]) -> (i64, i64) {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut syn: i64 = 0;
    let mut nonsyn: i64 = 0;
    let Some((codon, orig_aa)) = normalize_and_translate_codon(chunk) else {
        return (0, 0);
    };
    if orig_aa == '*' {
        return (0, 0);
    }

    // Enumerate all 9 single-nucleotide changes
    for pos in 0..3 {
        for &alt in &BASES {
            if alt == codon[pos] {
                continue;
            }
            let mut mutant = codon;
            mutant[pos] = alt;
            if let Some((mut_aa, _)) = translate_codon(&mutant) {
                if mut_aa == orig_aa {
                    syn += 1;
                } else {
                    nonsyn += 1;
                }
            }
        }
    }
    (syn, nonsyn)
}

fn normalize_and_translate_codon(chunk: &[u8]) -> Option<([u8; 3], char)> {
    let codon: [u8; 3] = [
        chunk[0].to_ascii_uppercase(),
        chunk[1].to_ascii_uppercase(),
        chunk[2].to_ascii_uppercase(),
    ];

    // Skip codons with non-ACGT bases
    if !codon
        .iter()
        .all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T'))
    {
        return None;
    }

    // Translate the original codon; the caller skips stop codons
    let (orig_aa, _) = match translate_codon(&codon) {
        Some(v) => v,
        None => return None,
    };
    Some((codon, orig_aa))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn site_counts_match_single_codon_expectations() {
        assert_eq!(compute_sn_sites("ATG"), (0, 9));
        assert_eq!(compute_sn_sites("TTT"), (1, 8));
        assert_eq!(compute_sn_sites("GCT"), (3, 6));
        assert_eq!(compute_sn_sites("CTG"), (4, 5));
        for &(codon, amino_acid, _, _, _) in CODONS {
            let (synonymous, nonsynonymous) = compute_sn_sites(codon);
            let expected = if amino_acid == "*" { 0 } else { 9 };
            assert_eq!(synonymous + nonsynonymous, expected, "{codon}");
        }
    }

    #[test]
    fn site_counts_handle_case_stops_ambiguity_and_partial_codons() {
        assert_eq!(compute_sn_sites("atgNNNTAAtttGC"), (1, 17));
        assert_eq!(compute_sn_sites("TAATAGTGA"), (0, 0));
        assert_eq!(compute_sn_sites(""), (0, 0));
        assert_eq!(compute_sn_sites("AT"), (0, 0));
    }
}
