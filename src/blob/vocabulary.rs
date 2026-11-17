//! Stable feature, codon, and amino acid identifiers.

/// Standard codon table for encoding codon_id (0-63).
pub const CODON_TABLE: &[&str] = &[
    "AAA", "AAC", "AAG", "AAT", "ACA", "ACC", "ACG", "ACT", "AGA", "AGC", "AGG", "AGT", "ATA",
    "ATC", "ATG", "ATT", "CAA", "CAC", "CAG", "CAT", "CCA", "CCC", "CCG", "CCT", "CGA", "CGC",
    "CGG", "CGT", "CTA", "CTC", "CTG", "CTT", "GAA", "GAC", "GAG", "GAT", "GCA", "GCC", "GCG",
    "GCT", "GGA", "GGC", "GGG", "GGT", "GTA", "GTC", "GTG", "GTT", "TAA", "TAC", "TAG", "TAT",
    "TCA", "TCC", "TCG", "TCT", "TGA", "TGC", "TGG", "TGT", "TTA", "TTC", "TTG", "TTT",
];

/// Amino acid table for encoding aa_id (0-20).
pub const AMINO_ACID_TABLE: &[&str] = &[
    "A (Alanine)",
    "C (Cysteine)",
    "D (Aspartic acid)",
    "E (Glutamic acid)",
    "F (Phenylalanine)",
    "G (Glycine)",
    "H (Histidine)",
    "I (Isoleucine)",
    "K (Lysine)",
    "L (Leucine)",
    "M (Methionine)",
    "N (Asparagine)",
    "P (Proline)",
    "Q (Glutamine)",
    "R (Arginine)",
    "S (Serine)",
    "T (Threonine)",
    "V (Valine)",
    "W (Tryptophan)",
    "Y (Tyrosine)",
    "* (Stop)",
];

/// Codon category encoding: text → u8.
pub fn codon_category_to_id(category: &str) -> u8 {
    match category {
        "Synonymous" => 0,
        "Non-synonymous" => 1,
        "Intergenic" => 2,
        _ => 255,
    }
}

/// Codon string → u8 id (0-63).
pub fn codon_to_id(codon: &str) -> u8 {
    CODON_TABLE
        .iter()
        .position(|&c| c == codon)
        .map(|p| p as u8)
        .unwrap_or(255)
}

/// Amino acid description string → u8 id (0-20).
pub fn aa_to_id(aa: &str) -> u8 {
    AMINO_ACID_TABLE
        .iter()
        .position(|&a| a == aa)
        .map(|p| p as u8)
        .unwrap_or(255)
}

/// Map feature name to a feature_id for the Feature_blob table.
/// Returns the 1-based index into VARIABLES, or None if not found.
pub fn feature_id(name: &str) -> Option<u16> {
    use crate::types::VARIABLES;
    VARIABLES
        .iter()
        .position(|v| v.name == name)
        .map(|i| (i + 1) as u16)
}
