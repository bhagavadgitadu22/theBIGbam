//! Annotation file parsing functions.
//!
//! Detection/dispatch lives here; `genbank` and `gff3` retain their distinct
//! qualifier and parent-resolution policies. `fasta` reads sequence records;
//! `sequences` derives annotation DNA/protein from the assembled contigs.
//!
//! # Overview
//!
//! This module parses annotation files in multiple formats to extract:
//! - Contig information (name, length)
//! - Gene annotations (start, end, strand, product, function, phrog)
//!
//! # Supported Formats
//!
//! - **GenBank** (`.gbk`, `.gbff`): Standard NCBI flat-file format
//! - **GFF3** (`.gff`, `.gff3`): Generic Feature Format version 3
//!
//! # Usage
//!
//! `parse_annotations` detects the format from the file extension.
//! ```rust
//! use thebigbam_rs::parse_annotations;
//!
//! let directory = tempfile::tempdir()?;
//! let path = directory.path().join("example.gff3");
//! std::fs::write(&path, concat!(
//!     "##gff-version 3\n",
//!     "ctg1\t.\tgene\t1\t12\t.\t+\t.\tID=g1\n",
//!     "ctg1\t.\tCDS\t1\t9\t.\t+\t0\tParent=g1\n",
//! ))?;
//! let (contigs, annotations, qualifiers) = parse_annotations(&path)?;
//! assert_eq!(contigs.len(), 1);
//! // The gene contributes to contig length. Only the CDS becomes an annotation.
//! assert_eq!(contigs[0].length, 12);
//! assert_eq!(annotations.len(), 1);
//! assert_eq!(annotations[0].feature_type, "CDS");
//! assert!(qualifiers.is_empty());
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! Pharokka-specific fields (`phrog`, `function` categories) are extracted
//! automatically when present — no annotation tool flag needed.

use anyhow::{anyhow, Result};
use std::collections::HashMap;
use std::path::Path;

use crate::types::{ContigInfo, FeatureAnnotation};

// ============================================================================
// Format Detection
// ============================================================================

/// Supported annotation file formats.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AnnotationFormat {
    /// GenBank format (.gbk, .gbff, .gb)
    GenBank,
    /// GFF3 format (.gff, .gff3)
    Gff3,
}

/// Detect the annotation format from file extension.
fn detect_format(path: &Path) -> Result<AnnotationFormat> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.to_lowercase())
        .unwrap_or_default();

    match ext.as_str() {
        "gbk" | "gbff" | "gb" | "genbank" => Ok(AnnotationFormat::GenBank),
        "gff" | "gff3" => Ok(AnnotationFormat::Gff3),
        _ => Err(anyhow!(
            "Unknown annotation file format: '{}'. Supported extensions: .gbk, .gbff, .gb, .gff, .gff3",
            ext
        )),
    }
}

/// Returns true if the path has a recognized annotation file extension.
pub fn is_annotation_file(path: &Path) -> bool {
    path.extension()
        .and_then(|e| e.to_str())
        .map(|e| {
            matches!(
                e.to_lowercase().as_str(),
                "gbk" | "gbff" | "gb" | "genbank" | "gff" | "gff3"
            )
        })
        .unwrap_or(false)
}

/// Returns true if the path has a recognized FASTA file extension.
pub fn is_fasta_file(path: &Path) -> bool {
    path.extension()
        .and_then(|e| e.to_str())
        .map(|e| matches!(e.to_lowercase().as_str(), "fa" | "fasta" | "fna"))
        .unwrap_or(false)
}

// ============================================================================
// Main Entry Point
// ============================================================================

/// Parse annotation file and extract contigs, annotations, and contig-level qualifiers.
///
/// This is the main entry point that auto-detects file format based on extension.
///
/// # Arguments
/// * `path` - Path to the annotation file (.gbk, .gbff, .gff, .gff3)
///
/// # Returns
/// A tuple of (contigs, annotations, contig_qualifiers) where:
/// - contigs: Vector of ContigInfo with name and length
/// - annotations: Vector of FeatureAnnotation with feature details
/// - contig_qualifiers: Vector of (contig_id, HashMap) from source features
pub fn parse_annotations(
    path: &Path,
) -> Result<(
    Vec<ContigInfo>,
    Vec<FeatureAnnotation>,
    Vec<(i64, HashMap<String, String>)>,
)> {
    let format = detect_format(path)?;

    match format {
        AnnotationFormat::GenBank => parse_genbank(path),
        AnnotationFormat::Gff3 => parse_gff3(path),
    }
}

mod fasta;
mod genbank;
mod gff3;
mod sequences;

pub use fasta::parse_fasta;
pub use genbank::parse_genbank;
pub use gff3::parse_gff3;
#[cfg(test)]
use gff3::parse_gff3_attributes;
pub use sequences::compute_annotation_sequences;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_gff3_attributes() {
        let attrs = parse_gff3_attributes("ID=cds1;Name=test;product=hypothetical protein");
        assert_eq!(attrs.get("ID"), Some(&"cds1".to_string()));
        assert_eq!(attrs.get("Name"), Some(&"test".to_string()));
        assert_eq!(
            attrs.get("product"),
            Some(&"hypothetical protein".to_string())
        );
    }

    #[test]
    fn test_parse_gff3_attributes_with_escapes() {
        let attrs = parse_gff3_attributes("Name=test%3Bvalue;product=a%3Db");
        assert_eq!(attrs.get("Name"), Some(&"test;value".to_string()));
        assert_eq!(attrs.get("product"), Some(&"a=b".to_string()));
    }

    #[test]
    fn test_detect_format() {
        assert_eq!(
            detect_format(Path::new("test.gbk")).unwrap(),
            AnnotationFormat::GenBank
        );
        assert_eq!(
            detect_format(Path::new("test.gbff")).unwrap(),
            AnnotationFormat::GenBank
        );
        assert_eq!(
            detect_format(Path::new("test.gff")).unwrap(),
            AnnotationFormat::Gff3
        );
        assert_eq!(
            detect_format(Path::new("test.gff3")).unwrap(),
            AnnotationFormat::Gff3
        );
        assert!(detect_format(Path::new("test.txt")).is_err());
    }
}
