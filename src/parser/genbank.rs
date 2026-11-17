//! GenBank records, locations, qualifiers, and parent resolution.

use crate::types::{ContigInfo, FeatureAnnotation};
use anyhow::{anyhow, Context, Result};
use gb_io::reader::SeqReader;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

// ============================================================================
// GenBank Parser
// ============================================================================

/// Check if location is complemented (reverse strand).
fn is_complement(loc: &gb_io::seq::Location) -> bool {
    matches!(loc, gb_io::seq::Location::Complement(_))
}

/// Recursively walk a gb-io Location, flattening Join/Order parts and
/// stripping Complement wrappers, to produce a list of 1-based inclusive
/// (start, end) sub-intervals in the order they appear in the source file.
fn collect_ranges(loc: &gb_io::seq::Location, out: &mut Vec<(i64, i64)>) {
    use gb_io::seq::Location::*;
    match loc {
        // gb-io stores ranges 0-based half-open; convert to 1-based inclusive.
        Range((a, _), (b, _)) => out.push((*a + 1, *b)),
        Complement(inner) => collect_ranges(inner, out),
        Join(parts) | Order(parts) => {
            for p in parts {
                collect_ranges(p, out);
            }
        }
        // Bond, OneOf, External, Gap, etc. — not representable as a genomic
        // interval on this contig; silently skipped.
        _ => {}
    }
}

/// Extract (bounding_box, segments, strand) from a gb-io Location.
///
/// - `bounding_box` is `(min_start, max_end)` over all sub-intervals, 1-based inclusive.
/// - `segments` is the full list of sub-intervals when the location has more
///   than one part; empty for a single Range (no need for Annotation_segments rows).
/// - `strand` is -1 when the outermost wrapper is `Complement`, else 1.
fn extract_location(loc: &gb_io::seq::Location) -> Option<((i64, i64), Vec<(i64, i64)>, i64)> {
    let strand = if is_complement(loc) { -1i64 } else { 1i64 };
    let mut parts: Vec<(i64, i64)> = Vec::new();
    collect_ranges(loc, &mut parts);
    if parts.is_empty() {
        return None;
    }
    let bbox_start = parts.iter().map(|&(s, _)| s).min().unwrap();
    let bbox_end = parts.iter().map(|&(_, e)| e).max().unwrap();
    let segments = if parts.len() >= 2 { parts } else { Vec::new() };
    Some(((bbox_start, bbox_end), segments, strand))
}

/// Print context lines around a problematic area in the file
fn print_genbank_context(path: &Path, record_num: usize) {
    // Try to find the start of the problematic record by counting LOCUS lines
    if let Ok(file) = File::open(path) {
        let reader = BufReader::new(file);
        let mut locus_count = 0;
        let mut line_num = 0;
        let mut record_start_line = 0;

        for line in reader.lines() {
            line_num += 1;
            if let Ok(ref l) = line {
                if l.starts_with("LOCUS") {
                    locus_count += 1;
                    if locus_count == record_num {
                        record_start_line = line_num;
                    }
                }
            }
        }

        // Now print lines around the problematic record
        if record_start_line > 0 {
            eprintln!(
                "=== Context around record {} (starting at line {}) ===",
                record_num, record_start_line
            );
            if let Ok(file2) = File::open(path) {
                let reader2 = BufReader::new(file2);
                for (i, line) in reader2.lines().enumerate() {
                    let ln = i + 1;
                    // Print 50 lines from the start of the problematic record
                    if ln >= record_start_line && ln < record_start_line + 50 {
                        if let Ok(l) = line {
                            eprintln!("{:6}: {}", ln, l);
                        }
                    }
                }
            }
            eprintln!("=== End context ===");
        }
    }
}

/// Parse GenBank file and extract contigs and annotations.
///
/// Handles `.gbk`, `.gbff`, and `.gb` files using the gb_io crate.
///
/// Returns (contigs, annotations, contig_qualifiers) where contig_qualifiers
/// are (contig_id, HashMap) pairs extracted from "source" features.
pub fn parse_genbank(
    path: &Path,
) -> Result<(
    Vec<ContigInfo>,
    Vec<FeatureAnnotation>,
    Vec<(i64, HashMap<String, String>)>,
)> {
    let file = File::open(path).context("Failed to open GenBank file")?;
    let reader = SeqReader::new(file);

    let mut contigs = Vec::new();
    let mut annotations = Vec::new();
    let mut contig_qualifiers: Vec<(i64, HashMap<String, String>)> = Vec::new();
    let mut contig_id = 1i64;
    let mut record_num = 0usize;

    for result in reader {
        record_num += 1;
        let seq = match result {
            Ok(s) => s,
            Err(e) => {
                eprintln!(
                    "ERROR parsing GenBank record #{} in file: {}",
                    record_num,
                    path.display()
                );
                eprintln!("gb_io error: {:?}", e);
                print_genbank_context(path, record_num);
                return Err(anyhow!(
                    "Failed to parse GenBank record #{}: {}",
                    record_num,
                    e
                ));
            }
        };

        let name = seq
            .name
            .clone()
            .or_else(|| seq.version.clone())
            .unwrap_or_else(|| format!("contig_{}", contig_id));
        let mut aliases = Vec::new();
        if seq.name.is_some() {
            if let Some(ver) = &seq.version {
                if *ver != name {
                    aliases.push(ver.clone());
                }
            }
        }
        let length = seq.seq.len();

        // Extract sequence bytes for GC content computation
        let sequence = if seq.seq.is_empty() {
            None
        } else {
            Some(seq.seq.clone())
        };

        contigs.push(ContigInfo {
            name: name.clone(),
            aliases,
            length,
            sequence,
        });

        // Extract features
        let mut mrna_counter: usize = 0;
        let contig_feature_start = annotations.len();
        for feature in &seq.features {
            let feature_type = feature.kind.to_string();

            // Skip "source" — its qualifiers are stored as contig-level metadata
            if feature_type == "source" {
                // Collect source qualifiers for this contig
                let source_quals = collect_qualifiers(&feature.qualifiers);
                if !source_quals.is_empty() {
                    contig_qualifiers.push((contig_id, source_quals));
                }
                continue;
            }

            // Walk the Location tree: bbox + per-interval segments + strand.
            // Single-Range features yield empty `segments`; Join/Order features
            // carry the sub-intervals so we can store them in Annotation_segments.
            let ((start, end), segments, strand) = match extract_location(&feature.location) {
                Some(v) => v,
                None => continue,
            };

            // Collect all qualifiers from the feature
            let qualifiers = collect_qualifiers(&feature.qualifiers);

            // Assign a synthetic self_key for mRNA features so that CDS
            // containment matching (resolve_genbank_parents) can point at them.
            let self_key = if feature_type == "mRNA" {
                mrna_counter += 1;
                Some(format!("gbk_mrna_{}_{}", contig_id, mrna_counter))
            } else {
                None
            };

            annotations.push(FeatureAnnotation {
                contig_id,
                start,
                end,
                strand,
                feature_type,
                qualifiers,
                nucleotide_sequence: None,
                protein_sequence: None,
                segments,
                parent_key: None,
                self_key,
            });
        }

        // For GenBank: resolve CDS → mRNA relationships within this contig by
        // segment containment + shared locus_tag/gene. Runs once per contig so
        // the matching window is small.
        resolve_genbank_parents(&mut annotations[contig_feature_start..]);

        contig_id += 1;
    }

    Ok((contigs, annotations, contig_qualifiers))
}

/// Resolve CDS → mRNA parent links within a single GenBank contig's features.
///
/// GenBank has no explicit `Parent=` attribute, so we match each CDS against
/// the mRNAs sharing the same locus_tag (or gene as fallback) on the same
/// strand, keeping only the mRNA whose segments fully cover the CDS's
/// segments. If exactly one mRNA matches, we set the CDS's `parent_key` to
/// that mRNA's `self_key`; zero or multiple matches leave `parent_key = None`
/// and the CDS falls through to the per-locus first-occurrence rule.
fn resolve_genbank_parents(features: &mut [FeatureAnnotation]) {
    // Collect an immutable snapshot of (index, locus_key, self_key, strand, segments or bbox) for mRNAs.
    let mrnas: Vec<(usize, String, String, i64, Vec<(i64, i64)>)> = features
        .iter()
        .enumerate()
        .filter(|(_, f)| f.feature_type == "mRNA")
        .filter_map(|(i, f)| {
            let key = f
                .qualifiers
                .get("locus_tag")
                .or_else(|| f.qualifiers.get("gene"))
                .cloned()?;
            let sk = f.self_key.clone()?;
            // Use segments when present; otherwise fall back to a single bbox interval
            // (unspliced mRNA — rare but handled).
            let segs = if f.segments.is_empty() {
                vec![(f.start, f.end)]
            } else {
                f.segments.clone()
            };
            Some((i, key, sk, f.strand, segs))
        })
        .collect();

    if mrnas.is_empty() {
        return;
    }

    for cds in features.iter_mut() {
        if cds.feature_type != "CDS" {
            continue;
        }
        let cds_key = match cds
            .qualifiers
            .get("locus_tag")
            .or_else(|| cds.qualifiers.get("gene"))
        {
            Some(v) => v.clone(),
            None => continue,
        };
        let cds_segs: Vec<(i64, i64)> = if cds.segments.is_empty() {
            vec![(cds.start, cds.end)]
        } else {
            cds.segments.clone()
        };

        // A match requires: same locus_key, same strand, and every CDS segment
        // is fully contained in some mRNA segment.
        let mut matched: Option<&str> = None;
        let mut ambiguous = false;
        for (_, mrna_key, mrna_sk, mrna_strand, mrna_segs) in &mrnas {
            if *mrna_key != cds_key || *mrna_strand != cds.strand {
                continue;
            }
            let all_contained = cds_segs
                .iter()
                .all(|&(cs, ce)| mrna_segs.iter().any(|&(ms, me)| ms <= cs && me >= ce));
            if !all_contained {
                continue;
            }
            if matched.is_some() {
                ambiguous = true;
                break;
            }
            matched = Some(mrna_sk.as_str());
        }
        if !ambiguous {
            if let Some(sk) = matched {
                cds.parent_key = Some(sk.to_string());
            }
        }
    }
}

/// Collect all qualifiers from a GenBank feature into a HashMap.
///
/// When a qualifier key appears multiple times (e.g., multiple db_xref entries),
/// values are joined with "^".
fn collect_qualifiers(
    qualifiers: &[(std::borrow::Cow<'static, str>, Option<String>)],
) -> HashMap<String, String> {
    let mut map = HashMap::new();
    for (key, value) in qualifiers {
        if let Some(val) = value {
            let key_str = key.to_string();
            map.entry(key_str)
                .and_modify(|existing: &mut String| {
                    existing.push_str("^");
                    existing.push_str(val);
                })
                .or_insert_with(|| val.clone());
        }
    }
    map
}
