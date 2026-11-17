//! GFF3 attributes, feature records, parent relationships, and multipart assembly.

use crate::types::{ContigInfo, FeatureAnnotation};
use anyhow::{anyhow, Context, Result};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

// ============================================================================
// GFF3 Parser
// ============================================================================

/// Parse GFF3 attributes column (column 9) into key-value pairs.
///
/// GFF3 attributes are semicolon-separated, with key=value format.
/// Values may be URL-encoded.
pub(super) fn parse_gff3_attributes(attrs_str: &str) -> HashMap<String, String> {
    let mut attrs = HashMap::new();

    for attr in attrs_str.split(';') {
        let attr = attr.trim();
        if attr.is_empty() {
            continue;
        }

        if let Some((key, value)) = attr.split_once('=') {
            // URL-decode common escapes
            let value = value
                .replace("%3B", ";")
                .replace("%3D", "=")
                .replace("%26", "&")
                .replace("%2C", ",")
                .replace("%09", "\t")
                .replace("%0A", "\n")
                .replace("%25", "%");
            attrs.insert(key.to_string(), value);
        }
    }

    attrs
}

/// Normalize GFF3 attribute aliases into canonical GenBank qualifier names.
/// Ensures the Contig_annotation view works consistently regardless of format.
fn normalize_gff_qualifiers(qualifiers: &mut HashMap<String, String>) {
    for (canonical, alias) in [
        ("product", "Product"),
        ("name", "Name"),
        ("description", "Description"),
        ("function", "Function"),
        ("note", "Note"),
        ("phrog", "PHROG"),
        ("locus_tag", "locus-tag"),
    ] {
        if !qualifiers.contains_key(canonical) {
            if let Some(value) = qualifiers.get(alias).cloned() {
                qualifiers.insert(canonical.to_string(), value);
            }
        }
    }
}

/// Parse GFF3 file and extract contigs and annotations.
///
/// GFF3 format has 9 tab-separated columns:
/// 1. seqid - contig/chromosome name
/// 2. source - annotation source
/// 3. type - feature type (CDS, gene, etc.)
/// 4. start - 1-based start position
/// 5. end - 1-based end position (inclusive)
/// 6. score - score (often ".")
/// 7. strand - + or - (or . for unknown)
/// 8. phase - 0, 1, 2 for CDS (or .)
/// 9. attributes - key=value pairs separated by semicolons
///
/// Contig lengths are obtained from:
/// 1. `##sequence-region` directives (preferred)
/// 2. Maximum feature end position (fallback)
pub fn parse_gff3(
    path: &Path,
) -> Result<(
    Vec<ContigInfo>,
    Vec<FeatureAnnotation>,
    Vec<(i64, HashMap<String, String>)>,
)> {
    let records = read_records(path)?;
    let (contigs, contig_id_map) = build_contigs(&records, path);
    let annotations = assemble_annotations(records.features_data, &contig_id_map);

    if contigs.is_empty() {
        return Err(anyhow!(
            "No contigs found in GFF file: {}. Make sure the file contains valid GFF3 data.",
            path.display()
        ));
    }

    // GFF3 has no "source" features, so contig_qualifiers is empty
    Ok((contigs, annotations, Vec::new()))
}

type FeatureRow = (String, String, i64, i64, i64, HashMap<String, String>);

struct Gff3Records {
    sequence_regions: HashMap<String, usize>,
    max_positions: HashMap<String, usize>,
    features_data: Vec<FeatureRow>,
    fasta_records: Vec<(String, Vec<u8>)>,
}

fn read_records(path: &Path) -> Result<Gff3Records> {
    let file = File::open(path).context("Failed to open GFF file")?;
    let reader = BufReader::new(file);

    // First pass: collect sequence regions and track max positions per contig
    let mut sequence_regions: HashMap<String, usize> = HashMap::new();
    let mut max_positions: HashMap<String, usize> = HashMap::new();
    let mut features_data: Vec<FeatureRow> = Vec::new();

    // State for parsing embedded ##FASTA section (GFF3 spec)
    let mut fasta_records: Vec<(String, Vec<u8>)> = Vec::new();
    let mut in_fasta = false;
    let mut current_fasta_name: Option<String> = None;
    let mut current_fasta_seq: Vec<u8> = Vec::new();

    for (line_num, line_result) in reader.lines().enumerate() {
        let line = line_result.context(format!("Failed to read line {}", line_num + 1))?;
        let line = line.trim();

        // Skip empty lines
        if line.is_empty() {
            continue;
        }

        // Handle directives
        if line.starts_with("##") {
            // Parse ##sequence-region seqid start end
            if line.starts_with("##sequence-region") {
                let parts: Vec<&str> = line.split_whitespace().collect();
                if parts.len() >= 4 {
                    let seqid = parts[1].to_string();
                    if let Ok(end) = parts[3].parse::<usize>() {
                        sequence_regions.insert(seqid, end);
                    }
                }
            } else if line.starts_with("##FASTA") {
                in_fasta = true;
            }
            continue;
        }

        // Skip comment lines
        if line.starts_with('#') {
            continue;
        }

        // Parse embedded FASTA data (after ##FASTA directive)
        if in_fasta {
            if line.starts_with('>') {
                if let Some(name) = current_fasta_name.take() {
                    if !current_fasta_seq.is_empty() {
                        fasta_records.push((name, current_fasta_seq.clone()));
                    }
                }
                let header = &line[1..];
                let name = header.split_whitespace().next().unwrap_or("").to_string();
                current_fasta_name = Some(name);
                current_fasta_seq.clear();
            } else if !line.is_empty() {
                current_fasta_seq.extend_from_slice(line.as_bytes());
            }
            continue;
        }

        // Parse feature line
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 9 {
            continue; // Invalid line, skip
        }

        let seqid = fields[0].to_string();
        let feature_type = fields[2].to_string();

        // Skip "source", "gene", and "region" features (like GenBank parser)
        // "source": Describes the entire sequence/contig—metadata rather than an actual coding feature
        // "gene": Often a parent/container feature in GFF3 that wraps CDS/mRNA children. You typically want just the actual coding regions
        // "region": A generic feature type often used for metadata or structural regions, not functional genes
        if feature_type == "source" || feature_type == "gene" || feature_type == "region" {
            // But still track position for contig length
            if let (Ok(start), Ok(end)) = (fields[3].parse::<usize>(), fields[4].parse::<usize>()) {
                let current_max = max_positions.entry(seqid.clone()).or_insert(0);
                *current_max = (*current_max).max(end).max(start);
            }
            continue;
        }

        // Parse positions
        let start: i64 = fields[3]
            .parse()
            .context(format!("Invalid start position on line {}", line_num + 1))?;
        let end: i64 = fields[4]
            .parse()
            .context(format!("Invalid end position on line {}", line_num + 1))?;

        // Track max position for contig length fallback
        let current_max = max_positions.entry(seqid.clone()).or_insert(0);
        *current_max = (*current_max).max(end as usize).max(start as usize);

        // Parse strand
        let strand = match fields[6] {
            "+" => 1i64,
            "-" => -1i64,
            _ => 1i64, // Default to forward strand
        };

        // Parse attributes
        let attrs = parse_gff3_attributes(fields[8]);

        features_data.push((seqid, feature_type, start, end, strand, attrs));
    }

    // Flush last embedded FASTA record
    if let Some(name) = current_fasta_name {
        if !current_fasta_seq.is_empty() {
            fasta_records.push((name, current_fasta_seq));
        }
    }

    Ok(Gff3Records {
        sequence_regions,
        max_positions,
        features_data,
        fasta_records,
    })
}

fn build_contigs(records: &Gff3Records, path: &Path) -> (Vec<ContigInfo>, HashMap<String, i64>) {
    let sequence_regions = &records.sequence_regions;
    let max_positions = &records.max_positions;
    let fasta_records = &records.fasta_records;
    // Build contig list with proper ordering
    let mut contig_names: Vec<String> = sequence_regions
        .keys()
        .chain(max_positions.keys())
        .cloned()
        .collect::<std::collections::HashSet<_>>()
        .into_iter()
        .collect();
    contig_names.sort(); // Consistent ordering

    // Create contig ID mapping
    let mut contig_id_map: HashMap<String, i64> = HashMap::new();
    let mut contigs = Vec::new();

    for (idx, name) in contig_names.iter().enumerate() {
        let contig_id = (idx + 1) as i64;
        contig_id_map.insert(name.clone(), contig_id);

        // Get length from sequence-region directive, or fallback to max position
        let length = sequence_regions
            .get(name)
            .copied()
            .or_else(|| max_positions.get(name).copied())
            .unwrap_or(0);

        contigs.push(ContigInfo {
            name: name.clone(),
            aliases: vec![],
            length,
            sequence: None, // Filled from ##FASTA section below if present
        });
    }

    // Merge embedded FASTA sequences into contigs
    for (name, seq) in fasta_records {
        if let Some(contig) = contigs.iter_mut().find(|c| c.name == *name) {
            contig.sequence = Some(seq.clone());
        } else {
            // FASTA record has no matching features — add as new contig
            let contig_id = (contigs.len() + 1) as i64;
            contig_id_map.insert(name.clone(), contig_id);
            contigs.push(ContigInfo {
                name: name.clone(),
                aliases: vec![],
                length: seq.len(),
                sequence: Some(seq.clone()),
            });
        }
    }
    if !fasta_records.is_empty() {
        eprintln!(
            "Parsed {} sequences from embedded ##FASTA section ({})",
            fasta_records.len(),
            path.display()
        );
    }

    (contigs, contig_id_map)
}

fn assemble_annotations(
    mut features_data: Vec<FeatureRow>,
    contig_id_map: &HashMap<String, i64>,
) -> Vec<FeatureAnnotation> {
    // Normalize qualifiers on every row so ID/Parent lookups and downstream
    // queries all see canonical keys (product, function, locus_tag, ...).
    for row in features_data.iter_mut() {
        normalize_gff_qualifiers(&mut row.5);
    }

    let TranscriptChildren {
        mut exon_segments_by_parent,
        mut cds_segments_by_parent,
        mut cds_overlay_by_parent,
        absorbed,
    } = group_transcript_children(&features_data);

    // Build annotations: walk features_data in file order, skipping absorbed
    // rows. For each transcript-like parent that has exon/CDS children, fold
    // them into the transcript and synthesise a collapsed CDS sibling.
    let mut annotations = Vec::new();

    for (idx, (seqid, feature_type, start, end, strand, attrs)) in
        features_data.into_iter().enumerate()
    {
        if absorbed[idx] {
            continue;
        }
        let contig_id = *contig_id_map.get(&seqid).unwrap_or(&1);
        let qualifiers = attrs;

        let is_transcript = matches!(
            feature_type.as_str(),
            "mRNA" | "transcript" | "primary_transcript"
        );
        let self_id = qualifiers.get("ID").cloned();

        // Exon children → segments of the transcript itself.
        let exon_segs = if is_transcript {
            exon_segments_by_parent.remove(&idx).unwrap_or_default()
        } else {
            Vec::new()
        };
        // CDS children → a separate collapsed CDS annotation that references
        // this transcript as its parent.
        let cds_segs = if is_transcript {
            cds_segments_by_parent.remove(&idx).unwrap_or_default()
        } else {
            Vec::new()
        };
        let cds_overlay = if is_transcript {
            cds_overlay_by_parent.remove(&idx)
        } else {
            None
        };

        // Emit the transcript (or non-transcript) row itself. Its bounding box
        // is the row's own start/end; if exon children were present their
        // min/max matches the transcript's declared extent anyway.
        let transcript_segments = if exon_segs.len() >= 2 {
            exon_segs.clone()
        } else {
            Vec::new()
        };
        annotations.push(FeatureAnnotation {
            contig_id,
            start,
            end,
            strand,
            feature_type,
            qualifiers: qualifiers.clone(),
            nucleotide_sequence: None,
            protein_sequence: None,
            segments: transcript_segments,
            parent_key: None,
            self_key: if is_transcript { self_id.clone() } else { None },
        });

        // Synthesise the collapsed CDS sibling when the transcript carried
        // CDS children.
        if !cds_segs.is_empty() {
            let (cds_strand, cds_child_attrs) = cds_overlay.unwrap_or((strand, HashMap::new()));
            // Start from the transcript's qualifiers (they carry product,
            // gene, locus_tag) and overlay the first CDS child's attributes
            // (protein_id, phase, etc.).
            let mut cds_qualifiers = qualifiers.clone();
            for (k, v) in cds_child_attrs {
                cds_qualifiers.entry(k).or_insert(v);
            }
            let cds_start = cds_segs.iter().map(|&(s, _)| s).min().unwrap();
            let cds_end = cds_segs.iter().map(|&(_, e)| e).max().unwrap();
            let cds_segments_vec = if cds_segs.len() >= 2 {
                cds_segs
            } else {
                Vec::new()
            };
            annotations.push(FeatureAnnotation {
                contig_id,
                start: cds_start,
                end: cds_end,
                strand: cds_strand,
                feature_type: "CDS".to_string(),
                qualifiers: cds_qualifiers,
                nucleotide_sequence: None,
                protein_sequence: None,
                segments: cds_segments_vec,
                parent_key: self_id,
                self_key: None,
            });
        }
    }

    annotations
}

struct TranscriptChildren {
    exon_segments_by_parent: HashMap<usize, Vec<(i64, i64)>>,
    cds_segments_by_parent: HashMap<usize, Vec<(i64, i64)>>,
    cds_overlay_by_parent: HashMap<usize, (i64, HashMap<String, String>)>,
    absorbed: Vec<bool>,
}

fn group_transcript_children(features_data: &[FeatureRow]) -> TranscriptChildren {
    // Build the ID → index map for rows that expose an `ID=` attribute.
    let mut id_to_index: HashMap<String, usize> = HashMap::new();
    for (idx, row) in features_data.iter().enumerate() {
        if let Some(id) = row.5.get("ID") {
            id_to_index.entry(id.clone()).or_insert(idx);
        }
    }

    // Group child rows (exon / CDS) under their transcript-like parent and
    // mark them as absorbed so they aren't emitted as standalone annotations.
    let mut exon_segments_by_parent: HashMap<usize, Vec<(i64, i64)>> = HashMap::new();
    let mut cds_segments_by_parent: HashMap<usize, Vec<(i64, i64)>> = HashMap::new();
    // For the collapsed CDS row we need a strand (first child's) and a
    // qualifier overlay (first child's — typically has protein_id / phase).
    let mut cds_overlay_by_parent: HashMap<usize, (i64, HashMap<String, String>)> = HashMap::new();
    let mut absorbed: Vec<bool> = vec![false; features_data.len()];

    for idx in 0..features_data.len() {
        let child_type = features_data[idx].1.clone();
        if child_type != "exon" && child_type != "CDS" {
            continue;
        }
        let parent_raw = match features_data[idx].5.get("Parent").cloned() {
            Some(p) => p,
            None => continue,
        };
        // Parent= can be a comma-separated list; pick the first resolvable
        // transcript-like ancestor.
        let parent_idx_opt = parent_raw
            .split(',')
            .filter_map(|p| id_to_index.get(p.trim()).copied())
            .find(|&pi| {
                matches!(
                    features_data[pi].1.as_str(),
                    "mRNA" | "transcript" | "primary_transcript"
                )
            });
        let parent_idx = match parent_idx_opt {
            Some(i) => i,
            None => continue,
        };
        let (_, _, c_start, c_end, c_strand, c_attrs) = features_data[idx].clone();
        if child_type == "exon" {
            exon_segments_by_parent
                .entry(parent_idx)
                .or_default()
                .push((c_start, c_end));
        } else {
            cds_segments_by_parent
                .entry(parent_idx)
                .or_default()
                .push((c_start, c_end));
            cds_overlay_by_parent
                .entry(parent_idx)
                .or_insert((c_strand, c_attrs));
        }
        absorbed[idx] = true;
    }

    // Sort collected segments in genomic order once.
    for segs in exon_segments_by_parent.values_mut() {
        segs.sort_by_key(|&(s, _)| s);
    }
    for segs in cds_segments_by_parent.values_mut() {
        segs.sort_by_key(|&(s, _)| s);
    }

    TranscriptChildren {
        exon_segments_by_parent,
        cds_segments_by_parent,
        cds_overlay_by_parent,
        absorbed,
    }
}
