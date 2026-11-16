//! Annotation insertion with explicit relationship, row, and plotting-default stages.

use anyhow::{Context, Result};
use duckdb::{params, Appender, Connection};
use std::collections::HashMap;

use crate::types::FeatureAnnotation;

mod colors;
mod relationships;
mod sequences;

use sequences::compute_sn_sites;
pub(crate) use sequences::insert_codon_table;

/// Insert annotations into the database using Appender for bulk loading.
///
/// Implements the three-pass Main_isoform / Parent_annotation_id logic:
///   A. Assign sequential Annotation_ids and build self_key → id map.
///   B. Resolve parent_key → parent_annotation_id.
///   C. Compute Main_isoform via first-occurrence rule:
///      - The first mRNA seen per locus_tag is the main mRNA.
///      - CDS/exon rows whose parent is the main mRNA inherit Main_isoform = TRUE.
///      - For rows without a parent, the first per (locus_tag, feature_type) is main.
///
/// Also stores each annotation's segments in Annotation_segments.
pub(crate) fn insert_annotations(
    conn: &Connection,
    annotations: &[FeatureAnnotation],
) -> Result<()> {
    let offset: i64 = conn.query_row(
        "SELECT coalesce(max(Annotation_id), 0) FROM Contig_annotation_core",
        [],
        |r| r.get(0),
    )?;
    insert_annotation_batch(conn, annotations, offset)
}

pub(crate) fn insert_annotation_batch(
    conn: &Connection,
    annotations: &[FeatureAnnotation],
    offset: i64,
) -> Result<()> {
    if annotations.is_empty() {
        return Ok(());
    }
    let has_pharokka_function = colors::has_pharokka_functions(annotations);
    let links = relationships::resolve(annotations, offset);
    let mut appenders = AnnotationAppenders::new(conn)?;
    for (i, ann) in annotations.iter().enumerate() {
        appenders.append(
            ann,
            links.ids[i],
            links.main_isoforms[i],
            links.parent_ids[i],
        )?;
    }
    appenders.flush()?;
    update_isoform_constant(conn, annotations)?;
    colors::initialize_color_templates(conn, has_pharokka_function)?;
    Ok(())
}

// Field order preserves the original reverse-creation Drop order on errors.
struct AnnotationAppenders<'conn> {
    segments: Appender<'conn>,
    qualifiers: Appender<'conn>,
    sequences: Appender<'conn>,
    annotations: Appender<'conn>,
}

impl<'conn> AnnotationAppenders<'conn> {
    fn new(conn: &'conn Connection) -> Result<Self> {
        let ann_appender = conn
            .appender("Contig_annotation_core")
            .context("Failed to create Contig_annotation_core appender")?;
        let seq_appender = conn
            .appender("Annotation_sequence")
            .context("Failed to create Annotation_sequence appender")?;
        let qual_appender = conn
            .appender("Annotation_qualifier")
            .context("Failed to create Annotation_qualifier appender")?;
        let seg_appender = conn
            .appender("Annotation_segments")
            .context("Failed to create Annotation_segments appender")?;

        Ok(Self {
            segments: seg_appender,
            qualifiers: qual_appender,
            sequences: seq_appender,
            annotations: ann_appender,
        })
    }

    fn append(
        &mut self,
        ann: &FeatureAnnotation,
        annotation_id: i64,
        main_isoform: Option<bool>,
        parent_annotation_id: Option<i64>,
    ) -> Result<()> {
        let (s_sites, n_sites): (Option<i64>, Option<i64>) = match &ann.nucleotide_sequence {
            Some(seq) if !seq.is_empty() => {
                let (s, n) = compute_sn_sites(seq);
                (Some(s), Some(n))
            }
            _ => (None, None),
        };

        self.append_structure(ann, annotation_id, main_isoform, parent_annotation_id)?;
        self.append_qualifiers(ann, annotation_id)?;
        self.append_sequence(ann, annotation_id, s_sites, n_sites)?;
        self.append_segments(ann, annotation_id)?;
        Ok(())
    }

    fn append_structure(
        &mut self,
        ann: &FeatureAnnotation,
        annotation_id: i64,
        main_isoform: Option<bool>,
        parent_annotation_id: Option<i64>,
    ) -> Result<()> {
        // Structural annotation row
        self.annotations
            .append_row(params![
                annotation_id,
                ann.contig_id,
                ann.start,
                ann.end,
                ann.strand,
                &ann.feature_type,
                main_isoform,
                parent_annotation_id,
            ])
            .with_context(|| {
                format!(
                    "Failed to append annotation: contig_id={}, start={}, end={}, type={}",
                    ann.contig_id, ann.start, ann.end, ann.feature_type
                )
            })?;

        Ok(())
    }

    fn append_qualifiers(&mut self, ann: &FeatureAnnotation, annotation_id: i64) -> Result<()> {
        // All qualifiers → KV table (skip "translation" — stored separately in Annotation_sequence)
        for (key, value) in &ann.qualifiers {
            if key == "translation" {
                continue;
            }
            self.qualifiers
                .append_row(params![annotation_id, key, value])
                .with_context(|| {
                    format!(
                        "Failed to append qualifier: annotation_id={}, key={}",
                        annotation_id, key
                    )
                })?;
        }

        Ok(())
    }

    fn append_sequence(
        &mut self,
        ann: &FeatureAnnotation,
        annotation_id: i64,
        s_sites: Option<i64>,
        n_sites: Option<i64>,
    ) -> Result<()> {
        // Heavy sequence row
        self.sequences
            .append_row(params![
                annotation_id,
                &ann.nucleotide_sequence,
                &ann.protein_sequence,
                s_sites,
                n_sites,
            ])
            .with_context(|| {
                format!(
                    "Failed to append annotation sequence: annotation_id={}",
                    annotation_id
                )
            })?;

        Ok(())
    }

    fn append_segments(&mut self, ann: &FeatureAnnotation, annotation_id: i64) -> Result<()> {
        // Preserve every segment and its original index.
        for (seg_idx, &(seg_start, seg_end)) in ann.segments.iter().enumerate() {
            self.segments
                .append_row(params![annotation_id, seg_idx as i64, seg_start, seg_end])
                .with_context(|| {
                    format!(
                        "Failed to append segment: annotation_id={}, seg_idx={}",
                        annotation_id, seg_idx
                    )
                })?;
        }
        Ok(())
    }

    fn flush(&mut self) -> Result<()> {
        self.annotations
            .flush()
            .context("Failed to flush Contig_annotation_core appender")?;
        self.qualifiers
            .flush()
            .context("Failed to flush Annotation_qualifier appender")?;
        self.sequences
            .flush()
            .context("Failed to flush Annotation_sequence appender")?;
        self.segments
            .flush()
            .context("Failed to flush Annotation_segments appender")?;

        Ok(())
    }
}

fn update_isoform_constant(conn: &Connection, annotations: &[FeatureAnnotation]) -> Result<()> {
    // Check if any locus_tag appears more than once (isoforms present)
    let mut locus_tag_counts: std::collections::HashMap<String, usize> =
        std::collections::HashMap::new();
    for ann in annotations {
        if let Some(locus_tag) = ann.qualifiers.get("locus_tag") {
            *locus_tag_counts.entry(locus_tag.clone()).or_insert(0) += 1;
        }
    }
    let has_isoforms = locus_tag_counts.values().any(|&count| count > 1);

    // Insert constants into Constants_for_plotting table
    conn.execute(
        "INSERT INTO Constants_for_plotting (Constant, Status) VALUES ('isoforms', ?) ON CONFLICT (Constant) DO UPDATE SET Status = Constants_for_plotting.Status OR excluded.Status",
        params![has_isoforms],
    )
    .context("Failed to insert constants")?;

    Ok(())
}

/// Insert contig-level qualifiers (from GenBank "source" features) into the Contig_qualifier table.
pub(crate) fn insert_contig_qualifiers(
    conn: &Connection,
    contig_qualifiers: &[(i64, HashMap<String, String>)],
) -> Result<()> {
    if contig_qualifiers.is_empty() {
        return Ok(());
    }
    let mut appender = conn
        .appender("Contig_qualifier")
        .context("Failed to create Contig_qualifier appender")?;
    for (contig_id, quals) in contig_qualifiers {
        for (key, value) in quals {
            appender
                .append_row(params![contig_id, key, value])
                .with_context(|| {
                    format!(
                        "Failed to append contig qualifier: contig_id={}, key={}",
                        contig_id, key
                    )
                })?;
        }
    }
    appender
        .flush()
        .context("Failed to flush Contig_qualifier appender")?;
    Ok(())
}

/// Populate Annotated_types table with distinct Type values from Contig_annotation ordered by frequency.
pub(crate) fn populate_annotated_types(conn: &Connection) -> Result<()> {
    conn.execute(
        "INSERT INTO Annotated_types (Type_id, Type_name, Frequency)
         SELECT
             ROW_NUMBER() OVER (ORDER BY COUNT(*) DESC) AS Type_id,
             \"Type\" AS Type_name,
             COUNT(*) AS Frequency
         FROM Contig_annotation_core
         GROUP BY \"Type\"
         ORDER BY COUNT(*) DESC",
        [],
    )
    .context("Failed to populate Annotated_types table")?;
    Ok(())
}
