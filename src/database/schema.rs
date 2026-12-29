//! Table definitions shared by new databases and database extension.
//!
//! Entry points preserve creation order; named helpers group reference entities,
//! mapping metrics, annotations, plotting configuration, and scale metadata.

use anyhow::{Context, Result};
use duckdb::{params, Connection};

use crate::types::VARIABLES;

#[cfg(test)]
mod tests;

/// Restore mapping tables omitted by genome-only creation or empty-table cleanup.
/// Shared with initial creation so extend mode uses the same schemas and preserves data.
pub(crate) fn create_mapping_tables(conn: &Connection, is_mag_mode: bool) -> Result<()> {
    create_sample_table(conn)?;
    create_coverage_table(conn)?;
    create_phage_mechanisms_table(conn)?;
    create_phage_termini_table(conn)?;
    create_feature_blob_table(conn)?;
    create_feature_blob_chunk_table(conn)?;
    if is_mag_mode {
        create_mag_coverage_table(conn)?;
    }
    create_misassembly_table(conn)?;
    create_microdiversity_table(conn)?;
    create_side_misassembly_table(conn)?;
    create_topology_table(conn)?;
    Ok(())
}

/// Ensure inter-contig hits are available in both views and legacy extensions.
pub(crate) fn create_intercontig_hit_table(conn: &Connection) -> Result<()> {
    let legacy: bool = conn.query_row("SELECT EXISTS(SELECT 1 FROM duckdb_constraints() WHERE table_name='Contig_blast_hits' AND constraint_type='CHECK' AND contains(constraint_text, '<='))", [], |r| r.get(0))?;
    anyhow::ensure!(!legacy, "This database stores undirected BLAST hits. Rebuild it to use query-only hit tracks; legacy databases cannot be extended with this hit format.");

    // Directed inter-contig BLAST hits: ID 1 is the query, ID 2 the subject.
    // Do not mirror rows: each alignment contributes only to its query track.
    // Pident uses the Contig_directRepeats Pident scale from COLUMN_SCALES.
    conn.execute(
            "CREATE TABLE IF NOT EXISTS Contig_blast_hits (
                Contig_id_1 INTEGER NOT NULL REFERENCES Contig(Contig_id),
                Contig_id_2 INTEGER NOT NULL REFERENCES Contig(Contig_id),
                Position1 INTEGER NOT NULL,
                Position2 INTEGER NOT NULL,
                Position1prime INTEGER NOT NULL,
                Position2prime INTEGER NOT NULL,
                Pident INTEGER NOT NULL,
                PRIMARY KEY (Contig_id_1, Contig_id_2, Position1, Position2, Position1prime, Position2prime)
            )",
            [],
        )
        .context("Failed to create Contig_blast_hits table")?;
    Ok(())
}

pub(crate) fn create_core_tables(
    conn: &Connection,
    has_bam: bool,
    is_mag_mode: bool,
    has_annotations: bool,
) -> Result<()> {
    create_reference_entities(conn, is_mag_mode)?;
    create_intercontig_hit_table(conn)?;
    if has_bam {
        create_mapping_tables(conn, is_mag_mode)?;
    }
    create_contig_blob_table(conn)?;
    create_contig_blob_chunk_table(conn)?;
    create_column_scales_table(conn)?;
    populate_column_scales(conn)?;
    create_direct_repeat_table(conn)?;
    create_inverted_repeat_table(conn)?;
    if has_annotations {
        create_annotation_tables(conn)?;
    }
    create_variable_metadata_table(conn)?;
    if has_annotations {
        create_annotated_types_table(conn)?;
    }
    create_plotting_configuration(conn)?;
    create_database_metadata_table(conn)?;
    create_contig_sequence_table(conn)?;
    create_codon_lookup_table(conn)?;
    Ok(())
}

/// Populate Variable metadata without changing storage-table definitions.
pub(crate) fn create_variable_tables(conn: &Connection) -> Result<()> {
    for (i, v) in VARIABLES.iter().enumerate() {
        let table_name = feature_table_name(v.name);

        conn.execute(
            "INSERT OR IGNORE INTO Variable (Variable_id, Variable_name, Subplot, Module, Module_order, \"Type\", Encoding, Value_scale, Color, Alpha, Fill_alpha, \"Size\", Title, Help, Feature_table_name)
             VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10, ?11, ?12, ?13, ?14, ?15)",
            params![
                (i + 1) as i64,
                v.name,
                v.subplot,
                v.module,
                v.module_order,
                v.plot_type.as_str(),
                v.encoding.as_str(),
                v.value_scale.as_str(),
                v.color,
                v.alpha,
                v.fill_alpha,
                v.size,
                v.title,
                v.help,
                &table_name
            ],
        )
        .with_context(|| format!("Failed to insert variable: {}", v.name))?;
    }

    Ok(())
}

fn create_reference_entities(conn: &Connection, is_mag_mode: bool) -> Result<()> {
    create_contig_table(conn)?;
    if !is_mag_mode {
        add_contig_sample_count_column(conn)?;
    }
    if is_mag_mode {
        create_mag_table(conn)?;
        create_mag_contigs_association_table(conn)?;
    }
    Ok(())
}

fn create_annotation_tables(conn: &Connection) -> Result<()> {
    create_contig_annotation_core_table(conn)?;
    create_annotation_segments_table(conn)?;
    create_annotation_segments_index(conn)?;
    create_annotation_qualifier_table(conn)?;
    create_contig_qualifier_table(conn)?;
    create_annotation_sequence_table(conn)?;
    create_contig_annotation_view(conn)?;
    let has_mag_assoc: bool = conn
        .query_row(
            "SELECT COUNT(*) > 0 FROM information_schema.tables
         WHERE table_name = 'MAG_contigs_association'",
            [],
            |r| r.get(0),
        )
        .unwrap_or(false);
    if has_mag_assoc {
        create_mag_annotation_core_view(conn)?;
    }
    Ok(())
}

fn create_plotting_configuration(conn: &Connection) -> Result<()> {
    create_constants_for_plotting_table(conn)?;
    create_color_templates_table(conn)?;
    create_color_rules_table(conn)?;
    Ok(())
}

fn populate_column_scales(conn: &Connection) -> Result<()> {
    // Populate default scaling factors
    {
        let mut appender = conn
            .appender("Column_scales")
            .context("Failed to create Column_scales appender")?;
        // SQL INTEGER columns — from COLUMN_SCALES in types.rs
        for (feature, column, scale) in crate::types::COLUMN_SCALES {
            appender
                .append_row(params![*feature, *column, *scale])
                .context("Failed to append Column_scales row")?;
        }
        // BLOB feature values — from VARIABLES in types.rs
        for v in crate::types::VARIABLES {
            appender
                .append_row(params![v.name, "Value", v.value_scale.multiplier() as i32])
                .context("Failed to append Column_scales row")?;
        }
        // BLOB sparse metadata scales
        appender.append_row(params![
            "Sparse_metadata",
            "Metadata_statistics",
            crate::types::METADATA_STATS_SCALE as i32
        ])?;
        appender.append_row(params![
            "Sparse_metadata",
            "Sequence_prevalence",
            crate::types::METADATA_PREVALENCE_SCALE as i32
        ])?;
        appender
            .flush()
            .context("Failed to flush Column_scales appender")?;
    }

    Ok(())
}

fn feature_table_name(name: &str) -> String {
    // Special case: contig-level data is now stored in Contig_blob table
    // Per-sample features use Feature_blob table with Feature_id
    let table_name = match name {
        "direct_repeat_count" => "Contig_blob".to_string(),
        "direct_repeat_identity" => "Contig_blob".to_string(),
        "inverted_repeat_count" => "Contig_blob".to_string(),
        "inverted_repeat_identity" => "Contig_blob".to_string(),
        "hit_count_within_mag" => "Contig_blob".to_string(),
        "hit_identity_within_mag" => "Contig_blob".to_string(),
        "hit_count" | "hit_identity" => "Contig_blob".to_string(),
        "gc_content" => "Contig_blob".to_string(),
        "gc_skew" => "Contig_blob".to_string(),
        _ => "Feature_blob".to_string(),
    };
    table_name
}

fn create_sample_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE IF NOT EXISTS Sample (
            Sample_id INTEGER PRIMARY KEY,
            Sample_name TEXT UNIQUE,
            Sequencing_type TEXT,
            Number_of_reads BIGINT,
            Number_of_mapped_reads BIGINT,
            Circular_mapping BOOLEAN
        )",
        [],
    )
    .context("Failed to create Sample table")?;
    // Also upgrade existing databases on --extend, leaving old totals unknown.
    conn.execute_batch(
        "ALTER TABLE Sample ADD COLUMN IF NOT EXISTS Number_of_bases BIGINT;
         ALTER TABLE Sample ADD COLUMN IF NOT EXISTS Number_of_pairs BIGINT;"
    )?;
    Ok(())
}

fn create_coverage_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE IF NOT EXISTS Coverage (
            Contig_id INTEGER REFERENCES Contig(Contig_id),
            Sample_id INTEGER REFERENCES Sample(Sample_id),
            Aligned_fraction_percentage INTEGER,
            Expected_aligned_fraction INTEGER,
            Read_count INTEGER,
            Coverage_mean INTEGER,
            Coverage_median INTEGER,
            Coverage_trimmed_mean INTEGER,
            Coverage_coefficient_of_variation INTEGER,
            Coverage_relative_coverage_roughness INTEGER,
            PRIMARY KEY (Contig_id, Sample_id)
        )",
        [],
    )
    .context("Failed to create Coverage table")?;
    Ok(())
}

fn create_phage_mechanisms_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE IF NOT EXISTS Phage_mechanisms (
            Packaging_id INTEGER PRIMARY KEY,
            Contig_id INTEGER NOT NULL REFERENCES Contig(Contig_id),
            Sample_id INTEGER NOT NULL REFERENCES Sample(Sample_id),
            Packaging_mechanism TEXT NOT NULL,
            Duplication BOOLEAN,
            Repeat_length INTEGER,
            Terminase_distance INTEGER,
            Median_left_termini_clippings TEXT,
            Median_right_termini_clippings TEXT
        )",
        [],
    )
    .context("Failed to create Phage_mechanisms table")?;
    Ok(())
}

fn create_phage_termini_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE IF NOT EXISTS Phage_termini (
            Terminus_id INTEGER PRIMARY KEY,
            Packaging_id INTEGER NOT NULL REFERENCES Phage_mechanisms(Packaging_id),
            \"Start\" INTEGER NOT NULL,
            \"End\" INTEGER NOT NULL,
            \"Size\" INTEGER NOT NULL,
            Center INTEGER NOT NULL,
            Status TEXT NOT NULL,
            SPC INTEGER NOT NULL,
            Median_clippings INTEGER NOT NULL,
            Coverage INTEGER NOT NULL,
            Tau INTEGER NOT NULL,
            NumberPeaks INTEGER NOT NULL,
            Passed_PoissonTest BOOLEAN NOT NULL,
            Expected_SPC INTEGER NOT NULL,
            Pvalue TEXT NOT NULL,
            Adjusted_pvalue TEXT NOT NULL,
            Passed_ClippingTest BOOLEAN NOT NULL,
            Clippings INTEGER NOT NULL,
            Clipping_excess INTEGER NOT NULL,
            Expected_clippings INTEGER NOT NULL
        )",
        [],
    )
    .context("Failed to create Phage_termini table")?;
    Ok(())
}

fn create_feature_blob_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE IF NOT EXISTS Feature_blob (
            Contig_id  INTEGER NOT NULL REFERENCES Contig(Contig_id),
            Sample_id  INTEGER NOT NULL REFERENCES Sample(Sample_id),
            Feature_id SMALLINT NOT NULL,
            Zoom_data  BLOB NOT NULL,
            PRIMARY KEY (Contig_id, Sample_id, Feature_id)
        )",
        [],
    )
    .context("Failed to create Feature_blob table")?;
    Ok(())
}

fn create_feature_blob_chunk_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE IF NOT EXISTS Feature_blob_chunk (
            Contig_id  INTEGER NOT NULL,
            Sample_id  INTEGER NOT NULL,
            Feature_id SMALLINT NOT NULL,
            Chunk_idx  SMALLINT NOT NULL,
            Data       BLOB NOT NULL,
            PRIMARY KEY (Contig_id, Sample_id, Feature_id, Chunk_idx)
        )",
        [],
    )
    .context("Failed to create Feature_blob_chunk table")?;
    Ok(())
}

fn create_mag_coverage_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE IF NOT EXISTS MAG_coverage (
                MAG_id                               INTEGER NOT NULL REFERENCES MAG(MAG_id),
                Sample_id                            INTEGER NOT NULL REFERENCES Sample(Sample_id),
                MAG_length                           INTEGER NOT NULL,
                Aligned_fraction_percentage          INTEGER NOT NULL,
                Expected_aligned_fraction             INTEGER NOT NULL,
                Read_count                           INTEGER NOT NULL,
                Coverage_mean                        INTEGER NOT NULL,
                Coverage_median                      INTEGER NOT NULL,
                Coverage_trimmed_mean                INTEGER NOT NULL,
                Coverage_coefficient_of_variation    INTEGER NOT NULL,
                Coverage_relative_coverage_roughness INTEGER NOT NULL,
                PRIMARY KEY (MAG_id, Sample_id)
            )",
        [],
    )
    .context("Failed to create MAG_coverage table")?;
    Ok(())
}

fn create_misassembly_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE IF NOT EXISTS Misassembly (
            Contig_id INTEGER,
            Sample_id INTEGER,
            Mismatches_count INTEGER,
            Deletions_count INTEGER,
            Insertions_count INTEGER,
            Clippings_count INTEGER,
            Collapse_bp INTEGER,
            Expansion_bp INTEGER
        )",
        [],
    )
    .context("Failed to create Misassembly table")?;
    Ok(())
}

fn create_microdiversity_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE IF NOT EXISTS Microdiversity (
            Contig_id INTEGER,
            Sample_id INTEGER,
            Mismatches_count INTEGER,
            Deletions_count INTEGER,
            Insertions_count INTEGER,
            Clippings_count INTEGER,
            Microdiverse_bp_on_reference INTEGER,
            Microdiverse_bp_on_reads INTEGER
        )",
        [],
    )
    .context("Failed to create Microdiversity table")?;
    Ok(())
}

fn create_side_misassembly_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE IF NOT EXISTS Side_misassembly (
            Contig_id INTEGER,
            Sample_id INTEGER,
            Coverage_first_position INTEGER,
            Contig_start_collapse_percentage INTEGER,
            Contig_start_collapse_bp INTEGER,
            Contig_start_expansion_bp INTEGER,
            Coverage_last_position INTEGER,
            Contig_end_collapse_percentage INTEGER,
            Contig_end_collapse_bp INTEGER,
            Contig_end_expansion_bp INTEGER,
            Contig_end_misjoint_mates INTEGER
        )",
        [],
    )
    .context("Failed to create Side_misassembly table")?;
    Ok(())
}

fn create_topology_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE IF NOT EXISTS Topology (
            Contig_id INTEGER,
            Sample_id INTEGER,
            Circularising_reads INTEGER,
            Circularising_reads_percentage INTEGER,
            Median_circularising_len INTEGER,
            Circularising_inserts INTEGER,
            Circularising_insert_size_deviation INTEGER
        )",
        [],
    )
    .context("Failed to create Topology table")?;
    Ok(())
}

fn create_contig_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Contig (
            Contig_id INTEGER PRIMARY KEY,
            Contig_name TEXT UNIQUE,
            Contig_length INTEGER,
            Duplication_percentage INTEGER,
            GC_mean INTEGER,
            GC_sd INTEGER,
            GC_skew_amplitude INTEGER,
            Positive_GC_skew_windows_percentage INTEGER
        )",
        [],
    )
    .context("Failed to create Contig table")?;
    Ok(())
}

fn add_contig_sample_count_column(conn: &Connection) -> Result<()> {
    conn.execute(
        "ALTER TABLE Contig ADD COLUMN Number_of_samples INTEGER",
        [],
    )
    .context("Failed to add Number_of_samples to Contig table")?;
    Ok(())
}

fn create_mag_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE MAG (
                MAG_id INTEGER PRIMARY KEY,
                MAG_name TEXT UNIQUE NOT NULL,
                MAG_length INTEGER NOT NULL,
                Number_of_contigs INTEGER NOT NULL,
                N50 INTEGER NOT NULL,
                Duplication_percentage INTEGER,
                GC_mean INTEGER,
                GC_sd INTEGER,
                GC_skew_amplitude INTEGER,
                Positive_GC_skew_windows_percentage INTEGER,
                Number_of_samples INTEGER
            )",
        [],
    )
    .context("Failed to create MAG table")?;
    Ok(())
}

fn create_mag_contigs_association_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE MAG_contigs_association (
                MAG_id INTEGER NOT NULL REFERENCES MAG(MAG_id),
                Contig_id INTEGER NOT NULL REFERENCES Contig(Contig_id),
                Offset_in_MAG INTEGER NOT NULL,
                PRIMARY KEY (MAG_id, Contig_id)
            )",
        [],
    )
    .context("Failed to create MAG_contigs_association table")?;
    Ok(())
}

fn create_contig_blob_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Contig_blob (
            Contig_id   INTEGER NOT NULL REFERENCES Contig,
            Feature_id  SMALLINT NOT NULL,
            Zoom_data   BLOB NOT NULL,
            PRIMARY KEY (Contig_id, Feature_id)
        )",
        [],
    )
    .context("Failed to create Contig_blob table")?;
    Ok(())
}

fn create_contig_blob_chunk_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Contig_blob_chunk (
            Contig_id   INTEGER NOT NULL,
            Feature_id  SMALLINT NOT NULL,
            Chunk_idx   SMALLINT NOT NULL,
            Data        BLOB NOT NULL,
            PRIMARY KEY (Contig_id, Feature_id, Chunk_idx)
        )",
        [],
    )
    .context("Failed to create Contig_blob_chunk table")?;
    Ok(())
}

fn create_column_scales_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Column_scales (
            Feature_name TEXT NOT NULL,
            Column_name TEXT NOT NULL,
            Scale INTEGER NOT NULL,
            PRIMARY KEY (Feature_name, Column_name)
        )",
        [],
    )
    .context("Failed to create Column_scales table")?;
    Ok(())
}

fn create_direct_repeat_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Contig_directRepeats (
            Contig_id INTEGER,
            Position1 INTEGER,
            Position2 INTEGER,
            Position1prime INTEGER,
            Position2prime INTEGER,
            Pident INTEGER
        )",
        [],
    )
    .context("Failed to create Contig_directRepeats table")?;
    Ok(())
}

fn create_inverted_repeat_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Contig_invertedRepeats (
            Contig_id INTEGER,
            Position1 INTEGER,
            Position2 INTEGER,
            Position1prime INTEGER,
            Position2prime INTEGER,
            Pident INTEGER
        )",
        [],
    )
    .context("Failed to create Contig_invertedRepeats table")?;
    Ok(())
}

fn create_contig_annotation_core_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Contig_annotation_core (
            Annotation_id INTEGER PRIMARY KEY,
            Contig_id INTEGER REFERENCES Contig(Contig_id),
            \"Start\" INTEGER,
            \"End\" INTEGER,
            Strand INTEGER,
            \"Type\" TEXT,
            Main_isoform BOOLEAN,
            Parent_annotation_id INTEGER
        )",
        [],
    )
    .context("Failed to create Contig_annotation_core table")?;
    Ok(())
}

fn create_annotation_segments_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Annotation_segments (
            Annotation_id INTEGER,
            Segment_index INTEGER,
            Start_segment INTEGER,
            End_segment INTEGER
        )",
        [],
    )
    .context("Failed to create Annotation_segments table")?;
    Ok(())
}

fn create_annotation_segments_index(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE INDEX idx_annotation_segments_id ON Annotation_segments(Annotation_id)",
        [],
    )
    .context("Failed to create Annotation_segments index")?;
    Ok(())
}

fn create_annotation_qualifier_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Annotation_qualifier (
            Annotation_id INTEGER,
            \"Key\" TEXT,
            \"Value\" TEXT
        )",
        [],
    )
    .context("Failed to create Annotation_qualifier table")?;
    Ok(())
}

fn create_contig_qualifier_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Contig_qualifier (
            Contig_id INTEGER,
            \"Key\" TEXT,
            \"Value\" TEXT
        )",
        [],
    )
    .context("Failed to create Contig_qualifier table")?;
    Ok(())
}

fn create_annotation_sequence_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Annotation_sequence (
            Annotation_id INTEGER PRIMARY KEY,
            Nucleotide_sequence TEXT,
            Protein_sequence TEXT,
            S_sites INTEGER,
            N_sites INTEGER
        )",
        [],
    )
    .context("Failed to create Annotation_sequence table")?;
    Ok(())
}

fn create_contig_annotation_view(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE VIEW Contig_annotation AS
         SELECT ca.Annotation_id, ca.Contig_id, ca.\"Start\", ca.\"End\", ca.Strand, ca.\"Type\",
            ca.Main_isoform, ca.Parent_annotation_id,
            aseq.Nucleotide_sequence,
            aseq.Protein_sequence,
            aseq.S_sites,
            aseq.N_sites,
            seg.Segments
         FROM Contig_annotation_core ca
         LEFT JOIN Annotation_sequence aseq ON ca.Annotation_id = aseq.Annotation_id
         LEFT JOIN (
            SELECT Annotation_id,
                   list({'start': Start_segment, 'end': End_segment} ORDER BY Segment_index) AS Segments
            FROM Annotation_segments
            GROUP BY Annotation_id
         ) seg ON ca.Annotation_id = seg.Annotation_id",
        [],
    )
    .context("Failed to create Contig_annotation view")?;
    Ok(())
}

fn create_mag_annotation_core_view(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE VIEW MAG_annotation_core AS
             SELECT mca.MAG_id,
                    ca.Annotation_id,
                    ca.Contig_id,
                    ca.\"Start\" + mca.Offset_in_MAG AS \"Start\",
                    ca.\"End\"   + mca.Offset_in_MAG AS \"End\",
                    ca.Strand,
                    ca.\"Type\",
                    ca.Main_isoform,
                    ca.Parent_annotation_id
             FROM Contig_annotation_core ca
             JOIN MAG_contigs_association mca ON mca.Contig_id = ca.Contig_id",
        [],
    )
    .context("Failed to create MAG_annotation_core view")?;
    Ok(())
}

fn create_variable_metadata_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Variable (
            Variable_id INTEGER PRIMARY KEY,
            Variable_name TEXT UNIQUE,
            Subplot TEXT,
            Module TEXT,
            Module_order INTEGER,
            \"Type\" TEXT,
            Encoding TEXT,
            Value_scale TEXT,
            Color TEXT,
            Alpha REAL,
            Fill_alpha REAL,
            \"Size\" REAL,
            Title TEXT,
            Help TEXT,
            Feature_table_name TEXT
        )",
        [],
    )
    .context("Failed to create Variable table")?;
    Ok(())
}

fn create_annotated_types_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Annotated_types (
            Type_id INTEGER PRIMARY KEY,
            Type_name TEXT UNIQUE,
            Frequency INTEGER
        )",
        [],
    )
    .context("Failed to create Annotated_types table")?;
    Ok(())
}

fn create_constants_for_plotting_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Constants_for_plotting (
            Constant TEXT PRIMARY KEY,
            Status BOOLEAN
        )",
        [],
    )
    .context("Failed to create Constants_for_plotting table")?;
    Ok(())
}

fn create_color_templates_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Color_templates (
            Template_id INTEGER PRIMARY KEY,
            Template_name TEXT UNIQUE NOT NULL
        )",
        [],
    )
    .context("Failed to create Color_templates table")?;
    Ok(())
}

fn create_color_rules_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Color_rules (
            Rule_id INTEGER PRIMARY KEY,
            Template_id INTEGER NOT NULL REFERENCES Color_templates(Template_id),
            Qualifier_name TEXT NOT NULL,
            Operator TEXT NOT NULL,
            Qualifier_value TEXT NOT NULL,
            Color TEXT NOT NULL
        )",
        [],
    )
    .context("Failed to create Color_rules table")?;
    Ok(())
}

fn create_database_metadata_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Database_metadata (
            Key TEXT PRIMARY KEY,
            Value TEXT
        )",
        [],
    )
    .context("Failed to create Database_metadata table")?;
    Ok(())
}

fn create_contig_sequence_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Contig_sequence (
            Contig_id INTEGER PRIMARY KEY,
            Sequence TEXT NOT NULL
        )",
        [],
    )
    .context("Failed to create Contig_sequence table")?;
    Ok(())
}

fn create_codon_lookup_table(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE TABLE Codon_table (
            Codon TEXT PRIMARY KEY,
            AminoAcid TEXT NOT NULL,
            AminoAcid_name TEXT NOT NULL,
            AminoAcid_label TEXT NOT NULL,
            Color TEXT NOT NULL
        )",
        [],
    )
    .context("Failed to create Codon_table table")?;
    Ok(())
}
