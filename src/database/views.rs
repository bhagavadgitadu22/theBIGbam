//! Presentation views grouped by sample, MAG, and directed reference hits.
//!
//! Each view keeps its SQL intact. Shared scale values are resolved before
//! setup, and entry points preserve mode gating and view creation order.

use anyhow::{Context, Result};
use duckdb::{params, Connection};

use crate::types::feature_name_to_id;

/// Create materialized tables and views after all data is inserted.
pub(crate) fn create_views(
    conn: &Connection,
    has_bam: bool,
    is_mag_mode: bool,
    _has_annotations: bool,
) -> Result<()> {
    let scales = ViewScales::new();
    if has_bam {
        create_sample_views(conn, &scales)?;
    }
    if has_bam && is_mag_mode {
        create_mag_views(conn, &scales)?;
    }
    create_hit_query_view(conn)?;
    Ok(())
}

/// Delete Variable entries for features that don't have data in Feature_blob.
pub(crate) fn cleanup_unused_variables(conn: &Connection) -> Result<()> {
    // Get all variable names and their table names
    let mut stmt = conn.prepare("SELECT Variable_name, Feature_table_name FROM Variable WHERE Module <> 'Custom'")?;
    let rows: Vec<(String, String)> = stmt
        .query_map([], |row| {
            Ok((row.get::<_, String>(0)?, row.get::<_, String>(1)?))
        })?
        .filter_map(|r| r.ok())
        .collect();

    for (var_name, table_name) in rows {
        if table_name == "Feature_blob" {
            if let Some(fid) = feature_name_to_id(&var_name) {
                let has_data: bool = conn
                    .query_row(
                        "SELECT EXISTS(SELECT 1 FROM Feature_blob WHERE Feature_id = ?1)",
                        params![fid as i32],
                        |row| row.get(0),
                    )
                    .unwrap_or(false);
                if has_data {
                    continue;
                }
            }
        } else if table_name == "Contig_blob" {
            continue;
        }

        conn.execute(
            "DELETE FROM Variable WHERE Variable_name = ?1",
            params![var_name],
        )?;
    }

    Ok(())
}

/// Drop empty module-dependent tables and their views.
/// Prevents empty sections in the Filtering/Summary UI when modules weren't calculated.
pub(crate) fn drop_empty_tables(conn: &Connection) -> Result<()> {
    let table_view_map: &[(&str, &[&str])] = &[
        (
            "Misassembly",
            &["Explicit_misassembly", "Explicit_misassembly_per_MAG"],
        ),
        (
            "Microdiversity",
            &["Explicit_microdiversity", "Explicit_microdiversity_per_MAG"],
        ),
        ("Side_misassembly", &["Explicit_side_misassembly"]),
        ("Topology", &["Explicit_topology"]),
        ("Phage_termini", &["Explicit_phage_termini"]),
        ("Phage_mechanisms", &["Explicit_phage_mechanisms"]),
    ];

    for (table, views) in table_view_map {
        let count: i64 = conn
            .query_row(&format!("SELECT COUNT(*) FROM {}", table), [], |row| {
                row.get(0)
            })
            .unwrap_or(0);
        if count == 0 {
            for view in *views {
                conn.execute(&format!("DROP VIEW IF EXISTS {}", view), [])?;
            }
            conn.execute(&format!("DROP TABLE IF EXISTS {}", table), [])?;
        }
    }

    Ok(())
}

#[derive(Clone, Copy)]
struct ViewScales {
    s_af: f64,
    s_eaf: f64,
    s_m: f64,
    s_med: f64,
    s_tm: f64,
    s_cv: f64,
    s_rcr: f64,
    s_sc: f64,
    s_ec: f64,
}

impl ViewScales {
    fn new() -> Self {
        use crate::types::get_column_scale;
        let s_af = get_column_scale("Coverage", "Aligned_fraction_percentage");
        let s_eaf = get_column_scale("Coverage", "Expected_aligned_fraction");
        let s_m = get_column_scale("Coverage", "Coverage_mean");
        let s_med = get_column_scale("Coverage", "Coverage_median");
        let s_tm = get_column_scale("Coverage", "Coverage_trimmed_mean");
        let s_cv = get_column_scale("Coverage", "Coverage_coefficient_of_variation");
        let s_rcr = get_column_scale("Coverage", "Coverage_relative_coverage_roughness");
        let s_sc = get_column_scale("Side_misassembly", "Contig_start_collapse_percentage");
        let s_ec = get_column_scale("Side_misassembly", "Contig_end_collapse_percentage");

        Self {
            s_af,
            s_eaf,
            s_m,
            s_med,
            s_tm,
            s_cv,
            s_rcr,
            s_sc,
            s_ec,
        }
    }
}

fn create_sample_views(conn: &Connection, scales: &ViewScales) -> Result<()> {
    create_coverage_view(conn, scales)?;
    create_misassembly_view(conn)?;
    create_microdiversity_view(conn)?;
    create_side_misassembly_view(conn, scales)?;
    create_topology_view(conn)?;
    create_phage_mechanisms_view(conn)?;
    create_phage_termini_view(conn)?;
    Ok(())
}

fn create_mag_views(conn: &Connection, scales: &ViewScales) -> Result<()> {
    create_mag_coverage_view(conn, scales)?;
    create_mag_misassembly_view(conn)?;
    create_mag_microdiversity_view(conn)?;
    Ok(())
}

fn create_coverage_view(conn: &Connection, scales: &ViewScales) -> Result<()> {
    let ViewScales {
        s_af,
        s_eaf,
        s_m,
        s_med,
        s_tm,
        s_cv,
        s_rcr,
        ..
    } = *scales;
    conn.execute(
        &format!("CREATE VIEW Explicit_coverage AS
         WITH rpkm_base AS (
             SELECT
                 p.Contig_id,
                 p.Sample_id,
                 CASE WHEN c.Contig_length > 0 AND s.Number_of_mapped_reads > 0
                      THEN (CAST(p.Read_count AS DOUBLE) * 1e9) / (CAST(c.Contig_length AS DOUBLE) * CAST(s.Number_of_mapped_reads AS DOUBLE))
                      ELSE 0 END AS RPKM
             FROM Coverage p
             JOIN Contig c ON p.Contig_id = c.Contig_id
             JOIN Sample s ON p.Sample_id = s.Sample_id
         ),
         rpkm_sum AS (
             SELECT Sample_id, SUM(RPKM) AS total_rpkm FROM rpkm_base GROUP BY Sample_id
         )
         SELECT
             p.Contig_id,
             p.Sample_id,
             c.Contig_name,
             s.Sample_name,
             p.Aligned_fraction_percentage / {s_af:.1} AS Aligned_fraction_percentage,
             p.Expected_aligned_fraction / {s_eaf:.1} AS Expected_aligned_fraction,
             p.Read_count,
             p.Coverage_mean / {s_m:.1} AS Coverage_mean,
             p.Coverage_median / {s_med:.1} AS Coverage_median,
             p.Coverage_trimmed_mean / {s_tm:.1} AS Coverage_trimmed_mean,
             rb.RPKM,
             CASE WHEN rs.total_rpkm > 0 THEN (rb.RPKM / rs.total_rpkm) * 1e6 ELSE 0 END AS TPM,
             ROUND(p.Coverage_coefficient_of_variation / {s_cv:.1}, 2) AS Coverage_coefficient_of_variation,
             ROUND(p.Coverage_relative_coverage_roughness / {s_rcr:.1}, 4) AS Relative_coverage_roughness
         FROM Coverage p
         JOIN Contig c ON p.Contig_id = c.Contig_id
         JOIN Sample s ON p.Sample_id = s.Sample_id
         JOIN rpkm_base rb ON p.Contig_id = rb.Contig_id AND p.Sample_id = rb.Sample_id
         JOIN rpkm_sum rs ON p.Sample_id = rs.Sample_id"),
        [],
    )
    .context("Failed to create Explicit_coverage VIEW")?;
    Ok(())
}

fn create_misassembly_view(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE VIEW Explicit_misassembly AS
         SELECT
             m.Contig_id,
             m.Sample_id,
             c.Contig_name,
             s.Sample_name,
             CASE WHEN c.Contig_length > 0 THEN m.Mismatches_count * 100000.0 / c.Contig_length ELSE 0 END AS Mismatches_per_100kbp,
             CASE WHEN c.Contig_length > 0 THEN m.Deletions_count * 100000.0 / c.Contig_length ELSE 0 END AS Deletions_per_100kbp,
             CASE WHEN c.Contig_length > 0 THEN m.Insertions_count * 100000.0 / c.Contig_length ELSE 0 END AS Insertions_per_100kbp,
             CASE WHEN c.Contig_length > 0 THEN m.Clippings_count * 100000.0 / c.Contig_length ELSE 0 END AS Clippings_per_100kbp,
             m.Collapse_bp,
             CASE WHEN c.Contig_length > 0 THEN m.Collapse_bp * 100000.0 / c.Contig_length ELSE 0 END AS Collapse_per_100kbp,
             m.Expansion_bp,
             CASE WHEN c.Contig_length > 0 THEN m.Expansion_bp * 100000.0 / c.Contig_length ELSE 0 END AS Expansion_per_100kbp
         FROM Misassembly m
         JOIN Contig c ON m.Contig_id = c.Contig_id
         JOIN Sample s ON m.Sample_id = s.Sample_id",
        [],
    )
    .context("Failed to create Explicit_misassembly VIEW")?;
    Ok(())
}

fn create_microdiversity_view(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE VIEW Explicit_microdiversity AS
         SELECT
             md.Contig_id,
             md.Sample_id,
             c.Contig_name,
             s.Sample_name,
             CASE WHEN c.Contig_length > 0 THEN md.Mismatches_count * 100000.0 / c.Contig_length ELSE 0 END AS Mismatches_per_100kbp,
             CASE WHEN c.Contig_length > 0 THEN md.Deletions_count * 100000.0 / c.Contig_length ELSE 0 END AS Deletions_per_100kbp,
             CASE WHEN c.Contig_length > 0 THEN md.Insertions_count * 100000.0 / c.Contig_length ELSE 0 END AS Insertions_per_100kbp,
             CASE WHEN c.Contig_length > 0 THEN md.Clippings_count * 100000.0 / c.Contig_length ELSE 0 END AS Clippings_per_100kbp,
             md.Microdiverse_bp_on_reads,
             CASE WHEN c.Contig_length > 0 THEN md.Microdiverse_bp_on_reads * 100000.0 / c.Contig_length ELSE 0 END AS Microdiverse_bp_per_100kbp_on_reads,
             md.Microdiverse_bp_on_reference,
             CASE WHEN c.Contig_length > 0 THEN md.Microdiverse_bp_on_reference * 100000.0 / c.Contig_length ELSE 0 END AS Microdiverse_bp_per_100kbp_on_reference
         FROM Microdiversity md
         JOIN Contig c ON md.Contig_id = c.Contig_id
         JOIN Sample s ON md.Sample_id = s.Sample_id",
        [],
    )
    .context("Failed to create Explicit_microdiversity VIEW")?;
    Ok(())
}

fn create_side_misassembly_view(conn: &Connection, scales: &ViewScales) -> Result<()> {
    let ViewScales { s_sc, s_ec, .. } = *scales;
    conn.execute(
        &format!("CREATE VIEW Explicit_side_misassembly AS
         SELECT
             sm.Contig_id,
             sm.Sample_id,
             c.Contig_name,
             s.Sample_name,
             COALESCE(sm.Coverage_first_position, 0) AS Coverage_first_position,
             COALESCE(sm.Contig_start_collapse_percentage, 0) / {s_sc:.1} AS Contig_start_collapse_prevalence,
             COALESCE(sm.Contig_start_collapse_bp, 0) AS Contig_start_collapse_bp,
             COALESCE(sm.Contig_start_expansion_bp, 0) AS Contig_start_expansion_bp,
             COALESCE(sm.Coverage_last_position, 0) AS Coverage_last_position,
             COALESCE(sm.Contig_end_collapse_percentage, 0) / {s_ec:.1} AS Contig_end_collapse_prevalence,
             COALESCE(sm.Contig_end_collapse_bp, 0) AS Contig_end_collapse_bp,
             COALESCE(sm.Contig_end_expansion_bp, 0) AS Contig_end_expansion_bp,
             CASE WHEN s.Sequencing_type = 'paired-short' THEN COALESCE(sm.Contig_end_misjoint_mates, 0) ELSE NULL END AS Contig_end_misjoint_mates,
             CASE WHEN s.Sequencing_type != 'paired-short' THEN NULL WHEN cov.Coverage_mean > 0 THEN COALESCE(sm.Contig_end_misjoint_mates, 0) * 1000.0 / cov.Coverage_mean ELSE 0 END AS Normalized_contig_end_misjoint_mates
         FROM Side_misassembly sm
         JOIN Contig c ON sm.Contig_id = c.Contig_id
         JOIN Sample s ON sm.Sample_id = s.Sample_id
         LEFT JOIN Coverage cov ON sm.Contig_id = cov.Contig_id AND sm.Sample_id = cov.Sample_id"),
        [],
    )
    .context("Failed to create Explicit_side_misassembly VIEW")?;
    Ok(())
}

fn create_topology_view(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE VIEW Explicit_topology AS
         SELECT
             t.Contig_id,
             t.Sample_id,
             c.Contig_name,
             s.Sample_name,
             t.Circularising_reads AS Circularising_reads,
             t.Circularising_reads_percentage AS Circularising_reads_prevalence,
             t.Median_circularising_len AS Median_circularising_len,
             CASE WHEN s.Sequencing_type = 'paired-short' THEN COALESCE(t.Circularising_inserts, 0) ELSE NULL END AS Circularising_inserts,
             CASE WHEN s.Sequencing_type = 'paired-short' THEN COALESCE(t.Circularising_insert_size_deviation, 0) ELSE NULL END AS Circularising_insert_size_deviation,
             CASE WHEN s.Sequencing_type != 'paired-short' THEN NULL WHEN cov.Coverage_mean > 0 THEN COALESCE(t.Circularising_inserts, 0) * 1000.0 / cov.Coverage_mean ELSE 0 END AS Normalized_circularising_inserts
         FROM Topology t
         JOIN Contig c ON t.Contig_id = c.Contig_id
         JOIN Sample s ON t.Sample_id = s.Sample_id
         LEFT JOIN Coverage cov ON t.Contig_id = cov.Contig_id AND t.Sample_id = cov.Sample_id",
        [],
    )
    .context("Failed to create Explicit_topology VIEW")?;
    Ok(())
}

fn create_phage_mechanisms_view(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE VIEW Explicit_phage_mechanisms AS
         SELECT
             p.Contig_id,
             p.Sample_id,
             c.Contig_name,
             s.Sample_name,
             m.Packaging_mechanism,
             COALESCE(
                 (SELECT STRING_AGG(CAST(pt.Center AS VARCHAR), ',' ORDER BY pt.Center)
                  FROM Phage_termini pt
                  WHERE pt.Packaging_id = m.Packaging_id AND pt.Status = 'start' AND pt.Passed_PoissonTest = true AND pt.Passed_ClippingTest = true),
                 ''
             ) AS Left_termini,
             m.Median_left_termini_clippings,
             COALESCE(
                 (SELECT STRING_AGG(CAST(pt.Center AS VARCHAR), ',' ORDER BY pt.Center)
                  FROM Phage_termini pt
                  WHERE pt.Packaging_id = m.Packaging_id AND pt.Status = 'end' AND pt.Passed_PoissonTest = true AND pt.Passed_ClippingTest = true),
                 ''
             ) AS Right_termini,
             m.Median_right_termini_clippings,
             CASE WHEN m.Duplication = true THEN 'DTR'
                  WHEN m.Duplication = false THEN 'ITR'
                  ELSE NULL END AS Duplication,
             COALESCE(
                 (SELECT COUNT(*)
                  FROM Phage_termini pt
                  WHERE pt.Packaging_id = m.Packaging_id AND pt.Passed_PoissonTest = true AND pt.Passed_ClippingTest = true),
                 0
             ) AS Total_peaks,
             m.Repeat_length,
             m.Terminase_distance,
             CASE WHEN m.Terminase_distance IS NOT NULL AND c.Contig_length > 0
                  THEN CAST(ROUND(CAST(m.Terminase_distance AS REAL) / c.Contig_length * 100) AS INTEGER)
                  ELSE NULL END AS Terminase_percentage
         FROM Coverage p
         JOIN Contig c ON p.Contig_id = c.Contig_id
         JOIN Sample s ON p.Sample_id = s.Sample_id
         LEFT JOIN Phage_mechanisms m ON p.Contig_id = m.Contig_id AND p.Sample_id = m.Sample_id",
        [],
    )
    .context("Failed to create Explicit_phage_mechanisms VIEW")?;
    Ok(())
}

fn create_phage_termini_view(conn: &Connection) -> Result<()> {
    conn.execute_batch(
        "CREATE VIEW Explicit_phage_termini AS
         SELECT
             c.Contig_name,
             s.Sample_name,
             m.Packaging_mechanism,
             CASE WHEN m.Duplication = true THEN 'DTR'
                  WHEN m.Duplication = false THEN 'ITR'
                  ELSE NULL END AS Duplication,
             m.Repeat_length,
             m.Terminase_distance,
             CASE WHEN m.Terminase_distance IS NOT NULL AND c.Contig_length > 0
                  THEN CAST(ROUND(CAST(m.Terminase_distance AS REAL) / c.Contig_length * 100) AS INTEGER)
                  ELSE NULL END AS Terminase_percentage,
             t.\"Start\",
             t.\"End\",
             t.\"Size\",
             t.Center,
             t.Status,
             t.SPC,
             t.Median_clippings,
             t.Coverage,
             t.Tau,
             t.NumberPeaks,
             t.Passed_PoissonTest,
             t.Expected_SPC,
             t.Pvalue,
             t.Adjusted_pvalue,
             t.Passed_ClippingTest,
             t.Clippings,
             t.Clipping_excess,
             t.Expected_clippings
         FROM Phage_termini t
         JOIN Phage_mechanisms m ON t.Packaging_id = m.Packaging_id
         JOIN Contig c ON m.Contig_id = c.Contig_id
         JOIN Sample s ON m.Sample_id = s.Sample_id",
    )
    .context("Failed to create Explicit_phage_termini VIEW")?;
    Ok(())
}

fn create_mag_coverage_view(conn: &Connection, scales: &ViewScales) -> Result<()> {
    let ViewScales {
        s_af,
        s_eaf,
        s_m,
        s_med,
        s_tm,
        s_cv,
        s_rcr,
        ..
    } = *scales;
    conn.execute(
            &format!("CREATE VIEW Explicit_coverage_per_MAG AS
             WITH rpkm_base_mag AS (
                 SELECT
                     mca.MAG_id,
                     p.Sample_id,
                     SUM(CASE WHEN c.Contig_length > 0 AND s.Number_of_mapped_reads > 0
                              THEN (CAST(p.Read_count AS DOUBLE) * 1e9) / (CAST(c.Contig_length AS DOUBLE) * CAST(s.Number_of_mapped_reads AS DOUBLE))
                              ELSE 0 END) AS RPKM
                 FROM Coverage p
                 JOIN Contig c ON p.Contig_id = c.Contig_id
                 JOIN Sample s ON p.Sample_id = s.Sample_id
                 JOIN MAG_contigs_association mca ON mca.Contig_id = c.Contig_id
                 GROUP BY mca.MAG_id, p.Sample_id
             ),
             rpkm_sum_mag AS (
                 SELECT Sample_id, SUM(RPKM) AS total_rpkm FROM rpkm_base_mag GROUP BY Sample_id
             )
             SELECT
                 mc.MAG_id,
                 mc.Sample_id,
                 mg.MAG_name,
                 s.Sample_name,
                 mc.Aligned_fraction_percentage / {s_af:.1}                                                AS Aligned_fraction_percentage,
                 mc.Expected_aligned_fraction / {s_eaf:.1}                                                AS Expected_aligned_fraction,
                 mc.Read_count                                                                           AS Read_count,
                 mc.Coverage_mean / {s_m:.1}                                                              AS Coverage_mean,
                 mc.Coverage_median / {s_med:.1}                                                          AS Coverage_median,
                 mc.Coverage_trimmed_mean / {s_tm:.1}                                                     AS Coverage_trimmed_mean,
                 rbm.RPKM                                                                                AS RPKM,
                 CASE WHEN rsm.total_rpkm > 0 THEN (rbm.RPKM / rsm.total_rpkm) * 1e6 ELSE 0 END          AS TPM,
                 ROUND(mc.Coverage_coefficient_of_variation / {s_cv:.1}, 2)                              AS Coverage_coefficient_of_variation,
                 ROUND(mc.Coverage_relative_coverage_roughness / {s_rcr:.1}, 4)                           AS Relative_coverage_roughness
             FROM MAG_coverage mc
             JOIN MAG mg    ON mg.MAG_id   = mc.MAG_id
             JOIN Sample s  ON s.Sample_id = mc.Sample_id
             JOIN rpkm_base_mag rbm ON rbm.MAG_id = mc.MAG_id AND rbm.Sample_id = mc.Sample_id
             JOIN rpkm_sum_mag  rsm ON rsm.Sample_id = mc.Sample_id"),
            [],
        )
        .context("Failed to create Explicit_coverage_per_MAG VIEW")?;
    Ok(())
}

fn create_mag_misassembly_view(conn: &Connection) -> Result<()> {
    conn.execute(
            "CREATE VIEW Explicit_misassembly_per_MAG AS
             SELECT
                 mg.MAG_id,
                 s.Sample_id,
                 mg.MAG_name,
                 s.Sample_name,
                 SUM(m.Mismatches_count) * 100000.0 / NULLIF(SUM(c.Contig_length), 0) AS Mismatches_per_100kbp,
                 SUM(m.Deletions_count)  * 100000.0 / NULLIF(SUM(c.Contig_length), 0) AS Deletions_per_100kbp,
                 SUM(m.Insertions_count) * 100000.0 / NULLIF(SUM(c.Contig_length), 0) AS Insertions_per_100kbp,
                 SUM(m.Clippings_count)  * 100000.0 / NULLIF(SUM(c.Contig_length), 0) AS Clippings_per_100kbp,
                 SUM(m.Collapse_bp)  AS Collapse_bp,
                 SUM(m.Collapse_bp)  * 100000.0 / NULLIF(SUM(c.Contig_length), 0) AS Collapse_per_100kbp,
                 SUM(m.Expansion_bp) AS Expansion_bp,
                 SUM(m.Expansion_bp) * 100000.0 / NULLIF(SUM(c.Contig_length), 0) AS Expansion_per_100kbp
             FROM Misassembly m
             JOIN Contig c ON m.Contig_id = c.Contig_id
             JOIN Sample s ON m.Sample_id = s.Sample_id
             JOIN MAG_contigs_association mca ON mca.Contig_id = c.Contig_id
             JOIN MAG mg ON mg.MAG_id = mca.MAG_id
             GROUP BY mg.MAG_id, s.Sample_id, mg.MAG_name, s.Sample_name",
            [],
        )
        .context("Failed to create Explicit_misassembly_per_MAG VIEW")?;
    Ok(())
}

fn create_mag_microdiversity_view(conn: &Connection) -> Result<()> {
    conn.execute(
            "CREATE VIEW Explicit_microdiversity_per_MAG AS
             SELECT
                 mg.MAG_id,
                 s.Sample_id,
                 mg.MAG_name,
                 s.Sample_name,
                 SUM(md.Mismatches_count) * 100000.0 / NULLIF(SUM(c.Contig_length), 0) AS Mismatches_per_100kbp,
                 SUM(md.Deletions_count)  * 100000.0 / NULLIF(SUM(c.Contig_length), 0) AS Deletions_per_100kbp,
                 SUM(md.Insertions_count) * 100000.0 / NULLIF(SUM(c.Contig_length), 0) AS Insertions_per_100kbp,
                 SUM(md.Clippings_count)  * 100000.0 / NULLIF(SUM(c.Contig_length), 0) AS Clippings_per_100kbp,
                 SUM(md.Microdiverse_bp_on_reads)     AS Microdiverse_bp_on_reads,
                 SUM(md.Microdiverse_bp_on_reads)     * 100000.0 / NULLIF(SUM(c.Contig_length), 0) AS Microdiverse_bp_per_100kbp_on_reads,
                 SUM(md.Microdiverse_bp_on_reference) AS Microdiverse_bp_on_reference,
                 SUM(md.Microdiverse_bp_on_reference) * 100000.0 / NULLIF(SUM(c.Contig_length), 0) AS Microdiverse_bp_per_100kbp_on_reference
             FROM Microdiversity md
             JOIN Contig c ON md.Contig_id = c.Contig_id
             JOIN Sample s ON md.Sample_id = s.Sample_id
             JOIN MAG_contigs_association mca ON mca.Contig_id = c.Contig_id
             JOIN MAG mg ON mg.MAG_id = mca.MAG_id
             GROUP BY mg.MAG_id, s.Sample_id, mg.MAG_name, s.Sample_name",
            [],
        )
        .context("Failed to create Explicit_microdiversity_per_MAG VIEW")?;
    Ok(())
}

fn create_hit_query_view(conn: &Connection) -> Result<()> {
    conn.execute(
        "CREATE VIEW Contig_blast_hits_query AS
                SELECT Contig_id_1 AS Contig_id, Position1, Position2,
                       Contig_id_2 AS Contig_id_other, Position1prime, Position2prime, Pident
                FROM Contig_blast_hits",
        [],
    )
    .context("Failed to create Contig_blast_hits_query view")?;
    Ok(())
}
