//! Default annotation color templates and pharokka-category detection.

use anyhow::{Context, Result};
use duckdb::{params, Connection};

use crate::types::FeatureAnnotation;

const GENERIC_RULES: &[(&str, &str, &str, &str)] = &[
    ("Type", "=", "gene", "#555555"),
    ("Type", "=", "mRNA", "#777777"),
    ("Type", "=", "CDS", "#cccccc"),
    ("Type", "=", "tRNA", "#66c2a5"),
    ("Type", "=", "tmRNA", "#99d8c9"),
    ("Type", "=", "rRNA", "#238b45"),
    ("Type", "=", "ncRNA", "#33a02c"),
    ("Type", "=", "precursor_RNA", "#a1d99b"),
    ("Type", "=", "misc_RNA", "#74c476"),
    ("Type", "=", "exon", "#fdae61"),
    ("Type", "=", "5'UTR", "#fee08b"),
    ("Type", "=", "3'UTR", "#f46d43"),
    ("Type", "=", "repeat_region", "#6a3d9a"),
    ("Type", "=", "mobile_element", "#cab2d6"),
    ("Type", "=", "misc_feature", "#3c5bfe"),
    ("Type", "=", "gap", "#e5049c"),
    ("Type", "=", "pseudogene", "#e31a1c"),
];

const PHAROKKA_RULES: &[(&str, &str, &str, &str)] = &[
    ("function", "=", "vfdb_card", "#FF0000"),
    ("function", "=", "unknown function", "#AAAAAA"),
    ("function", "=", "other", "#4deeea"),
    ("function", "=", "tail", "#74ee15"),
    ("function", "=", "transcription regulation", "#ffe700"),
    (
        "function",
        "=",
        "DNA, RNA and nucleotide metabolism",
        "#f000ff",
    ),
    ("function", "=", "lysis", "#001eff"),
    (
        "function",
        "=",
        "moron, auxiliary metabolic gene and host takeover",
        "#8900ff",
    ),
    ("function", "=", "integration and excision", "#E0B0FF"),
    ("function", "=", "head and packaging", "#ff008d"),
    ("function", "=", "connector", "#5A5A5A"),
];

pub(super) fn has_pharokka_functions(annotations: &[FeatureAnnotation]) -> bool {
    annotations
        .iter()
        .filter(|ann| ann.feature_type == "CDS")
        .any(|ann| {
            ann.qualifiers.get("function").is_some_and(|function| {
                let lower = function.to_lowercase();
                PHAROKKA_RULES
                    .iter()
                    .any(|(_, _, category, _)| lower.contains(*category))
            })
        })
}

pub(super) fn initialize_color_templates(
    conn: &Connection,
    has_pharokka_function: bool,
) -> Result<()> {
    initialize_generic_template(conn)?;
    initialize_pharokka_template(conn, has_pharokka_function)
}

fn initialize_generic_template(conn: &Connection) -> Result<()> {
    let has_generic: bool = conn.query_row(
        "SELECT EXISTS (SELECT 1 FROM Color_templates WHERE Template_id = 1)",
        [],
        |r| r.get(0),
    )?;
    if !has_generic {
        conn.execute(
            "INSERT OR IGNORE INTO Color_templates (Template_id, Template_name) VALUES (?, 'generic')",
            params![1_i64],
        ).context("Failed to insert generic template")?;
        insert_color_rules(
            conn,
            1,
            0,
            GENERIC_RULES,
            "Failed to insert generic color rule",
        )?;
    }
    Ok(())
}

fn initialize_pharokka_template(conn: &Connection, has_pharokka_function: bool) -> Result<()> {
    let has_pharokka: bool = conn.query_row(
        "SELECT EXISTS (SELECT 1 FROM Color_templates WHERE Template_id = 2)",
        [],
        |r| r.get(0),
    )?;
    if has_pharokka_function && !has_pharokka {
        conn.execute(
            "INSERT OR IGNORE INTO Color_templates (Template_id, Template_name) VALUES (?, 'pharokka')",
            params![2_i64],
        ).context("Failed to insert pharokka template")?;
        insert_color_rules(
            conn,
            2,
            GENERIC_RULES.len() as i64,
            PHAROKKA_RULES,
            "Failed to insert pharokka color rule",
        )?;
    }
    Ok(())
}

fn insert_color_rules(
    conn: &Connection,
    template_id: i64,
    rule_offset: i64,
    rules: &[(&str, &str, &str, &str)],
    error: &'static str,
) -> Result<()> {
    for (i, (qname, op, qvalue, color)) in rules.iter().enumerate() {
        conn.execute(
            "INSERT OR IGNORE INTO Color_rules (Rule_id, Template_id, Qualifier_name, Operator, Qualifier_value, Color) VALUES (?, ?, ?, ?, ?, ?)",
            params![i as i64 + 1 + rule_offset, template_id, qname, op, qvalue, color],
        ).context(error)?;
    }
    Ok(())
}
