//! Atomic repeat interval conversion, materialization, and BLOB persistence.

use anyhow::{Context, Result};
use duckdb::{params, Appender, Connection};
use std::collections::{BTreeMap, HashMap};

use super::DbWriter;
use crate::blob::{EncodedBlob, MetadataFlags};
use crate::database::reporting::BlobSize;
use crate::types::{feature_name_to_id, get_encoding, get_value_scale, Encoding, ValueScale};

type RepeatFeature = (&'static str, &'static str, i16, bool);
type RepeatSegment = (i32, i32, f64, Option<i32>, Option<i32>);

impl DbWriter {
    /// Build the four materialized repeat tables, encode them into Contig_blob,
    /// and drop the materialized intermediates. Selected blobs are replaced
    /// atomically; repeated calls are safe.
    /// First upgrades regenerate every existing repeat blob. Called after
    /// `write_repeats` but before the per-sample loop, so MAG-scale aggregation
    /// can read repeat data from `Contig_blob` like everything else.
    pub fn convert_repeat_blobs(&self, new_contig_ids: &[i64]) -> Result<()> {
        if new_contig_ids.is_empty() {
            return Ok(());
        }
        let mut conn = self.lock_conn()?;
        let feature_ids = repeat_feature_ids();
        let Some(state) = repeat_conversion_state(&conn, &feature_ids)? else {
            return Ok(());
        };
        let tx = conn.transaction()?;
        prepare_conversion_ids(&tx, new_contig_ids, &feature_ids, &state)?;
        Self::build_materialized_repeat_tables(&tx)?;
        for id in feature_ids {
            tx.execute("DELETE FROM Contig_blob_chunk WHERE Feature_id=? AND Contig_id IN (SELECT Contig_id FROM Repeat_conversion_ids)",params![id])?;
            tx.execute("DELETE FROM Contig_blob WHERE Feature_id=? AND Contig_id IN (SELECT Contig_id FROM Repeat_conversion_ids)",params![id])?;
        }
        let sizes = self.write_repeat_features_to_blob_static(&tx)?;
        drop_conversion_tables(&tx)?;
        // Blobs, temporary state, and the version marker commit together. Any
        // failure rolls back through Transaction::drop, preserving old blobs.
        tx.commit()?;
        self.record_blob_sizes("Contig_blob", sizes)?;
        self.flush_size_report(false)?;
        Ok(())
    }

    /// Build the four CTAS aggregates over `Contig_directRepeats` /
    /// `Contig_invertedRepeats`. Used by `convert_repeat_blobs`.
    /// Selected IDs live in a temporary table; SEMI JOIN preserves IN semantics
    /// even if the caller supplies duplicate IDs.
    fn build_materialized_repeat_tables(conn: &Connection) -> Result<()> {
        let wh = " SEMI JOIN Repeat_conversion_ids USING (Contig_id)";
        create_direct_repeat_counts(conn, wh)?;
        create_inverted_repeat_counts(conn, wh)?;
        let pident_dr = crate::types::get_column_scale("Contig_directRepeats", "Pident");
        let pident_ir = crate::types::get_column_scale("Contig_invertedRepeats", "Pident");
        create_direct_repeat_identity(conn, wh, pident_dr)?;
        create_inverted_repeat_identity(conn, wh, pident_ir)?;
        Ok(())
    }

    /// Write repeat count and identity features to Contig_blob table from materialized tables.
    /// Intervals cover all overlapping zoom bins and carry chunk-local plateau
    /// endpoints plus explicit gap anchors. Identity metadata retains partner bounds.
    fn write_repeat_features_to_blob_static(
        &self,
        conn: &Connection,
    ) -> Result<BTreeMap<String, BlobSize>> {
        let reporting = self
            .size_report
            .lock()
            .map_err(|e| anyhow::anyhow!("{e}"))?
            .is_some();
        let tables = repeat_feature_tables()?;
        let mut writer = RepeatBlobWriter::new(conn, &self.contig_id_to_length, reporting)?;
        for feature in tables {
            writer.append_table(conn, feature)?;
        }
        writer.flush()?;
        conn.execute("INSERT OR REPLACE INTO Database_metadata VALUES ('Repeat_blob_encoding','interval-v2')", [])?;
        Ok(std::mem::take(&mut writer.sizes))
    }
}

struct RepeatConversionState {
    has_blobs: bool,
    current: bool,
}

fn repeat_feature_ids() -> Vec<i16> {
    let feature_ids = [
        "direct_repeat_count",
        "inverted_repeat_count",
        "direct_repeat_identity",
        "inverted_repeat_identity",
    ]
    .iter()
    .map(|name| feature_name_to_id(name).expect("Repeat feature definition"))
    .collect::<Vec<_>>();
    feature_ids
}

fn repeat_conversion_state(
    conn: &Connection,
    feature_ids: &[i16],
) -> Result<Option<RepeatConversionState>> {
    let has_repeats: bool = conn.query_row("SELECT EXISTS(SELECT 1 FROM Contig_directRepeats LIMIT 1) OR EXISTS(SELECT 1 FROM Contig_invertedRepeats LIMIT 1)", [], |r| r.get(0))?;
    let has_blobs: bool = conn.query_row(
        "SELECT EXISTS(SELECT 1 FROM Contig_blob WHERE Feature_id IN (?,?,?,?) LIMIT 1)",
        params![
            feature_ids[0],
            feature_ids[1],
            feature_ids[2],
            feature_ids[3]
        ],
        |r| r.get(0),
    )?;
    if !has_repeats && !has_blobs {
        return Ok(None);
    }
    let current: bool = conn.query_row("SELECT EXISTS(SELECT 1 FROM Database_metadata WHERE Key='Repeat_blob_encoding' AND Value='interval-v2')", [], |r|r.get(0))?;
    Ok(Some(RepeatConversionState { has_blobs, current }))
}

fn prepare_conversion_ids(
    tx: &Connection,
    new_contig_ids: &[i64],
    feature_ids: &[i16],
    state: &RepeatConversionState,
) -> Result<()> {
    tx.execute(
        "CREATE TEMP TABLE Repeat_conversion_ids (Contig_id BIGINT)",
        [],
    )?;
    {
        let mut ids = tx.appender("Repeat_conversion_ids")?;
        for id in new_contig_ids {
            ids.append_row(params![id])?;
        }
        ids.flush()?;
    }
    if !state.current && state.has_blobs {
        // Upgrade every old blob and every stored repeat, not just new references.
        tx.execute_batch("INSERT INTO Repeat_conversion_ids
                SELECT Contig_id FROM Contig_directRepeats UNION SELECT Contig_id FROM Contig_invertedRepeats")?;
        tx.execute("INSERT INTO Repeat_conversion_ids SELECT DISTINCT Contig_id FROM Contig_blob WHERE Feature_id IN (?,?,?,?)",
                params![feature_ids[0],feature_ids[1],feature_ids[2],feature_ids[3]])?;
    }
    Ok(())
}

fn drop_conversion_tables(tx: &Connection) -> Result<()> {
    for table in [
        "Contig_direct_repeat_count",
        "Contig_inverted_repeat_count",
        "Contig_direct_repeat_identity",
        "Contig_inverted_repeat_identity",
        "Repeat_conversion_ids",
    ] {
        tx.execute(&format!("DROP TABLE {}", table), [])?;
    }
    Ok(())
}

fn create_direct_repeat_counts(conn: &Connection, wh: &str) -> Result<()> {
    conn.execute(
        &format!(
            "CREATE TEMP TABLE Contig_direct_repeat_count AS
            WITH events AS (
                SELECT Contig_id, LEAST(Position1, Position2) AS pos, 1 AS delta
                FROM Contig_directRepeats{wh}
                UNION ALL
                SELECT Contig_id, GREATEST(Position1, Position2) + 1 AS pos, -1 AS delta
                FROM Contig_directRepeats{wh}
            ),
            grouped AS (
                SELECT Contig_id, pos, SUM(delta) AS net FROM events GROUP BY Contig_id, pos
            ),
            running AS (
                SELECT Contig_id, pos,
                       SUM(net) OVER (PARTITION BY Contig_id ORDER BY pos) AS count,
                       LEAD(pos) OVER (PARTITION BY Contig_id ORDER BY pos) AS next_pos
                FROM grouped
            )
            SELECT Contig_id, pos AS First_position, next_pos - 1 AS Last_position, count AS Value
            FROM running WHERE next_pos IS NOT NULL AND count > 0"
        ),
        [],
    )
    .context("Failed to create Contig_direct_repeat_count table")?;
    Ok(())
}

fn create_inverted_repeat_counts(conn: &Connection, wh: &str) -> Result<()> {
    conn.execute(
        &format!(
            "CREATE TEMP TABLE Contig_inverted_repeat_count AS
            WITH events AS (
                SELECT Contig_id, LEAST(Position1, Position2) AS pos, 1 AS delta
                FROM Contig_invertedRepeats{wh}
                UNION ALL
                SELECT Contig_id, GREATEST(Position1, Position2) + 1 AS pos, -1 AS delta
                FROM Contig_invertedRepeats{wh}
            ),
            grouped AS (
                SELECT Contig_id, pos, SUM(delta) AS net FROM events GROUP BY Contig_id, pos
            ),
            running AS (
                SELECT Contig_id, pos,
                       SUM(net) OVER (PARTITION BY Contig_id ORDER BY pos) AS count,
                       LEAD(pos) OVER (PARTITION BY Contig_id ORDER BY pos) AS next_pos
                FROM grouped
            )
            SELECT Contig_id, pos AS First_position, next_pos - 1 AS Last_position, count AS Value
            FROM running WHERE next_pos IS NOT NULL AND count > 0"
        ),
        [],
    )
    .context("Failed to create Contig_inverted_repeat_count table")?;
    Ok(())
}

fn create_direct_repeat_identity(conn: &Connection, wh: &str, pident_dr: f64) -> Result<()> {
    conn.execute(
            &format!("CREATE TEMP TABLE Contig_direct_repeat_identity AS
            WITH boundaries AS (
                SELECT Contig_id, LEAST(Position1, Position2) AS pos FROM Contig_directRepeats{wh}
                UNION
                SELECT Contig_id, GREATEST(Position1, Position2) + 1 AS pos FROM Contig_directRepeats{wh}
            ),
            segments AS (
                SELECT Contig_id, pos AS seg_start,
                       LEAD(pos) OVER (PARTITION BY Contig_id ORDER BY pos) - 1 AS seg_end
                FROM boundaries
            )
            SELECT s.Contig_id, s.seg_start AS First_position, s.seg_end AS Last_position,
                   MAX(r.Pident) / {pident_dr:.1} AS Value,
                   arg_max(LEAST(r.Position1prime, r.Position2prime),    r.Pident) AS Partner_start,
                   arg_max(GREATEST(r.Position1prime, r.Position2prime), r.Pident) AS Partner_end
            FROM segments s
            JOIN Contig_directRepeats r ON r.Contig_id = s.Contig_id
              AND LEAST(r.Position1, r.Position2) <= s.seg_end
              AND GREATEST(r.Position1, r.Position2) >= s.seg_start
            WHERE s.seg_end IS NOT NULL
            GROUP BY s.Contig_id, s.seg_start, s.seg_end"),
            [],
        )
        .context("Failed to create Contig_direct_repeat_identity table")?;
    Ok(())
}

fn create_inverted_repeat_identity(conn: &Connection, wh: &str, pident_ir: f64) -> Result<()> {
    conn.execute(
            &format!("CREATE TEMP TABLE Contig_inverted_repeat_identity AS
            WITH boundaries AS (
                SELECT Contig_id, LEAST(Position1, Position2) AS pos FROM Contig_invertedRepeats{wh}
                UNION
                SELECT Contig_id, GREATEST(Position1, Position2) + 1 AS pos FROM Contig_invertedRepeats{wh}
            ),
            segments AS (
                SELECT Contig_id, pos AS seg_start,
                       LEAD(pos) OVER (PARTITION BY Contig_id ORDER BY pos) - 1 AS seg_end
                FROM boundaries
            )
            SELECT s.Contig_id, s.seg_start AS First_position, s.seg_end AS Last_position,
                   MAX(r.Pident) / {pident_ir:.1} AS Value,
                   arg_max(LEAST(r.Position1prime, r.Position2prime),    r.Pident) AS Partner_start,
                   arg_max(GREATEST(r.Position1prime, r.Position2prime), r.Pident) AS Partner_end
            FROM segments s
            JOIN Contig_invertedRepeats r ON r.Contig_id = s.Contig_id
              AND LEAST(r.Position1, r.Position2) <= s.seg_end
              AND GREATEST(r.Position1, r.Position2) >= s.seg_start
            WHERE s.seg_end IS NOT NULL
            GROUP BY s.Contig_id, s.seg_start, s.seg_end"),
            [],
        )
        .context("Failed to create Contig_inverted_repeat_identity table")?;
    Ok(())
}

fn repeat_feature_tables() -> Result<Vec<RepeatFeature>> {
    // Resolve feature IDs from VARIABLES so they stay in sync with types.rs
    // and can't collide with other features like hit_count_within_mag (id 5)
    // and hit_identity_within_mag (id 6).
    let direct_repeat_count_id = feature_name_to_id("direct_repeat_count")
        .ok_or_else(|| anyhow::anyhow!("Missing VARIABLES entry: direct_repeat_count"))?;
    let inverted_repeat_count_id = feature_name_to_id("inverted_repeat_count")
        .ok_or_else(|| anyhow::anyhow!("Missing VARIABLES entry: inverted_repeat_count"))?;
    let direct_repeat_identity_id = feature_name_to_id("direct_repeat_identity")
        .ok_or_else(|| anyhow::anyhow!("Missing VARIABLES entry: direct_repeat_identity"))?;
    let inverted_repeat_identity_id = feature_name_to_id("inverted_repeat_identity")
        .ok_or_else(|| anyhow::anyhow!("Missing VARIABLES entry: inverted_repeat_identity"))?;

    // (feature_name, table_name, feature_id, is_identity)
    let tables: Vec<RepeatFeature> = vec![
        (
            "direct_repeat_count",
            "Contig_direct_repeat_count",
            direct_repeat_count_id,
            false,
        ),
        (
            "inverted_repeat_count",
            "Contig_inverted_repeat_count",
            inverted_repeat_count_id,
            false,
        ),
        (
            "direct_repeat_identity",
            "Contig_direct_repeat_identity",
            direct_repeat_identity_id,
            true,
        ),
        (
            "inverted_repeat_identity",
            "Contig_inverted_repeat_identity",
            inverted_repeat_identity_id,
            true,
        ),
    ];

    Ok(tables)
}

fn read_repeat_segments(
    conn: &Connection,
    table_name: &str,
    is_identity: bool,
) -> Result<HashMap<i64, Vec<RepeatSegment>>> {
    let query = if is_identity {
        format!("SELECT Contig_id, First_position, Last_position, Value, Partner_start, Partner_end FROM {} ORDER BY Contig_id, First_position", table_name)
    } else {
        format!("SELECT Contig_id, First_position, Last_position, Value FROM {} ORDER BY Contig_id, First_position", table_name)
    };
    let mut stmt = conn.prepare(&query)?;
    let rows = stmt.query_map([], |row| {
        Ok((
            row.get::<_, i64>(0)?, // Contig_id
            row.get::<_, i32>(1)?, // First_position
            row.get::<_, i32>(2)?, // Last_position
            row.get::<_, f64>(3)?, // Value
            if is_identity {
                row.get::<_, Option<i32>>(4)?
            } else {
                None
            }, // Partner_start
            if is_identity {
                row.get::<_, Option<i32>>(5)?
            } else {
                None
            }, // Partner_end
        ))
    })?;

    // (first_pos, last_pos, value, partner_start, partner_end)
    let mut contig_segments: HashMap<i64, Vec<RepeatSegment>> = HashMap::new();
    for row in rows {
        let (contig_id, first_pos, last_pos, value, partner_start, partner_end) = row?;
        contig_segments.entry(contig_id).or_default().push((
            first_pos,
            last_pos,
            value,
            partner_start,
            partner_end,
        ));
    }

    Ok(contig_segments)
}

fn encode_repeat_segments(
    segments: &[RepeatSegment],
    contig_length: u32,
    is_identity: bool,
    scale: ValueScale,
    flags: MetadataFlags,
) -> Option<EncodedBlob> {
    if contig_length == 0 || segments.is_empty() {
        return None;
    }
    let intervals = segments
        .iter()
        .filter_map(|&(first, last, value, partner_start, partner_end)| {
            if first < 1 || last < first || first as u32 > contig_length {
                return None;
            }
            Some(crate::blob::SparseInterval {
                start: first as u32 - 1,
                end: (last as u32 - 1).min(contig_length - 1),
                value: if is_identity {
                    (value * scale.multiplier()).round() as i32
                } else {
                    value as i32
                },
                partner_start: partner_start.map(|position| position - 1),
                partner_end: partner_end.map(|position| position - 1),
            })
        })
        .collect::<Vec<_>>();
    if intervals.is_empty() {
        return None;
    }
    let encoded = crate::blob::encode_sparse_intervals(&intervals, flags, scale, contig_length);
    Some(encoded)
}

// Preserve chunk-before-zoom destruction and zoom-before-chunk flush order.
struct RepeatBlobWriter<'conn, 'lengths> {
    chunks: Appender<'conn>,
    zoom: Appender<'conn>,
    lengths: &'lengths HashMap<i64, i32>,
    sizes: BTreeMap<String, BlobSize>,
    reporting: bool,
}

impl<'conn, 'lengths> RepeatBlobWriter<'conn, 'lengths> {
    fn new(
        conn: &'conn Connection,
        lengths: &'lengths HashMap<i64, i32>,
        reporting: bool,
    ) -> Result<Self> {
        let zoom = conn
            .appender("Contig_blob")
            .context("Failed to create Contig_blob appender")?;
        let chunks = conn
            .appender("Contig_blob_chunk")
            .context("Failed to create Contig_blob_chunk appender")?;
        Ok(Self {
            chunks,
            zoom,
            lengths,
            sizes: BTreeMap::new(),
            reporting,
        })
    }

    fn append_table(&mut self, conn: &Connection, feature: RepeatFeature) -> Result<()> {
        let (feature_name, table_name, feature_id, is_identity) = feature;
        let table_exists: bool = conn
            .query_row(
                "SELECT COUNT(*) > 0 FROM information_schema.tables WHERE table_name = ?",
                params![table_name],
                |row| row.get(0),
            )
            .unwrap_or(false);
        if !table_exists {
            eprintln!("Skipping {} (table not found)", table_name);
            return Ok(());
        }
        debug_assert_eq!(get_encoding(feature_name), Encoding::Sparse);
        let scale = get_value_scale(feature_name);
        let contig_segments = read_repeat_segments(conn, table_name, is_identity)?;
        let flags = MetadataFlags {
            sparse: true,
            has_partner: is_identity,
            ..MetadataFlags::default()
        };
        for (contig_id, segments) in &contig_segments {
            let length = self.lengths.get(contig_id).copied().unwrap_or(0).max(0) as u32;
            if let Some(encoded) =
                encode_repeat_segments(segments, length, is_identity, scale, flags)
            {
                self.append_encoded(*contig_id, feature_name, feature_id, &encoded)?;
            }
        }
        Ok(())
    }

    fn append_encoded(
        &mut self,
        contig_id: i64,
        feature_name: &str,
        feature_id: i16,
        encoded: &EncodedBlob,
    ) -> Result<()> {
        self.zoom.append_row(params![contig_id, feature_id, {
            encoded.ensure_valid()?;
            encoded.zoom.as_slice()
        }])?;
        if self.reporting {
            if let Some(size) = self.sizes.get_mut(feature_name) {
                size.record(encoded);
            } else {
                let mut size = BlobSize::default();
                size.record(encoded);
                self.sizes.insert(feature_name.to_string(), size);
            }
        }
        for (chunk_idx, chunk_data) in encoded.chunks.iter().enumerate() {
            if !encoded.should_store_chunk(chunk_data) {
                continue;
            }
            self.chunks.append_row(params![
                contig_id,
                feature_id,
                chunk_idx as i16,
                chunk_data.as_slice()
            ])?;
        }
        Ok(())
    }

    fn flush(&mut self) -> Result<()> {
        self.zoom
            .flush()
            .context("Failed to flush Contig_blob appender")?;
        self.chunks
            .flush()
            .context("Failed to flush Contig_blob_chunk appender")?;
        Ok(())
    }
}
