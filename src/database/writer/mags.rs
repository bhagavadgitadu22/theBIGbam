//! MAG membership/summary rows and directed BLAST hit tracks.

use anyhow::{Context, Result};
use duckdb::{params, Connection};
use std::collections::HashSet;

use super::{DbWriter, RepeatsData};

pub(crate) mod hits;

impl DbWriter {
    /// Persist a bounded directed BLAST batch in one transaction. Exact repeated
    /// query/subject rows retain the first identity value via INSERT OR IGNORE.
    /// Returns database-lock wait time and time spent writing under the lock.
    pub(crate) fn write_mag_blast_batch(
        &self,
        repeats: &[RepeatsData],
        hits: &[(String, String, i32, i32, i32, i32, f64)],
    ) -> Result<(std::time::Duration, std::time::Duration)> {
        use std::time::{Duration, Instant};
        if repeats.is_empty() && hits.is_empty() {
            return Ok((Duration::ZERO, Duration::ZERO));
        }
        let normalized = self.normalize_directed_hits(hits);
        let started = Instant::now();
        let mut conn = self.lock_conn()?;
        let waited = started.elapsed();
        let started = Instant::now();
        let tx = conn.transaction()?;
        self.append_blast_repeats(&tx, repeats)?;
        append_directed_hits(&tx, normalized)?;
        tx.commit()?;
        Ok((waited, started.elapsed()))
    }

    /// Write MAG rows and MAG_contigs_association rows.
    ///
    /// `mags` is a slice of (mag_name, member_contig_names). Aggregates are computed
    /// by length-weighted mean over the member contigs (means for rates, SUM for
    /// counts). Run AFTER per-contig GC stats and Duplication_percentage have been
    /// written. Associations are persisted in descending contig-length order within
    /// each MAG — downstream visualization relies on this ordering.
    pub fn write_mags(&self, mags: &[(String, Vec<String>)]) -> Result<()> {
        if mags.is_empty() {
            return Ok(());
        }
        let conn = self
            .conn
            .lock()
            .map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))?;
        let (existing_max, existing_names) = existing_mags(&conn)?;
        let tx = conn.unchecked_transaction()?;
        let selected = self.stage_mag_members(&tx, mags, existing_max, &existing_names)?;
        append_staged_mags(&tx, selected)?;
        tx.execute("DROP TABLE Mag_member_input", [])?;
        tx.commit().context("Failed to commit MAG rows")?;
        Ok(())
    }

    /// Derive within-MAG and external hit curves on shared Genome subplots.
    pub fn write_intercontig_hit_features(&self) -> Result<()> {
        if self.is_mag_mode {
            self.write_hit_features(true)?;
        }
        self.write_hit_features(false)?;
        Ok(())
    }
}

type DirectedHitKey = (i64, i64, i32, i32, i32, i32);
type NormalizedHit = (DirectedHitKey, i32);

impl DbWriter {
    fn normalize_directed_hits(
        &self,
        hits: &[(String, String, i32, i32, i32, i32, f64)],
    ) -> Vec<NormalizedHit> {
        let scale = crate::types::get_column_scale("Contig_directRepeats", "Pident");
        let mut seen = HashSet::new();
        let mut normalized = Vec::new();
        for (query, subject, p1, p2, p1p, p2p, identity) in hits {
            let (Some(qid), Some(sid)) = (self.get_contig_id(query), self.get_contig_id(subject))
            else {
                continue;
            };
            // Preserve BLAST query/subject direction. Reciprocal rows belong to
            // different query tracks, so neither is mirrored or swapped.
            let key = (qid, sid, *p1, *p2, *p1p, *p2p);
            if seen.insert(key) {
                normalized.push((key, (identity * scale).round() as i32));
            }
        }
        normalized
    }

    fn append_blast_repeats(&self, tx: &Connection, repeats: &[RepeatsData]) -> Result<()> {
        if !repeats.is_empty() {
            let mut direct = tx.appender("Contig_directRepeats")?;
            let mut inverted = tx.appender("Contig_invertedRepeats")?;
            for repeat in repeats {
                if let Some(id) = self.get_contig_id(&repeat.contig_name) {
                    let appender = if repeat.is_direct {
                        &mut direct
                    } else {
                        &mut inverted
                    };
                    let repeat_scale = crate::types::get_column_scale(
                        if repeat.is_direct {
                            "Contig_directRepeats"
                        } else {
                            "Contig_invertedRepeats"
                        },
                        "Pident",
                    );
                    appender.append_row(params![
                        id,
                        repeat.position1,
                        repeat.position2,
                        repeat.position1prime,
                        repeat.position2prime,
                        (repeat.pident * repeat_scale).round() as i32
                    ])?;
                }
            }
            direct.flush()?;
            inverted.flush()?;
        }
        Ok(())
    }
}

fn append_directed_hits(tx: &Connection, normalized: Vec<NormalizedHit>) -> Result<()> {
    if !normalized.is_empty() {
        tx.execute_batch("CREATE TEMP TABLE IF NOT EXISTS Mag_blast_batch AS SELECT * FROM Contig_blast_hits WHERE false")?;
        {
            let mut appender = tx.appender("Mag_blast_batch")?;
            for ((c1, c2, p1, p2, p1p, p2p), identity) in normalized {
                appender.append_row(params![c1, c2, p1, p2, p1p, p2p, identity])?;
            }
            appender.flush()?;
        }
        tx.execute_batch(
            "INSERT OR IGNORE INTO Contig_blast_hits SELECT * FROM Mag_blast_batch;
                              DELETE FROM Mag_blast_batch",
        )?;
    }
    Ok(())
}

type MagMember = (
    i64,
    i64,
    Option<i32>,
    Option<i32>,
    Option<i32>,
    Option<i32>,
    Option<i32>,
);

struct MagSummary {
    total_length: i64,
    n_contigs: i64,
    n50: i64,
    dup_mag: Option<i32>,
    gc_mean_mag: Option<i32>,
    gc_sd_mag: Option<i32>,
    gc_amp_mag: Option<i32>,
    gc_pos_mag: Option<i32>,
}

fn existing_mags(conn: &Connection) -> Result<(i64, HashSet<String>)> {
    // Support extend mode: new MAG ids start past the existing max (0 if empty).
    let existing_max: i64 = conn
        .query_row("SELECT COALESCE(MAX(MAG_id), 0) FROM MAG", [], |r| r.get(0))
        .unwrap_or(0);
    let existing_names: HashSet<String> = {
        let mut stmt = conn.prepare("SELECT MAG_name FROM MAG")?;
        let rows = stmt.query_map([], |r| r.get::<_, String>(0))?;
        rows.collect::<std::result::Result<HashSet<_>, _>>()?
    };

    Ok((existing_max, existing_names))
}

impl DbWriter {
    fn stage_mag_members<'a>(
        &self,
        tx: &Connection,
        mags: &'a [(String, Vec<String>)],
        existing_max: i64,
        existing_names: &HashSet<String>,
    ) -> Result<Vec<(&'a String, i64)>> {
        // Stage numeric IDs once, then resolve metadata with one database join.
        // Member_order preserves the existing stable tie order for equal lengths.
        tx.execute("CREATE TEMP TABLE Mag_member_input (Mag_id BIGINT, Contig_id BIGINT, Member_order BIGINT)", [])?;
        let mut selected = Vec::new();
        {
            let mut input = tx.appender("Mag_member_input")?;
            let mut next_id = existing_max;
            for (name, contig_names) in mags {
                if existing_names.contains(name) {
                    continue;
                }
                next_id += 1;
                selected.push((name, next_id));
                for (order, contig_name) in contig_names.iter().enumerate() {
                    let contig_id = self.contig_name_to_id.get(contig_name).with_context(|| {
                        format!("MAG '{}' references unknown contig '{}'", name, contig_name)
                    })?;
                    input.append_row(params![next_id, contig_id, order as i64])?;
                }
            }
            input.flush()?;
        }
        Ok(selected)
    }
}

fn append_staged_mags(tx: &Connection, selected: Vec<(&String, i64)>) -> Result<()> {
    let mut stmt = tx.prepare(
        "SELECT i.Mag_id, c.Contig_id, c.Contig_length, c.Duplication_percentage,
                    c.GC_mean, c.GC_sd, c.GC_skew_amplitude, c.Positive_GC_skew_windows_percentage
             FROM Mag_member_input i JOIN Contig c USING (Contig_id)
             ORDER BY i.Mag_id, i.Member_order",
    )?;
    let mut rows = stmt
        .query_map([], |r| {
            Ok((
                r.get::<_, i64>(0)?,
                (
                    r.get::<_, i64>(1)?,
                    r.get::<_, i64>(2)?,
                    r.get::<_, Option<i32>>(3)?,
                    r.get::<_, Option<i32>>(4)?,
                    r.get::<_, Option<i32>>(5)?,
                    r.get::<_, Option<i32>>(6)?,
                    r.get::<_, Option<i32>>(7)?,
                ),
            ))
        })?
        .peekable();
    for (mag_name, mag_id) in selected {
        let mut members = Vec::new();
        while let Some(row) = rows.peek() {
            match row {
                Ok((id, _)) if *id != mag_id => break,
                _ => {
                    let (_, member) = rows.next().unwrap()?;
                    members.push(member);
                }
            }
        }
        // Sort by length DESC; stable so ties break by insertion order.
        members.sort_by(|a, b| b.1.cmp(&a.1));

        let summary = summarize_mag(&members);
        append_mag_summary(tx, mag_id, mag_name, summary)?;
        append_mag_associations(tx, mag_id, &members)?;
    }
    Ok(())
}

fn summarize_mag(members: &[MagMember]) -> MagSummary {
    let total_length: i64 = members.iter().map(|m| m.1).sum();
    let n_contigs = members.len() as i64;

    // N50: length of the shortest contig whose inclusion brings the cumulative
    // sum (sorted DESC) to ≥ 50 % of total assembly length.
    let n50 = mag_n50(members, total_length);

    let dup: Vec<(Option<i32>, i64)> = members.iter().map(|m| (m.2, m.1)).collect();
    let gc_mean_v: Vec<(Option<i32>, i64)> = members.iter().map(|m| (m.3, m.1)).collect();
    let gc_sd_v: Vec<(Option<i32>, i64)> = members.iter().map(|m| (m.4, m.1)).collect();
    let gc_amp_v: Vec<(Option<i32>, i64)> = members.iter().map(|m| (m.5, m.1)).collect();
    let gc_pos_v: Vec<(Option<i32>, i64)> = members.iter().map(|m| (m.6, m.1)).collect();

    let dup_mag = length_weighted_mean(&dup).map(|v| v.round() as i32);
    let gc_mean_mag = length_weighted_mean(&gc_mean_v).map(|v| v.round() as i32);
    let gc_sd_mag = length_weighted_mean(&gc_sd_v).map(|v| v.round() as i32);
    let gc_amp_mag = length_weighted_mean(&gc_amp_v).map(|v| v.round() as i32);
    let gc_pos_mag = length_weighted_mean(&gc_pos_v).map(|v| v.round() as i32);

    MagSummary {
        total_length,
        n_contigs,
        n50,
        dup_mag,
        gc_mean_mag,
        gc_sd_mag,
        gc_amp_mag,
        gc_pos_mag,
    }
}

fn mag_n50(members: &[MagMember], total_length: i64) -> i64 {
    let half = (total_length + 1) / 2;
    let mut cumsum: i64 = 0;
    let mut n50_val: i64 = members.last().map(|m| m.1).unwrap_or(0);
    for m in members {
        cumsum += m.1;
        if cumsum >= half {
            n50_val = m.1;
            break;
        }
    }
    n50_val
}

fn length_weighted_mean(values: &[(Option<i32>, i64)]) -> Option<f64> {
    let total_len: i64 = values
        .iter()
        .filter(|(v, _)| v.is_some())
        .map(|(_, l)| *l)
        .sum();
    if total_len == 0 {
        return None;
    }
    let num: f64 = values
        .iter()
        .filter_map(|(v, l)| v.map(|vv| vv as f64 * *l as f64))
        .sum();
    Some(num / total_len as f64)
}

fn append_mag_summary(
    tx: &Connection,
    mag_id: i64,
    mag_name: &str,
    summary: MagSummary,
) -> Result<()> {
    let MagSummary {
        total_length,
        n_contigs,
        n50,
        dup_mag,
        gc_mean_mag,
        gc_sd_mag,
        gc_amp_mag,
        gc_pos_mag,
    } = summary;
    {
        let mut mag = tx.appender("MAG")?;
        mag.append_row(params![
            mag_id,
            mag_name,
            total_length,
            n_contigs,
            n50,
            dup_mag,
            gc_mean_mag,
            gc_sd_mag,
            gc_amp_mag,
            gc_pos_mag,
            None::<i32>
        ]) // Number_of_samples is populated during finalization.
        .with_context(|| format!("Failed to append MAG '{}'", mag_name))?;
        mag.flush()?;
    }

    Ok(())
}

fn append_mag_associations(tx: &Connection, mag_id: i64, members: &[MagMember]) -> Result<()> {
    // Cumulative offset under longest-first ordering.
    let mut cumulative_offset: i64 = 0;
    let mut associations = tx.appender("MAG_contigs_association")?;
    for (contig_id, contig_length, _, _, _, _, _) in members {
        associations.append_row(params![mag_id, contig_id, cumulative_offset])?;
        cumulative_offset += *contig_length;
    }
    associations.flush()?;
    Ok(())
}
