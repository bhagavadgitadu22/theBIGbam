//! Repeat rows, duplication summaries, and atomic interval BLOB conversion.

use anyhow::{Context, Result};
use duckdb::{params, Appender, Connection};

use super::DbWriter;
use std::collections::{HashMap, HashSet};
use std::path::Path;

/// Repeats data from BLAST self-alignment.
/// Represents a repeated region within a contig.
#[derive(Clone, Debug)]
pub struct RepeatsData {
    pub contig_name: String,
    /// Start position of the first copy (query start)
    pub position1: i32,
    /// End position of the first copy (query end)
    pub position2: i32,
    /// Start position of the second copy (subject start) - can be > position2prime if inverted
    pub position1prime: i32,
    /// End position of the second copy (subject end)
    pub position2prime: i32,
    /// Percentage identity
    pub pident: f64,
    /// True if direct repeat (same orientation), false if inverted repeat
    pub is_direct: bool,
}

mod conversion;

#[cfg(test)]
mod tests;

impl DbWriter {
    /// Write repeats data to the database (both direct and inverted).
    /// This is called once during database creation (not per-sample).
    pub fn write_repeats(&self, repeats: &[RepeatsData]) -> Result<()> {
        let conn = self
            .conn
            .lock()
            .map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))?;
        if repeats.is_empty() {
            conn.execute("UPDATE Contig SET Duplication_percentage = 0", [])?;
            return Ok(());
        }
        let mut direct_appender = conn
            .appender("Contig_directRepeats")
            .context("Failed to create Contig_directRepeats appender")?;
        let mut inverted_appender = conn
            .appender("Contig_invertedRepeats")
            .context("Failed to create Contig_invertedRepeats appender")?;
        let (direct_count, inverted_count) =
            self.append_repeat_rows(&mut direct_appender, &mut inverted_appender, repeats)?;
        direct_appender
            .flush()
            .context("Failed to flush Contig_directRepeats appender")?;
        inverted_appender
            .flush()
            .context("Failed to flush Contig_invertedRepeats appender")?;
        eprintln!(
            "Wrote {} direct repeats and {} inverted repeats to database",
            direct_count, inverted_count
        );
        self.warn_unmatched_repeats(repeats);
        drop(direct_appender);
        drop(inverted_appender);
        self.update_duplication_percentages(&conn, repeats)?;
        Ok(())
    }

    pub fn compute_duplication_percentages(&self, repeats: &[RepeatsData]) -> Result<()> {
        let conn = self
            .conn
            .lock()
            .map_err(|e| anyhow::anyhow!("Lock poisoned: {}", e))?;
        self.update_duplication_percentages(&conn, repeats)
    }

    fn update_duplication_percentages(
        &self,
        conn: &Connection,
        repeats: &[RepeatsData],
    ) -> Result<()> {
        // Build a map of contig_id -> contig_length from the database
        let contig_lengths: HashMap<i64, i64> = {
            let mut stmt = conn.prepare("SELECT Contig_id, Contig_length FROM Contig")?;
            let rows =
                stmt.query_map([], |row| Ok((row.get::<_, i64>(0)?, row.get::<_, i64>(1)?)))?;
            rows.filter_map(|r| r.ok()).collect()
        };

        let intervals_by_contig = self.repeat_intervals(repeats);

        // Set Duplication_percentage to 0 for all contigs without repeats
        let contig_ids_with_repeats: HashSet<i64> = intervals_by_contig.keys().copied().collect();
        for &contig_id in contig_lengths.keys() {
            if !contig_ids_with_repeats.contains(&contig_id) {
                conn.execute(
                    "UPDATE Contig SET Duplication_percentage = 0 WHERE Contig_id = ?1",
                    params![contig_id],
                )?;
            }
        }

        // Calculate and update duplication percentage for each contig with repeats
        for (contig_id, intervals) in intervals_by_contig {
            let contig_length = *contig_lengths.get(&contig_id).expect("contig_id not found");

            let percentage = duplication_percentage(intervals, contig_length);

            // Update the Contig table
            conn.execute(
                "UPDATE Contig SET Duplication_percentage = ?1 WHERE Contig_id = ?2",
                params![percentage, contig_id],
            )?;
        }

        Ok(())
    }
}

/// Merge overlapping intervals into non-overlapping intervals.
/// Takes a vector of (start, end) intervals and returns merged intervals.
/// Assumes start <= end for each interval.
fn merge_intervals(mut intervals: Vec<(i32, i32)>) -> Vec<(i32, i32)> {
    if intervals.is_empty() {
        return Vec::new();
    }

    // Sort by start position
    intervals.sort_by_key(|&(start, _)| start);

    let mut merged: Vec<(i32, i32)> = Vec::new();
    let mut current = intervals[0];

    for &(start, end) in &intervals[1..] {
        if start <= current.1 + 1 {
            // Overlapping or adjacent: extend the current interval
            current.1 = current.1.max(end);
        } else {
            // No overlap: save current and start a new interval
            merged.push(current);
            current = (start, end);
        }
    }
    merged.push(current);

    merged
}

/// Parse BLAST outfmt 6 file and return repeats data.
/// Used by the standalone `thebigbam autoblast` CLI command (Python/BLAST+).
/// The main `calculate` pipeline uses minimap2 instead (see processing.rs).
pub fn parse_autoblast_file(path: &Path) -> Result<Vec<RepeatsData>> {
    use std::fs::File;
    use std::io::{BufRead, BufReader};

    if !path.exists() || path.as_os_str().is_empty() {
        return Ok(Vec::new());
    }

    let file = File::open(path)
        .with_context(|| format!("Failed to open autoblast file: {}", path.display()))?;
    let reader = BufReader::new(file);

    let mut repeats = Vec::new();

    for (line_num, line_result) in reader.lines().enumerate() {
        let line = line_result
            .with_context(|| format!("Failed to read line {} of autoblast file", line_num + 1))?;
        let line = line.trim();
        if let Some(repeat) = parse_autoblast_line(&line, line_num) {
            repeats.push(repeat);
        }
    }
    Ok(repeats)
}

impl DbWriter {
    fn repeat_contig_id(&self, name: &str) -> Option<i64> {
        self.contig_name_to_id
            .get(name)
            .or_else(|| {
                name.rfind('.')
                    .filter(|&dot| name[dot + 1..].chars().all(|c| c.is_ascii_digit()))
                    .and_then(|dot| self.contig_name_to_id.get(&name[..dot]))
            })
            .copied()
    }

    fn append_repeat_rows(
        &self,
        direct: &mut Appender<'_>,
        inverted: &mut Appender<'_>,
        repeats: &[RepeatsData],
    ) -> Result<(i32, i32)> {
        let (mut direct_count, mut inverted_count) = (0, 0);
        for repeat in repeats {
            if let Some(contig_id) = self.repeat_contig_id(&repeat.contig_name) {
                if repeat.is_direct {
                    append_repeat_row(direct, contig_id, repeat)?;
                    direct_count += 1;
                } else {
                    append_repeat_row(inverted, contig_id, repeat)?;
                    inverted_count += 1;
                }
            }
        }
        Ok((direct_count, inverted_count))
    }

    fn warn_unmatched_repeats(&self, repeats: &[RepeatsData]) {
        let unmatched: HashSet<&str> = repeats
            .iter()
            .filter(|repeat| self.repeat_contig_id(&repeat.contig_name).is_none())
            .map(|repeat| repeat.contig_name.as_str())
            .collect();
        if !unmatched.is_empty() {
            eprintln!(
                "WARNING: {} contig(s) from autoblast not found in database (check naming):",
                unmatched.len()
            );
            for name in unmatched.iter().take(5) {
                eprintln!("  - '{}'", name);
            }
        }
    }
}

fn append_repeat_row(
    appender: &mut Appender<'_>,
    contig_id: i64,
    repeat: &RepeatsData,
) -> Result<()> {
    let pident_scale = if repeat.is_direct {
        crate::types::get_column_scale("Contig_directRepeats", "Pident")
    } else {
        crate::types::get_column_scale("Contig_invertedRepeats", "Pident")
    };
    let pident_int = (repeat.pident * pident_scale).round() as i32;
    appender.append_row(params![
        contig_id,
        repeat.position1,
        repeat.position2,
        repeat.position1prime,
        repeat.position2prime,
        pident_int
    ])?;
    Ok(())
}

impl DbWriter {
    fn repeat_intervals(&self, repeats: &[RepeatsData]) -> HashMap<i64, Vec<(i32, i32)>> {
        // Group repeat intervals by contig
        let mut intervals_by_contig: HashMap<i64, Vec<(i32, i32)>> = HashMap::new();
        for rep in repeats {
            if let Some(&contig_id) = self.contig_name_to_id.get(&rep.contig_name) {
                // Add both copies of the repeat (first copy and second copy)
                // Normalize so start <= end
                let (start1, end1) = (
                    rep.position1.min(rep.position2),
                    rep.position1.max(rep.position2),
                );
                let (start2, end2) = (
                    rep.position1prime.min(rep.position2prime),
                    rep.position1prime.max(rep.position2prime),
                );

                intervals_by_contig
                    .entry(contig_id)
                    .or_default()
                    .push((start1, end1));
                intervals_by_contig
                    .entry(contig_id)
                    .or_default()
                    .push((start2, end2));
            }
        }

        intervals_by_contig
    }
}

fn parse_autoblast_line(line: &str, line_num: usize) -> Option<RepeatsData> {
    if line.is_empty() || line.starts_with('#') {
        return None;
    }

    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() < 10 {
        eprintln!(
            "Warning: Skipping line {} with {} fields (expected 12)",
            line_num + 1,
            fields.len()
        );
        return None;
    }

    let contig_name = fields[0].to_string();
    let pident: f64 = fields[2].parse().unwrap_or(0.0);
    let qstart: i32 = fields[6].parse().unwrap_or(0);
    let qend: i32 = fields[7].parse().unwrap_or(0);
    let sstart: i32 = fields[8].parse().unwrap_or(0);
    let send: i32 = fields[9].parse().unwrap_or(0);

    // Skip self-hits (exact same region)
    if qstart == sstart && qend == send {
        return None;
    }

    // Determine if direct (same orientation) or inverted (opposite orientation)
    let is_direct = (qstart < qend && sstart < send) || (qstart > qend && sstart > send);

    Some(RepeatsData {
        contig_name,
        position1: qstart,
        position2: qend,
        position1prime: sstart,
        position2prime: send,
        pident,
        is_direct,
    })
}

fn duplication_percentage(intervals: Vec<(i32, i32)>, contig_length: i64) -> i32 {
    // Merge overlapping intervals
    let merged = merge_intervals(intervals);

    // Sum the total base pairs covered by merged intervals
    let total_bp: i64 = merged
        .iter()
        .map(|(start, end)| (*end - *start + 1) as i64)
        .sum();

    let dup_scale = crate::types::get_column_scale("Contig", "Duplication_percentage");
    let percentage = ((total_bp as f64 / contig_length as f64) * 100.0 * dup_scale).round() as i32;
    percentage
}
