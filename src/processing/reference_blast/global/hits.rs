//! Strict parsing and bounded persistence of global BLAST output.

use super::super::local_hit::InterHit;
use crate::db::{DbWriter};
use crate::types::{RepeatsData};
use crate::types::ContigInfo;
use anyhow::{Context, Result};
use std::collections::HashMap;
use std::io::{BufRead, BufReader};
use std::path::PathBuf;

pub(super) fn numeric_id(label: &str) -> Result<i64> {
    label
        .strip_prefix("lcl|")
        .unwrap_or(label)
        .strip_prefix('c')
        .with_context(|| format!("Invalid reference BLAST ID: {label:?}"))?
        .parse()
        .with_context(|| format!("Invalid reference BLAST ID: {label:?}"))
}

pub(super) fn import_outputs(
    writer: &DbWriter,
    contigs: &[ContigInfo],
    outputs: &[PathBuf],
) -> Result<usize> {
    let names = contigs
        .iter()
        .map(|contig| {
            writer
                .get_contig_id(&contig.name)
                .map(|id| (id, contig.name.as_str()))
                .context("Missing reference contig ID")
        })
        .collect::<Result<HashMap<_, _>>>()?;
    let mut buffer = HitBuffer::default();
    for path in outputs {
        for (line_index, line) in BufReader::new(std::fs::File::open(path)?).lines().enumerate() {
            let line = line?;
            if line.trim().is_empty() {
                continue;
            }
            let fields = line.split('\t').collect::<Vec<_>>();
            let row = GlobalAlignment::parse(&fields).map_err(|error| {
                anyhow::anyhow!(
                    "Parsing reference BLAST output {} at line {}: {error:#}",
                    path.display(),
                    line_index + 1
                )
            })?;
            if !buffer.push(row, &names)? {
                continue;
            }
            if buffer.repeats.len() + buffer.hits.len() >= 10_000 {
                buffer.flush(writer)?;
            }
        }
    }
    writer.write_mag_blast_batch(&buffer.repeats, &buffer.hits)?;
    Ok(buffer.hit_count)
}

struct GlobalAlignment {
    q: i64,
    s: i64,
    identity: f64,
    p1: i32,
    p2: i32,
    p1p: i32,
    p2p: i32,
}
impl GlobalAlignment {
    fn parse(fields: &[&str]) -> Result<Self> {
        anyhow::ensure!(fields.len() >= 12, "Malformed global BLAST row");
        let q = numeric_id(fields[0])?;
        let s = numeric_id(fields[1])?;
        let identity = fields[2].parse::<f64>()?;
        let p1 = fields[6].parse::<i32>()?;
        let p2 = fields[7].parse::<i32>()?;
        let p1p = fields[8].parse::<i32>()?;
        let p2p = fields[9].parse::<i32>()?;
        Ok(Self {
            q,
            s,
            identity,
            p1,
            p2,
            p1p,
            p2p,
        })
    }
}

#[derive(Default)]
struct HitBuffer {
    repeats: Vec<RepeatsData>,
    hits: Vec<InterHit>,
    hit_count: usize,
}
impl HitBuffer {
    fn push(&mut self, row: GlobalAlignment, names: &HashMap<i64, &str>) -> Result<bool> {
        let GlobalAlignment {
            q,
            s,
            identity,
            p1,
            p2,
            p1p,
            p2p,
        } = row;
        let query = names.get(&q).context("Unknown query reference ID")?;
        let subject = names.get(&s).context("Unknown subject reference ID")?;
        if q == s {
            if p1 == p1p && p2 == p2p {
                return Ok(false);
            }
            self.repeats.push(RepeatsData {
                contig_name: (*query).to_owned(),
                position1: p1,
                position2: p2,
                position1prime: p1p,
                position2prime: p2p,
                pident: identity,
                is_direct: (p1 < p2) == (p1p < p2p),
            });
        } else {
            self.hits.push((
                (*query).to_owned(),
                (*subject).to_owned(),
                p1,
                p2,
                p1p,
                p2p,
                identity,
            ));
            self.hit_count += 1;
        }
        Ok(true)
    }

    fn flush(&mut self, writer: &DbWriter) -> Result<()> {
        writer.write_mag_blast_batch(&self.repeats, &self.hits)?;
        self.repeats.clear();
        self.hits.clear();
        Ok(())
    }
}

#[cfg(test)]
mod tests;
