//! Summary-only rarefaction. No read alignments or coverage blobs are loaded.
mod sampling;

use crate::export;
use anyhow::{ensure, Context, Result};
#[cfg(test)]
use duckdb::Connection;
use rand::{rngs::StdRng, SeedableRng};
use std::collections::HashMap;
use std::io::{BufWriter, Write};

#[derive(Default, Clone, Copy)]
struct Totals {
    reads: u64,
    bases: f64,
    covered: f64,
}

struct Summary {
    index: usize,
    length: f64,
    reads: u64,
    depth: f64,
    af: f64,
    lambda: f64,
}

impl Totals {
    fn add(&mut self, row: &Summary, retained: u64) {
        let q = retained as f64 / row.reads as f64;
        self.reads += retained;
        self.bases += row.length * (row.depth * q);
        self.covered += row.length * sampling::thin(row.af, row.lambda, q);
    }

    fn metric(self, length: f64, metric: &str, min_af: f64, min_depth: f64) -> Result<f64> {
        if self.reads == 0 {
            return Ok(0.0);
        }
        let depth = self.bases / length;
        let af = 100.0 * self.covered / length;
        if af + 1e-10 < min_af || depth + 1e-12 < min_depth {
            return Ok(0.0);
        }
        Ok(match metric {
            "Detection_probability" => 1.0,
            "Read_count" => self.reads as f64,
            "Aligned_bases" => self.bases.round(),
            "Coverage_mean" => depth,
            "Aligned_fraction_percentage" => af,
            "Expected_aligned_fraction" => crate::types::expected_aligned_fraction(depth),
            _ => anyhow::bail!("Unsupported rarefaction metric {metric}"),
        })
    }
}

pub(crate) struct Export<'a> {
    pub db: &'a str,
    pub mag: bool,
    pub metric: &'a str,
    pub min_af: f64,
    pub min_depth: f64,
    pub seed: u64,
    pub replicates: u32,
    pub diagnose: bool,
    pub scales: (f64, f64),
}

// Sample_id, Sample_name, library size and number of individual reads to draw.
pub(crate) type Sample = (i64, String, u64, u64);

impl Export<'_> {
    pub fn run(&self, samples: Vec<Sample>, path: &str) -> Result<usize> {
        ensure!(self.replicates > 0, "Expected at least one replicate");
        let total = export::Timer::new(self.diagnose);
        let conn = export::open(self.db)?;
        let table = if self.mag { "MAG" } else { "Contig" };
        let mut names = Vec::new();
        let mut lengths = Vec::new();
        let mut indices = HashMap::new();
        let sql = format!(
            "SELECT {table}_id, {table}_name, {table}_length FROM {table} ORDER BY {table}_name"
        );
        let mut refs = conn.prepare(&sql)?;
        let mut rows = refs.query([])?;
        while let Some(row) = rows.next()? {
            let length = row.get::<_, i64>(2)?;
            ensure!(length > 0, "Invalid {table} length");
            indices.insert(row.get::<_, i64>(0)?, names.len());
            names.push(row.get::<_, String>(1)?);
            lengths.push(length as f64);
        }
        let mut membership = HashMap::new();
        if self.mag {
            let mut assoc =
                conn.prepare("SELECT Contig_id, MAG_id FROM MAG_contigs_association")?;
            let mut members = assoc.query([])?;
            while let Some(row) = members.next()? {
                let contig: i64 = row.get(0)?;
                let mag: i64 = row.get(1)?;
                ensure!(
                    membership.insert(contig, mag).is_none(),
                    "Contig {contig} belongs to multiple MAGs"
                );
            }
        }

        // Read only stored summary columns. The order is identical for all metrics and views.
        let mut coverage = conn.prepare(
            "SELECT p.Contig_id, c.Contig_length, p.Read_count, p.Coverage_mean, p.Aligned_fraction_percentage
             FROM Coverage p JOIN Contig c USING (Contig_id)
             WHERE p.Sample_id = ? ORDER BY p.Contig_id"
        )?;
        let mut output = BufWriter::new(tempfile::tempfile()?);
        let mut totals = vec![Totals::default(); names.len()];
        let mut sums = vec![0.0; names.len()];
        let mut summaries = Vec::new();
        let mut touched = Vec::new();
        if self.diagnose {
            eprintln!("[diagnose] Reference and SQL setup {:.4} s, {} replicates requested, seed {}, expected temporary matrix {} bytes",
                      total.elapsed().as_secs_f64(), self.replicates, self.seed, names.len() as u128 * samples.len() as u128 * 8);
        }
        for (idx, (id, name, population, draws)) in samples.iter().enumerate() {
            if self.diagnose {
                eprintln!(
                    "[diagnose] Sample {}/{} {name:?}, drawing {draws} of {population} reads",
                    idx + 1,
                    samples.len()
                );
            }
            let sample_time = export::Timer::new(self.diagnose);
            let mut timer = export::Timer::new(self.diagnose);
            ensure!(draws <= population, "Invalid target for sample {name}");
            let stream = name
                .bytes()
                .fold(self.seed, |s, b| (s ^ b as u64).wrapping_mul(1099511628211));
            summaries.clear();
            sums.fill(0.0);
            let mut remaining = *population;
            let mut rows = coverage.query([id])?;
            while let Some(row) = rows.next()? {
                let contig: i64 = row.get(0)?;
                let length: i64 = row.get(1)?;
                let reads: u64 = row.get(2)?;
                ensure!(
                    reads <= remaining,
                    "Read_count sum exceeds Number_of_reads for sample '{name}'"
                );
                remaining -= reads;
                if reads == 0 {
                    continue;
                }
                let entity = if self.mag {
                    *membership
                        .get(&contig)
                        .with_context(|| format!("Contig {contig} has no MAG"))?
                } else {
                    contig
                };
                let index = *indices.get(&entity).context("Missing reference")?;
                let depth = row.get::<_, f64>(3)? / self.scales.0;
                let af = row.get::<_, f64>(4)? / self.scales.1 / 100.0;
                ensure!(
                    length > 0 && depth >= 0.0 && depth.is_finite() && (0.0..=1.0).contains(&af),
                    "Invalid coverage summary for sample '{name}', contig {contig}"
                );
                summaries.push(Summary {
                    index,
                    length: length as f64,
                    reads,
                    depth,
                    af,
                    lambda: 0.0,
                });
            }
            let sql_time = timer.lap();
            for row in &mut summaries {
                row.lambda = sampling::fit(row.af, row.depth);
            }
            let fit_time = timer.lap();
            // Full-depth draws are identical. Replicate zero keeps the original seed.
            let runs = if population == draws {
                1
            } else {
                self.replicates
            };
            for rep in 0..runs {
                let seed = stream.wrapping_add((rep as u64).wrapping_mul(0x9e3779b97f4a7c15));
                let mut rng = StdRng::seed_from_u64(seed);
                let (mut n, mut left) = (*population, *draws);
                // Conditional hypergeometrics leave unmapped and filtered reads in the last category.
                for row in &summaries {
                    if left == 0 {
                        break;
                    }
                    let retained = sampling::draw(&mut rng, n, row.reads, left);
                    n -= row.reads;
                    left -= retained;
                    if retained > 0 {
                        let total = &mut totals[row.index];
                        if total.reads == 0 {
                            touched.push(row.index);
                        }
                        total.add(row, retained);
                    }
                }
                // Aggregate all member contigs before testing MAG thresholds on this draw.
                // Only reset references that received reads, even for very sparse samples.
                for i in touched.drain(..) {
                    let total = std::mem::take(&mut totals[i]);
                    sums[i] +=
                        total.metric(lengths[i], self.metric, self.min_af, self.min_depth)?;
                }
            }
            let sampling_time = timer.lap();
            for sum in &sums {
                output.write_all(&(sum / runs as f64).to_ne_bytes())?;
            }
            if self.diagnose {
                eprintln!("[diagnose] {name:?} {} contigs, SQL and validation {:.4} s, Poisson fit {:.4} s, sampling and metrics {:.4} s ({} executed, {:.3} ms/replicate), column staging {:.4} s, sample total {:.4} s",
                    summaries.len(), sql_time.as_secs_f64(), fit_time.as_secs_f64(), sampling_time.as_secs_f64(), runs,
                    sampling_time.as_secs_f64()*1000.0/runs as f64, timer.elapsed().as_secs_f64(), sample_time.elapsed().as_secs_f64());
            }
        }
        let integer = self.replicates == 1 && matches!(self.metric, "Read_count" | "Aligned_bases");
        let file = output.into_inner()?;
        if self.diagnose {
            eprintln!(
                "[diagnose] Temporary matrix {} bytes. Transposing to TSV",
                file.metadata()?.len()
            );
        }
        export::transpose(file, path, table, &names, &samples, integer, self.diagnose)?;
        total.report(names.len(), samples.len());
        Ok(names.len())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn draw_is_random_and_preserves_the_library_budget() {
        let mut rng = StdRng::seed_from_u64(12);
        let mut sum = 0;
        for _ in 0..5000 {
            let a = sampling::draw(&mut rng, 1000, 100, 250);
            let b = sampling::draw(&mut rng, 900, 800, 250 - a);
            let rest = sampling::draw(&mut rng, 100, 100, 250 - a - b);
            assert_eq!(a + b + rest, 250);
            sum += a;
        }
        assert!((sum as f64 / 5000.0 - 25.0).abs() < 0.25);
    }

    #[test]
    fn summaries_only_mag_export() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("test.db");
        let db = path.to_str().unwrap();
        let conn = Connection::open(db).unwrap();
        conn.execute_batch(
            "
            CREATE TABLE MAG AS SELECT 1 MAG_id, 'genome' MAG_name, 400 MAG_length;
            CREATE TABLE Contig AS SELECT 7 Contig_id, 100 Contig_length UNION ALL SELECT 8, 300;
            CREATE TABLE MAG_contigs_association AS SELECT Contig_id, 1 MAG_id FROM Contig;
            CREATE TABLE Coverage AS SELECT 7 Contig_id, 2 Sample_id, 100 Read_count,
                40000 Coverage_mean, 1000000 Aligned_fraction_percentage;
        ",
        )
        .unwrap();
        drop(conn);
        let mut export = Export {
            db,
            mag: true,
            metric: "Coverage_mean",
            min_af: 20.,
            min_depth: 0.5,
            seed: 1,
            replicates: 5,
            diagnose: false,
            scales: (10000., 10000.),
        };
        for (i, (threshold, expected)) in [(20., 0.5), (25., 0.)].into_iter().enumerate() {
            export.min_af = threshold;
            let scratch = dir.path().join(i.to_string());
            let names = export
                .run(
                    vec![(2, "one".to_owned(), 100, 50)],
                    scratch.to_str().unwrap(),
                )
                .unwrap();
            assert_eq!(names, 1);
            let tsv = std::fs::read_to_string(scratch).unwrap();
            assert_eq!(tsv, format!("MAG\tone\r\ngenome\t{expected:?}\r\n"));
        }
    }
}
