//! Shared TSV writer for sparse view results and sampled numeric columns.
use anyhow::{ensure, Context, Result};
use duckdb::{
    arrow::array::{Array, StringArray},
    AccessMode, Config, Connection,
};
use std::time::{Duration, Instant};
use std::{
    collections::HashMap,
    fs::File,
    io::{BufWriter, Read, Seek, SeekFrom, Write},
};

/// Keep clock reads off the normal export path.
pub(crate) struct Timer(Option<Instant>);

impl Timer {
    pub fn new(enabled: bool) -> Self {
        Self(enabled.then(Instant::now))
    }

    pub fn elapsed(&self) -> Duration {
        self.0.map_or(Duration::ZERO, |start| start.elapsed())
    }

    pub fn lap(&mut self) -> Duration {
        if let Some(start) = self.0.as_mut() {
            let now = Instant::now();
            let duration = now.duration_since(*start);
            *start = now;
            duration
        } else {
            Duration::ZERO
        }
    }

    pub fn report(&self, references: usize, samples: usize) {
        if let Some(start) = self.0 {
            let seconds = start.elapsed().as_secs_f64();
            eprintln!("[diagnose] {references} references x {samples} samples, native export {seconds:.4} s, {:.1} references/s",
                references as f64 / seconds.max(1e-9));
        }
    }
}

pub(crate) fn open(db: &str) -> Result<Connection> {
    Ok(Connection::open_with_flags(
        db,
        Config::default().access_mode(AccessMode::ReadOnly)?,
    )?)
}

struct Matrix(BufWriter<File>);

impl Matrix {
    fn create<'a>(path: &str, label: &str, samples: impl Iterator<Item = &'a str>) -> Result<Self> {
        let mut out = Self(BufWriter::new(File::create(path)?));
        out.field(label)?;
        for name in samples {
            out.0.write_all(b"\t")?;
            out.field(name)?;
        }
        out.0.write_all(b"\r\n")?;
        Ok(out)
    }

    // Match csv.writer's tab dialect, including embedded quotes and newlines.
    fn field(&mut self, s: &str) -> Result<()> {
        if s.contains(['\t', '\r', '\n', '"']) {
            write!(self.0, "\"{}\"", s.replace('"', "\"\""))?;
        } else {
            self.0.write_all(s.as_bytes())?;
        }
        Ok(())
    }

    fn row(&mut self, name: &str, values: &mut [Option<String>], fill: &str) -> Result<()> {
        self.field(name)?;
        for cell in values {
            self.0.write_all(b"\t")?;
            self.field(cell.take().as_deref().unwrap_or(fill))?;
        }
        self.0.write_all(b"\r\n")?;
        Ok(())
    }
}

fn names(conn: &Connection, table: &str, view: &str) -> Result<Vec<String>> {
    let column = format!("{table}_name");
    let mut names = Vec::new();
    for query in [
        format!("SELECT {column} FROM {table} ORDER BY 1"),
        format!("SELECT DISTINCT {column} FROM {view} ORDER BY 1"),
    ] {
        let mut stmt = conn.prepare(&query)?;
        let mut rows = stmt.query([])?;
        while let Some(row) = rows.next()? {
            names.push(row.get(0)?);
        }
        if !names.is_empty() {
            break;
        }
    }
    Ok(names)
}

pub(crate) fn standard(
    db: &str,
    path: &str,
    mag: bool,
    view: &str,
    column: &str,
    diagnose: bool,
) -> Result<(usize, usize)> {
    let total = Timer::new(diagnose);
    let mut timer = Timer::new(diagnose);
    let conn = open(db)?;
    let label = if mag { "MAG" } else { "Contig" };
    let refs = names(&conn, label, view)?;
    let samples = names(&conn, "Sample", view)?;
    ensure!(!refs.is_empty() || !samples.is_empty(), "No data to export");
    let indices: HashMap<_, _> = samples
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i))
        .collect();
    let fill = if column == "Packaging_mechanism" {
        ""
    } else {
        "0"
    };
    if diagnose {
        eprintln!(
            "[diagnose] Load reference and sample names {:.4} s. Streaming {view} into TSV",
            timer.lap().as_secs_f64()
        );
    }
    let sql = format!("SELECT {label}_name::VARCHAR, Sample_name::VARCHAR, ({column})::VARCHAR FROM {view} ORDER BY 1");
    let schema = conn
        .prepare(&format!("{sql} LIMIT 0"))?
        .query_arrow([])?
        .get_schema();
    let mut stmt = conn.prepare(&sql)?;
    let mut batches = stmt.stream_arrow([], schema)?;
    let mut sql_time = timer.lap();
    let mut matrix_time = Duration::ZERO;
    let mut out = Matrix::create(path, label, samples.iter().map(String::as_str))?;
    let mut cells = vec![None; samples.len()];
    let mut current = 0;
    let mut write_time = timer.lap();
    // DuckDB produces batches lazily. Include each fetch in SQL time and
    // separate row construction from formatting and writing the TSV.
    loop {
        let batch = batches.next();
        sql_time += timer.lap();
        let Some(batch) = batch else { break };
        let strings = |i| {
            batch
                .column(i)
                .as_any()
                .downcast_ref::<StringArray>()
                .context("Expected VARCHAR export column")
        };
        let (entities, libraries, values) = (strings(0)?, strings(1)?, strings(2)?);
        for i in 0..batch.num_rows() {
            let name = entities.value(i);
            if current < refs.len() && refs[current] != name {
                matrix_time += timer.lap();
                while current < refs.len() && refs[current] != name {
                    out.row(&refs[current], &mut cells, fill)?;
                    current += 1;
                }
                write_time += timer.lap();
            }
            ensure!(current < refs.len(), "Unexpected {label} {name}");
            let j = *indices
                .get(libraries.value(i))
                .context("Unexpected sample")?;
            cells[j] = Some(if values.is_null(i) {
                String::new()
            } else {
                values.value(i).to_owned()
            });
        }
        matrix_time += timer.lap();
    }
    for name in &refs[current..] {
        out.row(name, &mut cells, fill)?;
    }
    out.0.flush()?;
    if diagnose {
        write_time += timer.lap();
        eprintln!("[diagnose] SQL execution and fetch {:.4} s, matrix construction {:.4} s, TSV writing {:.4} s",
                  sql_time.as_secs_f64(), matrix_time.as_secs_f64(), write_time.as_secs_f64());
        eprintln!("[diagnose] Temporary matrix 0 bytes (streaming)");
        total.report(refs.len(), samples.len());
    }
    Ok((refs.len(), samples.len()))
}

// Read contiguous blocks from each column to avoid a seek per cell.
pub(crate) fn transpose(
    mut file: File,
    path: &str,
    label: &str,
    refs: &[String],
    samples: &[crate::rarefaction::Sample],
    integer: bool,
    diagnose: bool,
) -> Result<()> {
    let mut timer = Timer::new(diagnose);
    let mut read_time = Duration::ZERO;
    let mut write_time = Duration::ZERO;
    let count = samples.len();
    ensure!(
        count > 0 && !refs.is_empty(),
        "No {label} references or samples"
    );
    let mut out = Matrix::create(path, label, samples.iter().map(|s| s.1.as_str()))?;
    let block = (1024 * 1024 / count).max(1).min(refs.len());
    let mut buffer = vec![0u8; block * count * 8];
    for (k, names) in refs.chunks(block).enumerate() {
        let size = names.len() * 8;
        write_time += timer.lap();
        for j in 0..count {
            file.seek(SeekFrom::Start(((j * refs.len() + k * block) * 8) as u64))?;
            file.read_exact(&mut buffer[j * size..(j + 1) * size])?;
        }
        read_time += timer.lap();
        for (i, name) in names.iter().enumerate() {
            out.field(name)?;
            for j in 0..count {
                let offset = j * size + i * 8;
                let value = f64::from_ne_bytes(buffer[offset..offset + 8].try_into()?);
                if integer {
                    write!(out.0, "\t{}", value as u64)?;
                } else {
                    write!(out.0, "\t{value:?}")?;
                }
            }
            out.0.write_all(b"\r\n")?;
        }
    }
    out.0.flush()?;
    if diagnose {
        write_time += timer.lap();
        eprintln!(
            "[diagnose] Transpose block reads {:.4} s, TSV writing including row assembly {:.4} s",
            read_time.as_secs_f64(),
            write_time.as_secs_f64()
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sparse_matrix_across_arrow_batches() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let db = dir.path().join("matrix.db");
        let out = dir.path().join("matrix.tsv");
        let conn = Connection::open(&db)?;
        conn.execute_batch("
            CREATE TABLE Contig AS SELECT unnest(['a','b','c']) Contig_name;
            CREATE TABLE Sample AS SELECT printf('s%04d',i) Sample_name FROM range(5000) r(i);
            CREATE VIEW metric AS SELECT Contig_name, Sample_name, right(Sample_name,4)::INT AS Read_count
              FROM Contig CROSS JOIN Sample WHERE Contig_name <> 'b' AND Sample_name <> 's0001';
        ")?;
        drop(conn);
        assert_eq!(
            standard(
                db.to_str().unwrap(),
                out.to_str().unwrap(),
                false,
                "metric",
                "Read_count",
                false
            )?,
            (3, 5000)
        );
        let matrix = std::fs::read_to_string(out)?;
        let mut rows = matrix.lines();
        assert_eq!(rows.next().unwrap().split('\t').count(), 5001);
        for name in ["a", "b", "c"] {
            let mut row = rows.next().unwrap().split('\t');
            assert_eq!(row.next(), Some(name));
            for j in 0..5000 {
                let expected = if name == "b" || j == 1 { 0 } else { j };
                assert_eq!(row.next().unwrap().parse::<usize>()?, expected);
            }
            assert!(row.next().is_none());
        }
        assert!(rows.next().is_none());
        Ok(())
    }
}
