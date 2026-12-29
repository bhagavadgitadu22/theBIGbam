//! Temporary process-local records. Each contig requires one positional read.
use crate::features::{CdsIndex, CdsInterval};
use anyhow::{Context, Result};
use std::io::{Read, Write};
use tempfile::NamedTempFile;

pub(super) struct Location {
    offset: u64,
    len: usize,
}

pub(super) fn append(
    out: &mut impl Write,
    end: &mut u64,
    intervals: &[CdsInterval],
) -> Result<Location> {
    let offset = *end;
    for interval in intervals {
        let dna = interval.nucleotide_sequence.as_bytes();
        for value in [
            interval.start,
            interval.end,
            interval.strand,
            dna.len() as i64,
        ] {
            out.write_all(&value.to_le_bytes())?;
        }
        out.write_all(dna)?;
        *end += 32 + dna.len() as u64;
    }
    Ok(Location {
        offset,
        len: (*end - offset).try_into()?,
    })
}

fn read_value(data: &mut &[u8]) -> Result<i64> {
    let mut bytes = [0; 8];
    data.read_exact(&mut bytes)?;
    Ok(i64::from_le_bytes(bytes))
}

impl Location {
    pub(super) fn read(&self, file: &NamedTempFile) -> Result<CdsIndex> {
        let mut buffer = vec![0; self.len];
        #[cfg(unix)]
        {
            use std::os::unix::fs::FileExt;
            file.as_file().read_exact_at(&mut buffer, self.offset)?;
        }
        #[cfg(not(unix))]
        {
            use std::io::{Seek, SeekFrom};
            let mut reader = file.reopen()?;
            reader.seek(SeekFrom::Start(self.offset))?;
            reader.read_exact(&mut buffer)?;
        }
        let mut data = buffer.as_slice();
        let mut intervals = Vec::new();
        while !data.is_empty() {
            let start = read_value(&mut data)?;
            let end = read_value(&mut data)?;
            let strand = read_value(&mut data)?;
            let len = usize::try_from(read_value(&mut data)?)?;
            let dna = data
                .get(..len)
                .context("Truncated temporary CDS sequence")?;
            intervals.push(CdsInterval {
                start,
                end,
                strand,
                nucleotide_sequence: String::from_utf8(dna.to_vec())?,
            });
            data = &data[len..];
        }
        Ok(CdsIndex::from_sorted_intervals(intervals))
    }
}
