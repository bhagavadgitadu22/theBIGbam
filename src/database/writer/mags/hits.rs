//! Bounded directed-hit encoding and persistence, grouped by query contig.

use anyhow::{Context, Result};
use duckdb::{params, Appender, Connection};
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};

use super::DbWriter;
use crate::blob::{encode_sparse_blob, EncodedBlob, EventMeta, MetadataFlags};
use crate::database::reporting::BlobSize;
use crate::types::feature_name_to_id;

#[cfg(test)]
mod tests;

type Hits = Vec<(i64, i32, i32, i32)>;
type HitRow = (i64, i64, i32, i32, i32);
type EncodedHits = (i64, EncodedBlob, EncodedBlob);

impl DbWriter {
    pub(super) fn write_hit_features(&self, within_mag: bool) -> Result<()> {
        let features = HitFeatures::new(within_mag)?;
        let reporting = self
            .size_report
            .lock()
            .map_err(|e| anyhow::anyhow!("{e}"))?
            .is_some();
        let encoding = HitEncoding::new(features, &self.contig_id_to_length);
        let conn = self.lock_conn()?;
        clear_hit_features(&conn, features)?;
        let sql = hit_query(self.is_mag_mode, within_mag);
        let mut stmt = conn.prepare(&sql)?;
        let rows = stmt.query_map([], |r| {
            Ok((
                r.get::<_, i64>(0)?,
                r.get::<_, i64>(1)?,
                r.get::<_, i32>(2)?,
                r.get::<_, i32>(3)?,
                r.get::<_, i32>(4)?,
            ))
        })?;
        let mut writer = HitBatchWriter::new(&conn, encoding, reporting)?;
        writer.write_rows(rows)?;
        if reporting {
            self.record_blob_sizes("Contig_blob", std::mem::take(&mut writer.sizes))?;
            self.flush_size_report(false)?;
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
struct HitFeatures {
    count_name: &'static str,
    identity_name: &'static str,
    count_id: i16,
    identity_id: i16,
}

impl HitFeatures {
    fn new(within_mag: bool) -> Result<Self> {
        let count_name = if within_mag {
            "hit_count_within_mag"
        } else {
            "hit_count"
        };
        let identity_name = if within_mag {
            "hit_identity_within_mag"
        } else {
            "hit_identity"
        };
        let count_id = feature_name_to_id(count_name).context("Missing hit count feature")?;
        let identity_id =
            feature_name_to_id(identity_name).context("Missing hit identity feature")?;
        Ok(Self {
            count_name,
            identity_name,
            count_id,
            identity_id,
        })
    }
}

fn clear_hit_features(conn: &Connection, features: HitFeatures) -> Result<()> {
    let HitFeatures {
        count_id,
        identity_id,
        ..
    } = features;
    for id in [count_id, identity_id] {
        conn.execute(
            "DELETE FROM Contig_blob_chunk WHERE Feature_id=?",
            params![id],
        )?;
        conn.execute("DELETE FROM Contig_blob WHERE Feature_id=?", params![id])?;
    }
    Ok(())
}

fn hit_query(is_mag_mode: bool, within_mag: bool) -> String {
    let same_mag="EXISTS (SELECT 1 FROM MAG_contigs_association a JOIN MAG_contigs_association b ON a.MAG_id=b.MAG_id WHERE a.Contig_id=h.Contig_id_1 AND b.Contig_id=h.Contig_id_2)";
    let predicate = if !is_mag_mode {
        "TRUE".to_owned()
    } else if within_mag {
        same_mag.to_owned()
    } else {
        format!("NOT ({same_mag})")
    };
    // DuckDB manages/spills the sort; Rust consumes rows one query contig at a time.
    let sql=format!("SELECT Contig_id_1,Contig_id_2,Position1,Position2,Pident FROM Contig_blast_hits h WHERE Contig_id_1<>Contig_id_2 AND {predicate} ORDER BY Contig_id_1");
    sql
}

struct HitEncoding<'lengths> {
    features: HitFeatures,
    lengths: &'lengths HashMap<i64, i32>,
    raw_scale: f64,
    feature_scale: f64,
}

impl<'lengths> HitEncoding<'lengths> {
    fn new(features: HitFeatures, lengths: &'lengths HashMap<i64, i32>) -> Self {
        let raw_scale = crate::types::get_column_scale("Contig_directRepeats", "Pident");
        let feature_scale = crate::types::get_value_scale(features.identity_name).multiplier();
        Self {
            features,
            lengths,
            raw_scale,
            feature_scale,
        }
    }

    fn encode(&self, (cid, hits): (i64, Hits)) -> Result<Option<EncodedHits>> {
        let clen = self.lengths.get(&cid).copied().unwrap_or(0).max(0) as usize;
        if clen == 0 {
            return Ok(None);
        }
        let (count_diff, max_ident) = hit_arrays(clen, &hits);
        let SparseHitValues {
            positions: pos_vec,
            counts: count_vec,
            identities: ident_vec,
            metadata: meta_vec,
        } = sparse_hit_values(
            clen,
            &count_diff,
            &max_ident,
            self.raw_scale,
            self.feature_scale,
        );
        let HitFeatures {
            count_name,
            identity_name,
            ..
        } = self.features;
        if pos_vec.is_empty() {
            return Ok(None);
        }
        let count = encode_sparse_blob(
            &pos_vec,
            &count_vec,
            None,
            MetadataFlags::default(),
            crate::types::get_value_scale(count_name),
            clen as u32,
        );
        count.ensure_valid()?;
        let identity = encode_sparse_blob(
            &pos_vec,
            &ident_vec,
            Some(&meta_vec),
            MetadataFlags {
                has_partner: true,
                ..Default::default()
            },
            crate::types::get_value_scale(identity_name),
            clen as u32,
        );
        identity.ensure_valid()?;
        Ok(Some((cid, count, identity)))
    }

    fn estimate(&self, cid: i64, hits: &Hits) -> usize {
        let lengths = self.lengths;
        (lengths.get(&cid).copied().unwrap_or(0).max(0) as usize)
            .saturating_mul(std::mem::size_of::<EventMeta>() + 64)
            .saturating_add(
                hits.capacity()
                    .saturating_mul(std::mem::size_of::<(i64, i32, i32, i32)>()),
            )
    }
}

fn hit_arrays(clen: usize, hits: &Hits) -> (Vec<i32>, Vec<(i32, i64)>) {
    let mut count_diff = vec![0i32; clen + 1];
    let mut max_ident = vec![(0i32, 0i64); clen];

    for &(partner, a, b, pident) in hits {
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        let lo = (lo as i64).max(1);
        let hi = (hi as i64).min(clen as i64);
        if lo > hi {
            continue;
        }
        let (lo, hi) = ((lo - 1) as usize, (hi - 1) as usize);

        count_diff[lo] += 1;
        if hi + 1 <= clen {
            count_diff[hi + 1] -= 1;
        }

        for pos in lo..=hi.min(clen - 1) {
            if pident > max_ident[pos].0
                || (pident == max_ident[pos].0 && partner < max_ident[pos].1)
            {
                max_ident[pos] = (pident, partner);
            }
        }
    }

    (count_diff, max_ident)
}

struct SparseHitValues {
    positions: Vec<u32>,
    counts: Vec<i32>,
    identities: Vec<i32>,
    metadata: Vec<EventMeta>,
}

fn sparse_hit_values(
    clen: usize,
    count_diff: &[i32],
    max_ident: &[(i32, i64)],
    raw_scale: f64,
    feature_scale: f64,
) -> SparseHitValues {
    let mut running = 0i32;
    let mut pos_vec = Vec::new();
    let mut count_vec = Vec::new();
    let mut ident_vec = Vec::new();
    let mut meta_vec = Vec::new();
    for i in 0..clen {
        running += count_diff[i];
        if running > 0 {
            pos_vec.push(i as u32);
            count_vec.push(running);
            ident_vec.push((max_ident[i].0 as f64 / raw_scale * feature_scale).round() as i32);
            meta_vec.push(EventMeta {
                partner: Some(max_ident[i].1 as i32),
                ..Default::default()
            });
        }
    }

    SparseHitValues {
        positions: pos_vec,
        counts: count_vec,
        identities: ident_vec,
        metadata: meta_vec,
    }
}

// Preserve chunk-before-zoom destruction and per-batch explicit flushes.
struct HitBatchWriter<'conn, 'lengths> {
    chunks: Appender<'conn>,
    zoom: Appender<'conn>,
    encoding: HitEncoding<'lengths>,
    sizes: BTreeMap<String, BlobSize>,
    reporting: bool,
}

impl<'conn, 'lengths> HitBatchWriter<'conn, 'lengths> {
    fn new(
        conn: &'conn Connection,
        encoding: HitEncoding<'lengths>,
        reporting: bool,
    ) -> Result<Self> {
        let zoom = conn.appender("Contig_blob")?;
        let chunks = conn.appender("Contig_blob_chunk")?;
        Ok(Self {
            chunks,
            zoom,
            encoding,
            sizes: BTreeMap::new(),
            reporting,
        })
    }

    fn write_rows<I>(&mut self, rows: I) -> Result<()>
    where
        I: IntoIterator<Item = duckdb::Result<HitRow>>,
    {
        let budget = 64 * 1024 * 1024;
        let workers = rayon::current_num_threads().clamp(1, 32);
        let mut batch = Vec::new();
        let mut bytes = 0usize;
        let mut current = None;
        let mut hits = Hits::new();
        for row in rows {
            let (cid, partner, start, end, identity) = row?;
            if current != Some(cid) {
                if let Some(previous) = current {
                    bytes = bytes.saturating_add(self.encoding.estimate(previous, &hits));
                    batch.push((previous, std::mem::take(&mut hits)));
                    if bytes >= budget || batch.len() >= workers {
                        self.flush_batch(&mut batch)?;
                        bytes = 0;
                    }
                }
                current = Some(cid);
            }
            hits.push((partner, start, end, identity));
        }
        if let Some(cid) = current {
            batch.push((cid, hits));
        }
        self.flush_batch(&mut batch)?;
        Ok(())
    }

    fn flush_batch(&mut self, batch: &mut Vec<(i64, Hits)>) -> Result<()> {
        let encoding = &self.encoding;
        let encoded = std::mem::take(batch)
            .into_par_iter()
            .map(|input| encoding.encode(input))
            .collect::<Result<Vec<_>>>()?;
        let HitFeatures {
            count_name,
            count_id,
            identity_name,
            identity_id,
        } = self.encoding.features;
        for (cid, count, identity) in encoded.into_iter().flatten() {
            for (name, id, blob) in [
                (count_name, count_id, count),
                (identity_name, identity_id, identity),
            ] {
                self.zoom
                    .append_row(params![cid, id, blob.zoom.as_slice()])?;
                if self.reporting {
                    self.sizes.entry(name.to_owned()).or_default().record(&blob);
                }
                for (index, chunk) in blob.chunks.iter().enumerate() {
                    if blob.should_store_chunk(chunk) {
                        self.chunks
                            .append_row(params![cid, id, index as i16, chunk.as_slice()])?;
                    }
                }
            }
        }
        self.zoom.flush()?;
        self.chunks.flush()?;
        Ok(())
    }
}

#[cfg(feature = "python")]
pub(crate) fn encode_query_hits(length: i32, hits: Hits) -> Result<Vec<(i16, EncodedBlob)>> {
    let features = HitFeatures::new(false)?;
    let lengths = HashMap::from([(0, length)]);
    Ok(
        match HitEncoding::new(features, &lengths).encode((0, hits))? {
            Some((_, count, identity)) => {
                vec![(features.count_id, count), (features.identity_id, identity)]
            }
            None => Vec::new(),
        },
    )
}
