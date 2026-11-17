//! Sparse metadata field encoding and decoding.

use super::*;

/// Encode sparse metadata in columnar format.
/// Each field type is packed together for better compression.
pub(super) fn encode_sparse_metadata(metadata: &[EventMeta], flags: &MetadataFlags) -> Vec<u8> {
    let mut buf = Vec::new();

    // Stats: mean[], median[], std[] — each as i32 little-endian
    if flags.has_stats {
        for m in metadata {
            write_i32(&mut buf, m.mean.unwrap_or(0));
        }
        for m in metadata {
            write_i32(&mut buf, m.median.unwrap_or(0));
        }
        for m in metadata {
            write_i32(&mut buf, m.std.unwrap_or(0));
        }
    }

    // Sequences: [len: u8, bytes: u8[], prevalence: i16] per event
    if flags.has_sequence {
        for m in metadata {
            if let Some(ref seq) = m.sequence {
                let len = seq.len().min(255) as u8;
                buf.push(len);
                buf.extend_from_slice(&seq[..len as usize]);
            } else {
                buf.push(0);
            }
        }
        // Prevalence as i16 array (columnar, after all sequences)
        for m in metadata {
            let prev = m.prevalence.unwrap_or(0);
            buf.extend_from_slice(&prev.to_le_bytes());
        }
    }

    // Codons: [category: u8, codon_id: u8, aa_id: u8] per event — 3 bytes total
    if flags.has_codons {
        for m in metadata {
            buf.push(m.codon_category.unwrap_or(255));
        }
        for m in metadata {
            buf.push(m.codon_id.unwrap_or(255));
        }
        for m in metadata {
            buf.push(m.aa_id.unwrap_or(255));
        }
    }

    // Partner contig_id: n × i32 little-endian (-1 = no partner)
    if flags.has_partner {
        for m in metadata {
            write_i32(&mut buf, m.partner.unwrap_or(-1));
        }
    }

    buf
}

/// Decode the columnar sparse metadata block (see `encode_sparse_metadata`)
/// for exactly `n` events.
pub(super) fn decode_sparse_metadata_block(
    bytes: &[u8],
    flags: &MetadataFlags,
    n: usize,
) -> anyhow::Result<Vec<EventMeta>> {
    let bytes_per_event = usize::from(flags.has_stats) * 12
        + usize::from(flags.has_sequence) * 3
        + usize::from(flags.has_codons) * 3
        + usize::from(flags.has_partner) * 4;
    let minimum = n
        .checked_mul(bytes_per_event)
        .ok_or_else(|| anyhow::anyhow!("Sparse metadata size overflow"))?;
    anyhow::ensure!(minimum <= bytes.len(), "Truncated sparse metadata");
    let mut meta: Vec<EventMeta> = (0..n).map(|_| EventMeta::default()).collect();
    let mut off = 0usize;

    if flags.has_stats {
        for m in meta.iter_mut() {
            anyhow::ensure!(!(off + 4 > bytes.len()), "Truncated sparse metadata");
            m.mean = Some(i32::from_le_bytes([
                bytes[off],
                bytes[off + 1],
                bytes[off + 2],
                bytes[off + 3],
            ]));
            off += 4;
        }
        for m in meta.iter_mut() {
            anyhow::ensure!(!(off + 4 > bytes.len()), "Truncated sparse metadata");
            m.median = Some(i32::from_le_bytes([
                bytes[off],
                bytes[off + 1],
                bytes[off + 2],
                bytes[off + 3],
            ]));
            off += 4;
        }
        for m in meta.iter_mut() {
            anyhow::ensure!(!(off + 4 > bytes.len()), "Truncated sparse metadata");
            m.std = Some(i32::from_le_bytes([
                bytes[off],
                bytes[off + 1],
                bytes[off + 2],
                bytes[off + 3],
            ]));
            off += 4;
        }
    }

    if flags.has_sequence {
        for m in meta.iter_mut() {
            anyhow::ensure!(!(off >= bytes.len()), "Truncated sparse metadata");
            let len = bytes[off] as usize;
            off += 1;
            anyhow::ensure!(!(off + len > bytes.len()), "Truncated sparse metadata");
            if len > 0 {
                m.sequence = Some(bytes[off..off + len].to_vec());
            }
            off += len;
        }
        for m in meta.iter_mut() {
            anyhow::ensure!(!(off + 2 > bytes.len()), "Truncated sparse metadata");
            m.prevalence = Some(i16::from_le_bytes([bytes[off], bytes[off + 1]]));
            off += 2;
        }
    }

    if flags.has_codons {
        for m in meta.iter_mut() {
            anyhow::ensure!(!(off >= bytes.len()), "Truncated sparse metadata");
            let v = bytes[off];
            off += 1;
            m.codon_category = if v == 255 { None } else { Some(v) };
        }
        for m in meta.iter_mut() {
            anyhow::ensure!(!(off >= bytes.len()), "Truncated sparse metadata");
            let v = bytes[off];
            off += 1;
            m.codon_id = if v == 255 { None } else { Some(v) };
        }
        for m in meta.iter_mut() {
            anyhow::ensure!(!(off >= bytes.len()), "Truncated sparse metadata");
            let v = bytes[off];
            off += 1;
            m.aa_id = if v == 255 { None } else { Some(v) };
        }
    }

    if flags.has_partner {
        for m in meta.iter_mut() {
            anyhow::ensure!(!(off + 4 > bytes.len()), "Truncated sparse metadata");
            let v =
                i32::from_le_bytes([bytes[off], bytes[off + 1], bytes[off + 2], bytes[off + 3]]);
            m.partner = Some(v);
            off += 4;
        }
    }

    anyhow::ensure!(off == bytes.len(), "Trailing sparse metadata");
    Ok(meta)
}
