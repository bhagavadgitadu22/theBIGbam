//! CIGAR/MD cursor and mismatch/indel updates.

use super::*;

#[derive(Default)]
struct CigarCursor {
    ref_pos: usize,
    query_pos: usize,
    md_pos: usize,
    md_match_remaining: usize,
}

/// Unified CIGAR + MD + SEQ walk: indels, mismatches, and sequence extraction.
#[inline]
pub(super) fn process_cigar_walk(arrays: &mut FeatureArrays, ctx: &ReadContext) {
    let mut cursor = CigarCursor {
        ref_pos: ctx.raw_start,
        ..CigarCursor::default()
    };

    let md_bytes = ctx.md_tag.unwrap_or(&[]);
    let has_md = !md_bytes.is_empty();
    let has_seq = !ctx.seq.is_empty();

    for &(op, len) in ctx.cigar_raw {
        let c = op as u8 as char;
        let len_usize = len as usize;

        match c {
            'M' | '=' | 'X' => {
                walk_aligned(
                    arrays,
                    ctx,
                    &mut cursor,
                    len_usize,
                    md_bytes,
                    has_md,
                    has_seq,
                );
            }
            'I' => {
                walk_insertion(arrays, ctx, &mut cursor, len, len_usize, has_seq);
            }
            'D' => {
                walk_deletion(arrays, ctx, &mut cursor, len, len_usize, md_bytes);
            }
            'S' => {
                cursor.query_pos += len_usize;
            }
            'N' => {
                cursor.ref_pos += len_usize;
            }
            'H' => {}
            _ => {
                if raw_cigar_consumes_ref(op) {
                    cursor.ref_pos += len_usize;
                }
            }
        }
    }
}
#[inline]
fn walk_aligned(
    arrays: &mut FeatureArrays,
    ctx: &ReadContext,
    cursor: &mut CigarCursor,
    len_usize: usize,
    md_bytes: &[u8],
    has_md: bool,
    has_seq: bool,
) {
    if has_md {
        let mut remaining = len_usize;
        while remaining > 0 {
            if cursor.md_match_remaining > 0 {
                let consume = cursor.md_match_remaining.min(remaining);
                cursor.ref_pos += consume;
                cursor.query_pos += consume;
                remaining -= consume;
                cursor.md_match_remaining -= consume;
            } else if cursor.md_pos < md_bytes.len() {
                let b = md_bytes[cursor.md_pos];
                if b.is_ascii_digit() {
                    let mut num = 0usize;
                    while cursor.md_pos < md_bytes.len() && md_bytes[cursor.md_pos].is_ascii_digit()
                    {
                        num = num * 10 + (md_bytes[cursor.md_pos] - b'0') as usize;
                        cursor.md_pos += 1;
                    }
                    cursor.md_match_remaining = num;
                } else if b.is_ascii_uppercase() {
                    record_mismatch(arrays, ctx, cursor, has_seq);
                    cursor.ref_pos += 1;
                    cursor.query_pos += 1;
                    remaining -= 1;
                    cursor.md_pos += 1;
                } else if b == b'^' {
                    break;
                } else {
                    cursor.md_pos += 1;
                }
            } else {
                cursor.ref_pos += remaining;
                cursor.query_pos += remaining;
                remaining = 0;
            }
        }
    } else {
        cursor.ref_pos += len_usize;
        cursor.query_pos += len_usize;
    }
}

#[inline]
fn walk_insertion(
    arrays: &mut FeatureArrays,
    ctx: &ReadContext,
    cursor: &mut CigarCursor,
    len: u32,
    len_usize: usize,
    has_seq: bool,
) {
    let normalized_pos = cursor.ref_pos % ctx.ref_length;
    arrays.insertion_lengths[normalized_pos].push(len);
    if has_seq && cursor.query_pos + len_usize <= ctx.seq.len() {
        if len_usize <= 40 {
            track_sequence(
                &mut arrays.insertion_sequences,
                normalized_pos,
                &ctx.seq[cursor.query_pos..cursor.query_pos + len_usize],
            );
        } else {
            let mut v = ctx.seq[cursor.query_pos..cursor.query_pos + 20].to_vec();
            v.extend_from_slice(b"...");
            v.extend_from_slice(
                &ctx.seq[cursor.query_pos + len_usize - 20..cursor.query_pos + len_usize],
            );
            track_sequence(&mut arrays.insertion_sequences, normalized_pos, &v);
        }
    }
    cursor.query_pos += len_usize;
}

#[inline]
fn walk_deletion(
    arrays: &mut FeatureArrays,
    ctx: &ReadContext,
    cursor: &mut CigarCursor,
    len: u32,
    len_usize: usize,
    md_bytes: &[u8],
) {
    let normalized_pos = cursor.ref_pos % ctx.ref_length;
    arrays.deletion_lengths[normalized_pos].push(len);
    for j in 0..len_usize {
        arrays.deletions[(cursor.ref_pos + j) % ctx.ref_length] += 1;
    }
    cursor.ref_pos += len_usize;
    if cursor.md_pos < md_bytes.len() && md_bytes[cursor.md_pos] == b'^' {
        cursor.md_pos += 1;
        while cursor.md_pos < md_bytes.len() && md_bytes[cursor.md_pos].is_ascii_uppercase() {
            cursor.md_pos += 1;
        }
    }
}

#[inline]
fn record_mismatch(
    arrays: &mut FeatureArrays,
    ctx: &ReadContext,
    cursor: &CigarCursor,
    has_seq: bool,
) {
    let normalized_pos = cursor.ref_pos % ctx.ref_length;
    arrays.mismatches[normalized_pos] += 1;
    if has_seq && cursor.query_pos < ctx.seq.len() {
        let base_idx = match ctx.seq[cursor.query_pos] {
            b'A' | b'a' => 0usize,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => 4,
        };
        if base_idx < 4 {
            arrays.mismatch_base_counts[normalized_pos][base_idx] += 1;
        }
    }
}
