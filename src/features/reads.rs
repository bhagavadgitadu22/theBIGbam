//! Per-read coverage, CIGAR, clipping, and termini updates.

use super::{FeatureArrays, ModuleFlags};

mod cigar;
use crate::cigar::{raw_boundary_event_length, raw_cigar_consumes_ref, raw_cigar_is_clipping};
use crate::circular::{
    decrement_circular, decrement_circular_long, decrement_range, increment_circular,
    increment_circular_long, increment_range,
};
use crate::types::SequencingType;
use cigar::process_cigar_walk;
use std::collections::HashMap;

/// Maximum number of unique sequence variants tracked per position.
/// 10 is enough to reliably capture the dominant biological variant
/// while bounding memory usage.
const MAX_SEQS_PER_POS: usize = 10;

/// Maximum number of bases to store from clipping sequences.
/// Keeps memory bounded while retaining enough for terminus identification.
const MAX_CLIP_SEQ_LEN: usize = 20;

/// Track a sequence variant at a given position, capping the number of
/// unique variants stored per position to [`MAX_SEQS_PER_POS`].
fn track_sequence(map: &mut HashMap<usize, HashMap<Vec<u8>, u32>>, pos: usize, seq: &[u8]) {
    let inner = map.entry(pos).or_default();
    if let Some(count) = inner.get_mut(seq) {
        *count += 1;
    } else if inner.len() < MAX_SEQS_PER_POS {
        inner.insert(seq.to_vec(), 1);
    }
}

// ============================================================================
// Core Processing — Helpers
// ============================================================================

/// Context for a single read, bundling all parameters needed by sub-functions.
pub struct ReadContext<'a> {
    pub raw_start: usize,
    pub raw_end: usize,
    /// raw_start % ref_length — safe array index for the start position
    pub start: usize,
    /// raw_end (not wrapped — used by increment_circular to detect wrapping)
    pub end: usize,
    pub ref_length: usize,
    pub query_length: i32,
    pub template_length: i32,
    pub is_read1: bool,
    pub is_proper_pair: bool,
    pub is_reverse: bool,
    pub is_secondary: bool,
    pub is_supplementary: bool,
    pub mate_unmapped: bool,
    pub mate_other_contig: bool,
    pub cigar_raw: &'a [(u32, u32)],
    pub md_tag: Option<&'a [u8]>,
    pub seq: &'a [u8],
    pub mapq: u8,
    pub seq_type: SequencingType,
    pub circular: bool,
    pub min_clipping_length: u32,
}

/// Increment an array over a range, handling circular/linear and long/short reads.
#[inline]
fn inc(arr: &mut [u64], ctx: &ReadContext, raw_s: usize, raw_e: usize, delta: u64) {
    if ctx.circular {
        if ctx.seq_type.is_long() {
            increment_circular_long(arr, raw_s, raw_e, delta);
        } else {
            increment_circular(arr, raw_s % ctx.ref_length, raw_e, delta);
        }
    } else {
        increment_range(arr, raw_s % ctx.ref_length, raw_e, delta);
    }
}

/// Saturating-subtract an array over a range, mirroring `inc()` dispatch.
/// Used to remove CIGAR 'N' (splice) spans from coverage-like arrays that
/// were populated by a flat range fill.
#[inline]
fn dec(arr: &mut [u64], ctx: &ReadContext, raw_s: usize, raw_e: usize, delta: u64) {
    if ctx.circular {
        if ctx.seq_type.is_long() {
            decrement_circular_long(arr, raw_s, raw_e, delta);
        } else {
            decrement_circular(arr, raw_s % ctx.ref_length, raw_e, delta);
        }
    } else {
        decrement_range(arr, raw_s % ctx.ref_length, raw_e, delta);
    }
}

/// Compute the last-aligned-position index (end - 1, wrapped for circular).
#[inline]
fn end_pos(end: usize, ref_length: usize, circular: bool) -> usize {
    if end > 0 {
        let pos = end - 1;
        if circular {
            pos % ref_length
        } else {
            pos
        }
    } else {
        0
    }
}

/// Track a left (start) clip sequence from the read, truncated to [`MAX_CLIP_SEQ_LEN`] bp.
#[inline]
fn track_left_clip(
    arrays: &mut FeatureArrays,
    pos: usize,
    seq: &[u8],
    cigar_raw: &[(u32, u32)],
    evt_len: u32,
) {
    if evt_len > 0 {
        if let Some(&(op, _)) = cigar_raw.first() {
            if op as u8 as char == 'S' && !seq.is_empty() {
                let clip_len = (evt_len as usize).min(MAX_CLIP_SEQ_LEN).min(seq.len());
                track_sequence(&mut arrays.start_clip_sequences, pos, &seq[..clip_len]);
            }
        }
    }
}

/// Track a right (end) clip sequence from the read, truncated to [`MAX_CLIP_SEQ_LEN`] bp.
#[inline]
fn track_right_clip(
    arrays: &mut FeatureArrays,
    pos: usize,
    seq: &[u8],
    cigar_raw: &[(u32, u32)],
    evt_len: u32,
) {
    if evt_len > 0 {
        if let Some(&(op, _)) = cigar_raw.last() {
            if op as u8 as char == 'S' && !seq.is_empty() {
                let clip_start = seq.len().saturating_sub(evt_len as usize);
                let clip_len = (evt_len as usize).min(MAX_CLIP_SEQ_LEN);
                let clip_end = (clip_start + clip_len).min(seq.len());
                track_sequence(
                    &mut arrays.end_clip_sequences,
                    pos,
                    &seq[clip_start..clip_end],
                );
            }
        }
    }
}

// ============================================================================
// Core Processing — Module Functions
// ============================================================================

/// Coverage module: count primary, secondary, and supplementary reads.
#[inline]
fn process_coverage(arrays: &mut FeatureArrays, ctx: &ReadContext) {
    if ctx.is_secondary {
        inc(
            &mut arrays.secondary_reads,
            ctx,
            ctx.raw_start,
            ctx.raw_end,
            1,
        );
    } else if ctx.is_supplementary {
        inc(
            &mut arrays.supplementary_reads,
            ctx,
            ctx.raw_start,
            ctx.raw_end,
            1,
        );
    } else {
        // Primary mappings: coverage, MAPQ, strand-specific
        inc(
            &mut arrays.primary_reads,
            ctx,
            ctx.raw_start,
            ctx.raw_end,
            1,
        );
        inc(
            &mut arrays.sum_mapq,
            ctx,
            ctx.raw_start,
            ctx.raw_end,
            ctx.mapq as u64,
        );
        if ctx.is_reverse {
            inc(
                &mut arrays.primary_reads_minus_only,
                ctx,
                ctx.raw_start,
                ctx.raw_end,
                1,
            );
        } else {
            inc(
                &mut arrays.primary_reads_plus_only,
                ctx,
                ctx.raw_start,
                ctx.raw_end,
                1,
            );
        }
    }

    // Correct for CIGAR 'N' (splice/skip) spans: the flat inc() above wrongly
    // counted intronic bases as covered. Subtract them, and for primary reads
    // populate the splices per-position counter.
    apply_n_corrections(arrays, ctx);
}

/// For each CIGAR 'N' op in the read, decrement the coverage-like arrays that
/// `process_coverage` just flat-filled across `raw_start..raw_end`, and (for
/// primary reads) bump `arrays.splices` across the full N span.
///
/// Fast-paths when the CIGAR has no N op → zero cost for prokaryotic data.
#[inline]
fn apply_n_corrections(arrays: &mut FeatureArrays, ctx: &ReadContext) {
    // Fast path: no splice op in this read's CIGAR
    if !ctx.cigar_raw.iter().any(|&(op, _)| op as u8 as char == 'N') {
        return;
    }

    let is_primary = !ctx.is_secondary && !ctx.is_supplementary;
    let ref_length = ctx.ref_length;

    let mut ref_pos = ctx.raw_start;
    for &(op, len) in ctx.cigar_raw {
        let c = op as u8 as char;
        let len_usize = len as usize;
        match c {
            'M' | '=' | 'X' | 'D' => ref_pos += len_usize,
            'N' => {
                let span_end = ref_pos + len_usize;

                subtract_splice_coverage(arrays, ctx, ref_pos, span_end);

                // Splice tracking: only for primary reads (same gating as deletions).
                if is_primary && !arrays.splices.is_empty() {
                    for j in 0..len_usize {
                        arrays.splices[(ref_pos + j) % ref_length] += 1;
                    }
                }

                ref_pos += len_usize;
            }
            _ => {} // I / S / H / P — don't consume reference
        }
    }
}

/// Decrement `coverage_reduced` across any CIGAR 'N' span that intersects the
/// given `[range_s, range_e)` sub-range. Called from `process_phagetermini`
/// right after each `inc()` on `coverage_reduced` so that splice gaps aren't
/// inflated in the phage-termini coverage track either.
#[inline]
fn dec_coverage_reduced_n_spans(
    arrays: &mut FeatureArrays,
    ctx: &ReadContext,
    range_s: usize,
    range_e: usize,
) {
    if !ctx.cigar_raw.iter().any(|&(op, _)| op as u8 as char == 'N') {
        return;
    }
    let mut ref_pos = ctx.raw_start;
    for &(op, len) in ctx.cigar_raw {
        let c = op as u8 as char;
        let len_usize = len as usize;
        match c {
            'M' | '=' | 'X' | 'D' => ref_pos += len_usize,
            'N' => {
                let s = ref_pos.max(range_s);
                let e = (ref_pos + len_usize).min(range_e);
                if s < e {
                    dec(&mut arrays.coverage_reduced, ctx, s, e, 1);
                }
                ref_pos += len_usize;
            }
            _ => {}
        }
    }
}

/// Long-reads module: track read length sum and count per position.
#[inline]
fn process_long_read_metrics(arrays: &mut FeatureArrays, ctx: &ReadContext) {
    let ql = ctx.query_length as u64;
    // Non-wrapping fast path avoids modulo in tight loop
    if ctx.raw_end <= ctx.ref_length {
        for p in ctx.raw_start..ctx.raw_end {
            arrays.sum_read_lengths[p] += ql;
            arrays.count_read_lengths[p] += 1;
        }
    } else {
        for pos in ctx.raw_start..ctx.raw_end {
            let p = pos % ctx.ref_length;
            arrays.sum_read_lengths[p] += ql;
            arrays.count_read_lengths[p] += 1;
        }
    }
}

/// Paired-reads module: insert sizes and mate orientation issues.
#[inline]
fn process_paired_read_metrics(arrays: &mut FeatureArrays, ctx: &ReadContext) {
    let track_insert = ctx.is_read1 && ctx.template_length > 0;
    let tl = ctx.template_length as u64;
    let non_inward = !ctx.is_proper_pair && !ctx.mate_unmapped && !ctx.mate_other_contig;

    // Non-wrapping fast path avoids modulo in tight loop
    if ctx.raw_end <= ctx.ref_length {
        for p in ctx.raw_start..ctx.raw_end {
            if track_insert {
                arrays.sum_insert_sizes[p] += tl;
                arrays.count_insert_sizes[p] += 1;
            }
            if non_inward {
                arrays.non_inward_pairs[p] += 1;
            }
            if ctx.mate_unmapped {
                arrays.mate_not_mapped[p] += 1;
            }
            if ctx.mate_other_contig {
                arrays.mate_on_another_contig[p] += 1;
            }
        }
    } else {
        for pos in ctx.raw_start..ctx.raw_end {
            let p = pos % ctx.ref_length;
            if track_insert {
                arrays.sum_insert_sizes[p] += tl;
                arrays.count_insert_sizes[p] += 1;
            }
            if non_inward {
                arrays.non_inward_pairs[p] += 1;
            }
            if ctx.mate_unmapped {
                arrays.mate_not_mapped[p] += 1;
            }
            if ctx.mate_other_contig {
                arrays.mate_on_another_contig[p] += 1;
            }
        }
    }
}

/// Clippings from CIGAR — shared by mapping_metrics and phagetermini.
#[inline]
fn process_clippings(arrays: &mut FeatureArrays, ctx: &ReadContext, flags: ModuleFlags) {
    if ctx.cigar_raw.is_empty() {
        return;
    }

    // Left clipping at first aligned position
    if let Some(&(op, len)) = ctx.cigar_raw.first() {
        if raw_cigar_is_clipping(op) {
            arrays.left_clipping_lengths[ctx.start].push(len);
            if flags.mapping_metrics && op as u8 as char == 'S' && !ctx.seq.is_empty() {
                let clip_len = (len as usize).min(MAX_CLIP_SEQ_LEN).min(ctx.seq.len());
                track_sequence(
                    &mut arrays.left_clip_sequences,
                    ctx.start,
                    &ctx.seq[..clip_len],
                );
            }
        }
    }

    // Right clipping at last aligned position
    if let Some(&(op, len)) = ctx.cigar_raw.last() {
        if raw_cigar_is_clipping(op) {
            let clip_pos = if ctx.end > 0 {
                let pos = ctx.end - 1;
                if ctx.circular {
                    pos % ctx.ref_length
                } else {
                    pos
                }
            } else {
                ctx.ref_length - 1
            };
            arrays.right_clipping_lengths[clip_pos].push(len);
            if flags.mapping_metrics && op as u8 as char == 'S' && !ctx.seq.is_empty() {
                let len_usize = len as usize;
                let clip_start = ctx.seq.len().saturating_sub(len_usize);
                let clip_len = len_usize.min(MAX_CLIP_SEQ_LEN);
                let clip_end = (clip_start + clip_len).min(ctx.seq.len());
                track_sequence(
                    &mut arrays.right_clip_sequences,
                    clip_pos,
                    &ctx.seq[clip_start..clip_end],
                );
            }
        }
    }
}

/// Phagetermini module: boundary events, coverage_reduced, clip sequences.
#[inline]
fn process_phagetermini(arrays: &mut FeatureArrays, ctx: &ReadContext) {
    let start_event = raw_boundary_event_length(
        ctx.cigar_raw,
        ctx.md_tag,
        !ctx.is_reverse,
        ctx.min_clipping_length,
    );
    let start_matches = start_event.is_some();

    if ctx.seq_type.is_long() {
        process_phagetermini_long(arrays, ctx, start_event, start_matches);
    } else {
        process_phagetermini_short(arrays, ctx, start_event, start_matches);
    }
}

/// Phagetermini for long reads: split read in half and check each terminus independently.
fn process_phagetermini_long(
    arrays: &mut FeatureArrays,
    ctx: &ReadContext,
    start_event: Option<u32>,
    start_matches: bool,
) {
    let end_event = raw_boundary_event_length(
        ctx.cigar_raw,
        ctx.md_tag,
        ctx.is_reverse,
        ctx.min_clipping_length,
    );
    let end_matches = end_event.is_some();
    long_termini_coverage(arrays, ctx, start_matches, end_matches);

    // Start position event
    if let Some(evt_len) = start_event {
        arrays.start_event_lengths[ctx.start].push(evt_len);
        if ctx.is_reverse {
            arrays.start_minus[ctx.start] += 1;
        } else {
            arrays.start_plus[ctx.start] += 1;
        }
        track_left_clip(arrays, ctx.start, ctx.seq, ctx.cigar_raw, evt_len);
    }

    // End position event
    if let Some(evt_len) = end_event {
        let epos = end_pos(ctx.end, ctx.ref_length, ctx.circular);
        arrays.end_event_lengths[epos].push(evt_len);
        if ctx.is_reverse {
            arrays.end_minus[epos] += 1;
        } else {
            arrays.end_plus[epos] += 1;
        }
        track_right_clip(arrays, epos, ctx.seq, ctx.cigar_raw, evt_len);
    }
}

/// Phagetermini for short reads: only check start, count both positions if valid.
fn process_phagetermini_short(
    arrays: &mut FeatureArrays,
    ctx: &ReadContext,
    start_event: Option<u32>,
    start_matches: bool,
) {
    if !start_matches {
        return;
    }

    arrays.clean_reads_count += 1;
    inc(
        &mut arrays.coverage_reduced,
        ctx,
        ctx.raw_start,
        ctx.raw_end,
        1,
    );
    dec_coverage_reduced_n_spans(arrays, ctx, ctx.raw_start, ctx.raw_end);

    let epos = end_pos(ctx.end, ctx.ref_length, ctx.circular);
    let start_evt_len = start_event.unwrap();

    // Start event
    arrays.start_event_lengths[ctx.start].push(start_evt_len);
    track_left_clip(arrays, ctx.start, ctx.seq, ctx.cigar_raw, start_evt_len);

    // End event
    let end_event = raw_boundary_event_length(
        ctx.cigar_raw,
        ctx.md_tag,
        ctx.is_reverse,
        ctx.min_clipping_length,
    );
    let end_evt_len = end_event.unwrap_or(0);
    arrays.end_event_lengths[epos].push(end_evt_len);
    track_right_clip(arrays, epos, ctx.seq, ctx.cigar_raw, end_evt_len);

    // Strand counts
    if ctx.is_reverse {
        arrays.start_minus[ctx.start] += 1;
        arrays.end_minus[epos] += 1;
    } else {
        arrays.start_plus[ctx.start] += 1;
        arrays.end_plus[epos] += 1;
    }
}

// ============================================================================
// Core Processing — Entry Point
// ============================================================================

/// Process a single read and update all feature arrays.
///
/// Dispatches to module-specific functions based on enabled flags.
/// Called once per read in the BAM file.
#[inline]
pub fn process_read(
    arrays: &mut FeatureArrays,
    ref_start: i64,
    ref_end: i64,
    query_length: i32,
    template_length: i32,
    is_read1: bool,
    is_proper_pair: bool,
    is_reverse: bool,
    is_secondary: bool,
    is_supplementary: bool,
    mate_unmapped: bool,
    mate_other_contig: bool,
    cigar_raw: &[(u32, u32)],
    md_tag: Option<&[u8]>,
    seq: &[u8],
    mapq: u8,
    seq_type: SequencingType,
    flags: ModuleFlags,
    circular: bool,
    min_clipping_length: u32,
) {
    let ref_length = arrays.ref_length();
    let raw_start = ref_start as usize;
    let raw_end = ref_end as usize;

    let ctx = ReadContext {
        raw_start,
        raw_end,
        start: raw_start % ref_length,
        end: raw_end,
        ref_length,
        query_length,
        template_length,
        is_read1,
        is_proper_pair,
        is_reverse,
        is_secondary,
        is_supplementary,
        mate_unmapped,
        mate_other_contig,
        cigar_raw,
        md_tag,
        seq,
        mapq,
        seq_type,
        circular,
        min_clipping_length,
    };

    process_read_modules(arrays, &ctx, flags);
}

#[inline]
fn process_read_modules(arrays: &mut FeatureArrays, ctx: &ReadContext, flags: ModuleFlags) {
    let is_primary = !ctx.is_secondary && !ctx.is_supplementary;

    if flags.coverage {
        process_coverage(arrays, ctx);
    }
    if flags.long_read_metrics && ctx.seq_type.is_long() && is_primary {
        process_long_read_metrics(arrays, ctx);
    }
    if flags.paired_read_metrics && ctx.seq_type.is_short_paired() && is_primary {
        process_paired_read_metrics(arrays, ctx);
    }
    if (flags.mapping_metrics || flags.phagetermini) && is_primary {
        process_clippings(arrays, ctx, flags);
    }
    if flags.mapping_metrics && is_primary {
        process_cigar_walk(arrays, ctx);
    }
    if flags.phagetermini && is_primary {
        process_phagetermini(arrays, ctx);
    }
}

#[inline]
fn subtract_splice_coverage(
    arrays: &mut FeatureArrays,
    ctx: &ReadContext,
    ref_pos: usize,
    span_end: usize,
) {
    // Decrement the same arrays that process_coverage's flat inc() populated
    if ctx.is_secondary {
        dec(&mut arrays.secondary_reads, ctx, ref_pos, span_end, 1);
    } else if ctx.is_supplementary {
        dec(&mut arrays.supplementary_reads, ctx, ref_pos, span_end, 1);
    } else {
        dec(&mut arrays.primary_reads, ctx, ref_pos, span_end, 1);
        dec(
            &mut arrays.sum_mapq,
            ctx,
            ref_pos,
            span_end,
            ctx.mapq as u64,
        );
        if ctx.is_reverse {
            dec(
                &mut arrays.primary_reads_minus_only,
                ctx,
                ref_pos,
                span_end,
                1,
            );
        } else {
            dec(
                &mut arrays.primary_reads_plus_only,
                ctx,
                ref_pos,
                span_end,
                1,
            );
        }
    }
}

#[inline]
fn long_termini_coverage(
    arrays: &mut FeatureArrays,
    ctx: &ReadContext,
    start_matches: bool,
    end_matches: bool,
) {
    let midpoint = (ctx.raw_start + ctx.raw_end) / 2;

    // Count clean termini for clipped_ratio
    if start_matches {
        arrays.clean_reads_count += 1;
    }
    if end_matches {
        arrays.clean_reads_count += 1;
    }

    // Coverage: split based on which termini match
    match (start_matches, end_matches) {
        (true, true) => {
            increment_reduced_coverage(arrays, ctx, ctx.raw_start, ctx.raw_end);
        }
        (true, false) => {
            increment_reduced_coverage(arrays, ctx, ctx.raw_start, midpoint);
        }
        (false, true) => {
            increment_reduced_coverage(arrays, ctx, midpoint, ctx.raw_end);
        }
        (false, false) => {}
    }
}

#[inline]
fn increment_reduced_coverage(
    arrays: &mut FeatureArrays,
    ctx: &ReadContext,
    start: usize,
    end: usize,
) {
    inc(&mut arrays.coverage_reduced, ctx, start, end, 1);
    dec_coverage_reduced_n_spans(arrays, ctx, start, end);
}
