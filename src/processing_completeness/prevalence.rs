//! Per-position prevalence and adjacent clipping contributions.

use super::statistics::compute_median;
use crate::compress::Run;

#[derive(Default)]
pub(super) struct PrevalenceCounts {
    pub(super) mis_mm: i64,
    pub(super) mis_del: i64,
    pub(super) mis_ins: i64,
    pub(super) mis_clip: i64,
    pub(super) collapse_bp: i64,
    pub(super) expansion_bp: i64,
    pub(super) micro_mm: i64,
    pub(super) micro_del: i64,
    pub(super) micro_ins: i64,
    pub(super) micro_clip: i64,
    pub(super) micro_ref_bp: i64,
    pub(super) micro_reads_bp: i64,
}

pub(super) fn compute(
    left_clipping_lengths: &[Vec<u32>],
    right_clipping_lengths: &[Vec<u32>],
    insertion_lengths: &[Vec<u32>],
    deletion_lengths: &[Vec<u32>],
    primary_reads: &[u64],
    mismatches: &[u64],
    deletions: &[u64],
    contig_length: usize,
    left_clip_runs: &[Run],
    right_clip_runs: &[Run],
) -> PrevalenceCounts {
    let mut counts = PrevalenceCounts::default();

    // === Core loop: iterate all positions once ===
    for pos in 0..contig_length {
        let cov = primary_reads.get(pos).copied().unwrap_or(0) as f64;
        if cov == 0.0 {
            continue;
        }

        let evidence = position_evidence(
            left_clipping_lengths,
            right_clipping_lengths,
            insertion_lengths,
            deletion_lengths,
            mismatches,
            deletions,
            pos,
            cov,
        );
        accumulate_position(&mut counts, evidence);
    }

    // === Expansion_bp paired clips: Σ(distance) for pairs where both have prevalence ≥50% ===

    let all_clips = paired_clips(right_clip_runs, left_clip_runs, primary_reads);
    counts.expansion_bp += paired_clip_distance(&all_clips, 0.5);
    counts.micro_ref_bp += paired_clip_distance(&all_clips, 0.1);

    counts
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum ClipType {
    Right,
    Left,
}

fn paired_clip_distance(clips: &[(i32, ClipType, f64)], threshold: f64) -> i64 {
    let mut total = 0;
    for index in 0..clips.len().saturating_sub(1) {
        let (pos_right, type_right, prev_right) = clips[index];
        let (pos_left, type_left, prev_left) = clips[index + 1];
        if type_right == ClipType::Right
            && type_left == ClipType::Left
            && prev_right >= threshold
            && prev_left >= threshold
        {
            let distance = pos_left - pos_right;
            if distance > 0 {
                total += distance as i64;
            }
        }
    }
    total
}

struct PositionEvidence {
    mm_prev: f64,
    del_prev: f64,
    del_median: i64,
    ins_prev: f64,
    ins_median: i64,
    clip_prev: f64,
    clip_median: i64,
}

#[inline]
fn position_evidence(
    left_clipping_lengths: &[Vec<u32>],
    right_clipping_lengths: &[Vec<u32>],
    insertion_lengths: &[Vec<u32>],
    deletion_lengths: &[Vec<u32>],
    mismatches: &[u64],
    deletions: &[u64],
    pos: usize,
    cov: f64,
) -> PositionEvidence {
    // Mismatch prevalence
    let mm_count = mismatches.get(pos).copied().unwrap_or(0) as f64;
    let mm_prev = mm_count / cov;

    // Deletion prevalence
    let del_count = deletions.get(pos).copied().unwrap_or(0) as f64;
    let del_prev = del_count / cov;
    let del_median = if pos < deletion_lengths.len() {
        compute_median(&deletion_lengths[pos])
    } else {
        0
    };

    // Insertion prevalence
    let ins_count = if pos < insertion_lengths.len() {
        insertion_lengths[pos].len() as f64
    } else {
        0.0
    };
    let ins_prev = ins_count / cov;
    let ins_median = if pos < insertion_lengths.len() {
        compute_median(&insertion_lengths[pos])
    } else {
        0
    };

    // Clipping prevalence (left + right combined)
    let lclip = if pos < left_clipping_lengths.len() {
        left_clipping_lengths[pos].len() as f64
    } else {
        0.0
    };
    let rclip = if pos < right_clipping_lengths.len() {
        right_clipping_lengths[pos].len() as f64
    } else {
        0.0
    };
    let clip_count = lclip + rclip;
    let clip_prev = clip_count / cov;

    // Combined median for clips
    let clip_median = combined_clip_median(
        left_clipping_lengths,
        right_clipping_lengths,
        pos,
        lclip + rclip,
    );

    PositionEvidence {
        mm_prev,
        del_prev,
        del_median,
        ins_prev,
        ins_median,
        clip_prev,
        clip_median,
    }
}

fn paired_clips(
    right_clip_runs: &[Run],
    left_clip_runs: &[Run],
    primary_reads: &[u64],
) -> Vec<(i32, ClipType, f64)> {
    let mut all_clips: Vec<(i32, ClipType, f64)> = Vec::new();

    for run in right_clip_runs {
        let pos = (run.start_pos - 1) as usize;
        let count = run.value as f64;
        let coverage = primary_reads.get(pos).copied().unwrap_or(0) as f64;
        let prevalence = if coverage > 0.0 {
            count / coverage
        } else {
            0.0
        };
        all_clips.push((run.start_pos, ClipType::Right, prevalence));
    }

    for run in left_clip_runs {
        let pos = (run.start_pos - 1) as usize;
        let count = run.value as f64;
        let coverage = primary_reads.get(pos).copied().unwrap_or(0) as f64;
        let prevalence = if coverage > 0.0 {
            count / coverage
        } else {
            0.0
        };
        all_clips.push((run.start_pos, ClipType::Left, prevalence));
    }

    all_clips.sort_by_key(|(pos, _, _)| *pos);

    all_clips
}

#[inline]
fn accumulate_position(counts: &mut PrevalenceCounts, evidence: PositionEvidence) {
    let PositionEvidence {
        mm_prev,
        del_prev,
        del_median,
        ins_prev,
        ins_median,
        clip_prev,
        clip_median,
    } = evidence;
    // === Misassembly (≥50%) ===
    if mm_prev >= 0.5 {
        counts.mis_mm += 1;
        counts.collapse_bp += 1; // mismatch = 1bp
        counts.expansion_bp += 1;
    }
    if del_prev >= 0.5 {
        counts.mis_del += 1;
        counts.expansion_bp += del_median;
    }
    if ins_prev >= 0.5 {
        counts.mis_ins += 1;
        counts.collapse_bp += ins_median;
    }
    if clip_prev >= 0.5 {
        counts.mis_clip += 1;
        counts.collapse_bp += clip_median;
    }

    // === Microdiversity (≥10%) ===
    if mm_prev >= 0.1 {
        counts.micro_mm += 1;
        counts.micro_reads_bp += 1; // mismatch = 1bp in reads
        counts.micro_ref_bp += 1; // mismatch = 1bp in reference
    }
    if del_prev >= 0.1 {
        counts.micro_del += 1;
        counts.micro_ref_bp += del_median;
    }
    if ins_prev >= 0.1 {
        counts.micro_ins += 1;
        counts.micro_reads_bp += ins_median;
    }
    if clip_prev >= 0.1 {
        counts.micro_clip += 1;
        counts.micro_reads_bp += clip_median;
    }
}

#[inline]
fn combined_clip_median(
    left_clipping_lengths: &[Vec<u32>],
    right_clipping_lengths: &[Vec<u32>],
    pos: usize,
    count: f64,
) -> i64 {
    if count > 0.0 {
        let mut combined: Vec<u32> = Vec::new();
        if pos < left_clipping_lengths.len() {
            combined.extend_from_slice(&left_clipping_lengths[pos]);
        }
        if pos < right_clipping_lengths.len() {
            combined.extend_from_slice(&right_clipping_lengths[pos]);
        }
        compute_median(&combined)
    } else {
        0
    }
}
