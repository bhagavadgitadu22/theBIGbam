//! Finalization of annotation-only runs without sample processing.

use super::ProcessResult;
use crate::db::{DbWriter, FinalizeTimings};
use anyhow::Result;
use std::fs;
use std::time::Instant;

pub(super) fn finish_annotations(
    db_writer: DbWriter,
    contig_count: usize,
    annotation_count: usize,
    create_indexes: bool,
    enable_timing: bool,
    timing_file: &mut Option<fs::File>,
) -> Result<ProcessResult> {
    eprintln!();
    eprintln!("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
    eprintln!("### No BAM files provided - skipping sample processing");
    eprintln!();
    eprintln!(
        "Database populated with {} contigs and {} annotations",
        contig_count, annotation_count
    );

    let index_secs = if create_indexes {
        db_writer.create_serve_indexes()?
    } else {
        0.0
    };

    let t_finalize = if enable_timing {
        Some(std::time::Instant::now())
    } else {
        None
    };
    let ft = db_writer.finalize()?;
    if let Some(t) = t_finalize {
        log_annotation_finalization(timing_file, index_secs, t, &ft);
    }

    Ok(ProcessResult {
        samples_processed: 0,
        samples_failed: 0,
        samples_no_coverage: 0,
        total_time_secs: 0.0,
        processing_time_secs: 0.0,
        writing_time_secs: 0.0,
    })
}

fn log_annotation_finalization(
    timing_file: &mut Option<fs::File>,
    index_secs: f64,
    t: Instant,
    ft: &FinalizeTimings,
) {
    if let Some(ref mut f) = timing_file {
        use std::io::Write;
        let _ = writeln!(f);
        let _ = writeln!(f, "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━");
        let _ = writeln!(f, "### Post-sample phases");
        let _ = writeln!(f);
        let _ = writeln!(f, "  Build indexes        : {:>10.3} s", index_secs);
        let _ = writeln!(
            f,
            "  DB finalize          : {:>10.3} s",
            t.elapsed().as_secs_f64()
        );
        let _ = writeln!(
            f,
            "    create_views       : {:>10.3} s",
            ft.create_views_secs
        );
        let _ = writeln!(
            f,
            "    cleanup_vars       : {:>10.3} s",
            ft.cleanup_vars_secs
        );
        let _ = writeln!(f, "    drop_empty_tables  : {:>10.3} s", ft.drop_empty_secs);
        let _ = writeln!(
            f,
            "    update_counts      : {:>10.3} s",
            ft.update_counts_secs
        );
        let _ = writeln!(f, "    CHECKPOINT         : {:>10.3} s", ft.checkpoint_secs);
        let _ = f.flush();
    }
}

#[cfg(test)]
mod tests;
