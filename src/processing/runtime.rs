//! Per-run sample configuration and database-backed terminal-repeat search setup.

use super::ProcessConfig;
use crate::reference_sequences::SequenceStore;
use crate::db::DbWriter;
use crate::features::ModuleFlags;
use crate::terminal_repeats::TerminalRepeatSearch;
use crate::types::ContigInfo;
use anyhow::{Context, Result};
use std::path::Path;
use std::sync::Arc;

pub(super) fn prepare_runtime(
    config: &ProcessConfig,
    flags: ModuleFlags,
    contigs: &[ContigInfo],
    db_writer: &DbWriter,
    sequence_store: &mut Option<SequenceStore>,
    output_db: &Path,
    general_assessed_ids: &[i64],
) -> Result<ProcessConfig> {
    let mut runtime_config = config.clone();
    if flags.phagetermini {
        drop(sequence_store.take());
        runtime_config.terminal_repeats = Some(build_terminal_search(
            contigs, db_writer, output_db, config,
        )?);
        eprintln!("Phage termini: BLAST mode {}", config.blast.as_str());
    }
    db_writer.write_blast_mode(config.blast.as_str())?;
    if let Some(search) = &runtime_config.terminal_repeats {
        search.configure_mode(config.blast, db_writer)?;
        if config.blast.reference_search() && !general_assessed_ids.is_empty() {
            search.mark_general_assessed(general_assessed_ids);
        }
    }
    Ok(runtime_config)
}

fn build_terminal_search(
    contigs: &[ContigInfo],
    db_writer: &DbWriter,
    output_db: &Path,
    config: &ProcessConfig,
) -> Result<Arc<TerminalRepeatSearch>> {
    let ids = contigs
        .iter()
        .map(|c| {
            db_writer
                .get_contig_id(&c.name)
                .with_context(|| format!("Missing database ID for '{}'", c.name))
        })
        .collect::<Result<Vec<_>>>()?;
    let directory = output_db
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let store = SequenceStore::from_connection(
        directory,
        db_writer.lock_conn()?.try_clone()?,
        ids.clone(),
    )?;
    Ok(Arc::new(
        crate::terminal_repeats::TerminalRepeatSearch::new(store, ids, config.phagetermini_config),
    ))
}

#[cfg(test)]
mod tests;
