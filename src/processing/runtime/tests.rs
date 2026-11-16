use super::super::{config::test_config, BlastMode};
use super::*;

fn contig(name: &str) -> ContigInfo {
    ContigInfo {
        name: name.into(),
        aliases: vec![],
        length: 3,
        sequence: Some(b"ATG".to_vec()),
    }
}

fn writer(path: &Path) -> DbWriter {
    DbWriter::create(path, &[contig("known")], &[], &[], true, false).unwrap()
}

#[test]
fn disabled_termini_preserves_spool_and_shared_runtime_counters() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("runtime.db");
    let writer = writer(&path);
    let config = test_config();
    let mut spool = Some(SequenceStore::new(directory.path()).unwrap());
    let runtime = prepare_runtime(
        &config,
        ModuleFlags::from_modules(&[]),
        &[],
        &writer,
        &mut spool,
        &path,
        &[],
    )
    .unwrap();
    assert!(spool.is_some());
    assert!(runtime.terminal_repeats.is_none());
    assert!(Arc::ptr_eq(
        &runtime.primary_reads_seen,
        &config.primary_reads_seen
    ));
    let mode: String = writer
        .lock_conn()
        .unwrap()
        .query_row(
            "SELECT Value FROM Database_metadata WHERE Key='Blast_mode'",
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert_eq!(mode, "none");
}

#[test]
fn missing_terminal_reference_releases_spool_before_error_and_leaves_blast_mode_unchanged() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("runtime.db");
    let writer = writer(&path);
    writer.write_blast_mode("all").unwrap();
    let mut spool = Some(SequenceStore::new(directory.path()).unwrap());
    let flags = ModuleFlags::from_modules(&["Phage termini".into()]);
    let error = prepare_runtime(
        &test_config(),
        flags,
        &[contig("unknown")],
        &writer,
        &mut spool,
        &path,
        &[],
    )
    .err()
    .unwrap();
    assert_eq!(error.to_string(), "Missing database ID for 'unknown'");
    assert!(spool.is_none());
    let mode: String = writer
        .lock_conn()
        .unwrap()
        .query_row(
            "SELECT Value FROM Database_metadata WHERE Key='Blast_mode'",
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert_eq!(mode, "all");
}

#[test]
fn terminal_setup_uses_database_connection_and_retains_existing_search_when_disabled() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("runtime.db");
    let writer = writer(&path);
    let config = test_config();
    let mut spool = Some(SequenceStore::new(directory.path()).unwrap());
    let flags = ModuleFlags::from_modules(&["Phage termini".into()]);
    let mut runtime = prepare_runtime(
        &config,
        flags,
        &[contig("known")],
        &writer,
        &mut spool,
        &path,
        &[],
    )
    .unwrap();
    assert!(spool.is_none());
    assert!(config.terminal_repeats.is_none());
    let search = Arc::clone(runtime.terminal_repeats.as_ref().unwrap());
    runtime.blast = BlastMode::Termini;
    let next = prepare_runtime(
        &runtime,
        ModuleFlags::from_modules(&[]),
        &[],
        &writer,
        &mut spool,
        &path,
        &[],
    )
    .unwrap();
    assert!(Arc::ptr_eq(
        next.terminal_repeats.as_ref().unwrap(),
        &search
    ));
    drop(writer);
    search.check_error().unwrap();
}
