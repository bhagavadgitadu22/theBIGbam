use super::super::{config::test_config, SampleTimings};
use super::*;
use crate::features::CdsIndex;
use crate::types::SequencingType;
use std::sync::mpsc::{sync_channel, Receiver};

fn sample() -> SampleProcessResult {
    SampleProcessResult {
        sample_name: "one".into(),
        seq_type: SequencingType::ShortSingle,
        total_reads: 10,
        mapped_reads: 6,
        bai_mapped_reads: 7,
        is_circular: true,
        feature_blobs: vec![],
        presences: vec![],
        packaging: vec![],
        misassembly: vec![],
        microdiversity: vec![],
        side_misassembly: vec![],
        topology: vec![],
        mag_results: vec![],
        timings: Some(SampleTimings {
            sample_name: "one".into(),
            ..Default::default()
        }),
    }
}

fn with_worker(action: impl FnOnce(SampleWorkers<'_>, Receiver<SampleResult>)) {
    let config = test_config();
    let circularity = HashMap::new();
    let contigs = HashMap::<&str, usize>::new();
    let cds = HashMap::<i64, CdsIndex>::new();
    let (tx, rx) = sync_channel(1);
    let progress = ProgressBar::hidden();
    let completed = AtomicUsize::new(0);
    let failed = AtomicUsize::new(0);
    let worker = SampleWorkers {
        flags: ModuleFlags::from_modules(&[]),
        config: &config,
        circularity_map: &circularity,
        repeats: &[],
        contig_by_name: &contigs,
        cds_indexes: &cds,
        mag_member_lookup: None,
        fatal: &FatalSample::default(),
        tx: &tx,
        process_pb: &progress,
        is_tty: true,
        completed_count: &completed,
        failed_count: &failed,
    };
    action(worker, rx);
}

#[test]
fn producer_preserves_metadata_and_counts_processing_errors_separately() {
    with_worker(|worker, rx| {
        worker.complete_success(sample(), Instant::now());
        let packet = rx.recv().unwrap();
        assert_eq!(
            (
                packet.total_reads,
                packet.mapped_reads,
                packet.bai_mapped_reads
            ),
            (10, 6, 7)
        );
        assert_eq!(packet.sample_name, "one");
        assert!(packet.is_circular && packet.timings.is_some());
        assert_eq!(worker.completed_count.load(Ordering::SeqCst), 1);
        assert_eq!(worker.failed_count.load(Ordering::SeqCst), 0);
        worker.complete_failure(
            anyhow::anyhow!("fixture"),
            Path::new("bad.bam"),
            Instant::now(),
        );
        assert_eq!(worker.completed_count.load(Ordering::SeqCst), 2);
        assert_eq!(worker.failed_count.load(Ordering::SeqCst), 1);
        assert_eq!(worker.process_pb.position(), 2);
    });
}

#[test]
fn receiver_disconnection_counts_delivery_failure_after_processing_progress() {
    with_worker(|worker, rx| {
        drop(rx);
        worker.complete_success(sample(), Instant::now());
        assert_eq!(worker.completed_count.load(Ordering::SeqCst), 1);
        assert_eq!(worker.failed_count.load(Ordering::SeqCst), 1);
        assert_eq!(worker.process_pb.position(), 1);
    });
}

#[test]
fn producer_oom_stops_new_work_and_preserves_first_error() {
    with_worker(|worker, _| {
        for name in ["first_with_MD.bam", "second.bam"] {
            worker.complete_failure(
                anyhow::anyhow!("Out of Memory Error: failed to pin block of size 256 KiB")
                    .context("Loading CDS block"),
                Path::new(name),
                Instant::now(),
            );
        }
        worker.run(&[PathBuf::from("never.bam")]);
        let (name, cause) = worker.fatal.get().unwrap();
        assert_eq!(name, "first");
        assert!(cause.contains("Loading CDS block"));
        assert_eq!(worker.completed_count.load(Ordering::SeqCst), 0);
        assert_eq!(worker.failed_count.load(Ordering::SeqCst), 0);
    });
}
