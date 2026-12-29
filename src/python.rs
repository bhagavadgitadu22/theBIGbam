//! Python bindings and shared strict BLOB decoder adapters.
//! Binary validation lives in blob; Python receives ValueError for malformed payloads.

use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict};
use std::path::Path;

/// Process all BAM files in parallel with rayon and progress bar.
///
/// This is the main API for Python. It delegates input preparation and
/// sample execution to the Rust pipeline.
///
/// Args:
///     genbank_path: Path to the GenBank annotation file (empty string to skip)
///     bam_files: List of BAM file paths to process
///     output_db: Output database file path (.db)
///     modules: List of modules to compute: "Coverage", "Misalignment", "RNA", "Long-reads", "Paired-reads", "Phage termini"
///     threads: Number of threads to use
///     min_aligned_fraction: Minimum alignment-length coverage fraction for contig inclusion (default 50.0)
///     min_coverage_depth: Minimum mean coverage depth for contig inclusion (default 0.0 = disabled)
///     bar_ratio: Minimum coverage-relative signal percentage (default 10.0)
///     create_indexes: Whether to create database indexes (default True)
///     assembly_path: Path to assembly FASTA file for autoblast (default "")
///
/// Returns:
///     dict with keys:
///         - "samples_processed": int
///         - "samples_failed": int
///         - "total_time": float (seconds)
#[pyfunction]
#[pyo3(signature = (genbank_path, bam_files, output_db, modules, threads, sequencing_type=None, min_aligned_fraction=50.0, min_coverage_depth=0.0, bar_ratio=10.0, create_indexes=true, assembly_path="", extend_db="", min_occurrences=2, enable_timing=false, view="contig", mag_manifest=vec![], variation_percentage=0.0, blast="none", command_line="", drop_empty_references=false, drop_empty_samples=false))]
fn process_all_samples<'py>(
    py: Python<'py>,
    genbank_path: &str,
    bam_files: Vec<String>,
    output_db: &str,
    modules: Vec<String>,
    threads: usize,
    sequencing_type: Option<&str>,
    min_aligned_fraction: f64,
    min_coverage_depth: f64,
    bar_ratio: f64,
    create_indexes: bool,
    assembly_path: &str,
    extend_db: &str,
    min_occurrences: u32,
    enable_timing: bool,
    view: &str,
    mag_manifest: Vec<(String, String, String)>,
    variation_percentage: f64,
    blast: &str,
    command_line: &str,
    drop_empty_references: bool,
    drop_empty_samples: bool,
) -> PyResult<Bound<'py, PyDict>> {
    use crate::gc_content::GCParams;
    use crate::processing::{run_all_samples, MagInput, ProcessConfig, ViewMode};
    use crate::processing_phage_packaging::PhageTerminiConfig;
    use std::path::PathBuf;

    // Parse sequencing type: Some(type) if user provided valid value, None for per-sample auto-detection
    let seq_type = sequencing_type.and_then(|s| ProcessConfig::parse_sequencing_type(s));

    let view_mode = ViewMode::from_str(view);
    let mag_manifest: Vec<MagInput> = mag_manifest
        .into_iter()
        .map(|(name, gb, asm)| MagInput {
            name,
            gb_path: if gb.is_empty() {
                None
            } else {
                Some(PathBuf::from(gb))
            },
            asm_path: if asm.is_empty() {
                None
            } else {
                Some(PathBuf::from(asm))
            },
        })
        .collect();

    if view_mode == ViewMode::Mag && mag_manifest.is_empty() && extend_db.is_empty() {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "view='mag' requires a non-empty mag_manifest",
        ));
    }

    let config = ProcessConfig {
        threads,
        min_aligned_fraction,
        min_coverage_depth,
        bar_ratio,
        sequencing_type: seq_type,
        phagetermini_config: PhageTerminiConfig::default(),
        gc_params: GCParams::default(),
        variation_percentage,
        min_occurrences,
        enable_timing,
        view_mode,
        mag_manifest,
        contig_drops_counter: std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0)),
        blast: crate::processing::BlastMode::parse(blast)
            .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))?,
        sample_name: String::new(),
        primary_reads_seen: std::sync::Arc::new(std::sync::atomic::AtomicU64::new(0)),
        terminal_repeats: None,
        drop_empty: crate::types::DropEmpty {
            references: drop_empty_references,
            samples: drop_empty_samples,
        },
    };

    // Convert string paths to PathBuf
    let bam_paths: Vec<PathBuf> = bam_files.iter().map(|s| PathBuf::from(s)).collect();

    // Release the GIL and call the shared processing function
    let command_line = command_line.to_string();
    let process_result = py.allow_threads(|| {
        run_all_samples(
            Path::new(genbank_path),
            Path::new(assembly_path),
            &bam_paths,
            Path::new(output_db),
            &modules,
            &config,
            create_indexes,
            Path::new(extend_db),
            &command_line,
        )
        .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(format!("{e:#}")))
    })?;

    let result = PyDict::new(py);
    result.set_item("samples_processed", process_result.samples_processed)?;
    result.set_item("samples_failed", process_result.samples_failed)?;
    result.set_item("samples_no_coverage", process_result.samples_no_coverage)?;
    result.set_item("total_time", process_result.total_time_secs)?;
    result.set_item("processing_time", process_result.processing_time_secs)?;
    result.set_item("writing_time", process_result.writing_time_secs)?;
    Ok(result)
}

// ========================================================================
// Shared strict binary decoders. Errors cross the API boundary as ValueError.
// ============================================================================

fn decoding_error(error: anyhow::Error) -> pyo3::PyErr {
    pyo3::exceptions::PyValueError::new_err(format!("Invalid BLOB payload: {error:#}"))
}

/// Decode a dense zstd frame, optionally enforcing its exact logical value count.
#[pyfunction]
#[pyo3(signature = (compressed, expected_count=None))]
fn decode_dense_chunk(compressed: &[u8], expected_count: Option<usize>) -> PyResult<Vec<i32>> {
    crate::blob::decode_dense_chunk(compressed, expected_count).map_err(decoding_error)
}

/// Decode and validate an entire sparse frame, including metadata.
#[pyfunction]
#[pyo3(signature = (raw_bytes, chunk_index=None, contig_length=None))]
fn decode_sparse_chunk(
    raw_bytes: &[u8],
    chunk_index: Option<u32>,
    contig_length: Option<u32>,
) -> PyResult<(Vec<u32>, Vec<i32>)> {
    let chunk = crate::blob::decode_sparse_chunk(raw_bytes, chunk_index, contig_length)
        .map_err(decoding_error)?;
    Ok((chunk.positions, chunk.values))
}

/// Return validated metadata bytes too, avoiding a second decompression in NumPy.
#[pyfunction]
fn decode_sparse_chunk_with_metadata<'py>(
    py: Python<'py>,
    raw_bytes: &[u8],
) -> PyResult<(Vec<u32>, Vec<i32>, u8, Option<Bound<'py, PyBytes>>)> {
    let chunk = crate::blob::decode_sparse_chunk(raw_bytes, None, None).map_err(decoding_error)?;
    let flags = chunk.flags.to_byte();
    let metadata = chunk
        .metadata_bytes
        .as_ref()
        .map(|bytes| PyBytes::new(py, bytes));
    Ok((chunk.positions, chunk.values, flags, metadata))
}

/// Decode strict u32 varints, zigzag and optional checked signed delta accumulation.
#[pyfunction]
#[pyo3(signature = (data, count=None, delta=false))]
fn decode_integer_payload(data: &[u8], count: Option<usize>, delta: bool) -> PyResult<Vec<i32>> {
    crate::blob::decode_integer_payload(data, count, delta).map_err(decoding_error)
}

/// Decompress a bounded BLOB frame using the same rules as chunk decoding.
#[pyfunction]
fn decompress_blob<'py>(py: Python<'py>, data: &[u8]) -> PyResult<Bound<'py, PyBytes>> {
    let bytes = crate::blob::decompress_frame(data).map_err(decoding_error)?;
    Ok(PyBytes::new(py, &bytes))
}

#[pyfunction]
#[pyo3(signature = (db, output, mag, view, column, diagnose=false))]
fn export_matrix(
    py: Python<'_>,
    db: &str,
    output: &str,
    mag: bool,
    view: &str,
    column: &str,
    diagnose: bool,
) -> PyResult<(usize, usize)> {
    py.allow_threads(|| crate::export::standard(db, output, mag, view, column, diagnose))
        .map_err(|err| pyo3::exceptions::PyValueError::new_err(format!("{err:#}")))
}

#[pyfunction]
#[pyo3(signature = (db, output, samples, mag, metric, min_af, min_depth, seed, scales, replicates, diagnose=false))]
fn rarefy_export(
    py: Python<'_>,
    db: &str,
    output: &str,
    samples: Vec<crate::rarefaction::Sample>,
    mag: bool,
    metric: &str,
    min_af: f64,
    min_depth: f64,
    seed: u64,
    scales: (f64, f64),
    replicates: u32,
    diagnose: bool,
) -> PyResult<usize> {
    let export = crate::rarefaction::Export {
        db,
        mag,
        metric,
        min_af,
        min_depth,
        seed,
        scales,
        replicates,
        diagnose,
    };
    py.allow_threads(|| export.run(samples, output))
        .map_err(|err| pyo3::exceptions::PyValueError::new_err(format!("{err:#}")))
}

type HitTrack<'py> = (i16, Bound<'py, PyBytes>, Vec<(usize, Bound<'py, PyBytes>)>);

#[pyfunction]
fn encode_query_hits(
    py: Python<'_>,
    length: i32,
    hits: Vec<(i64, i32, i32, i32)>,
) -> PyResult<Vec<HitTrack<'_>>> {
    let tracks =
        py.allow_threads(|| crate::database::writer::mags::hits::encode_query_hits(length, hits))?;
    Ok(tracks
        .into_iter()
        .map(|(id, blob)| {
            let chunks = blob
                .chunks
                .iter()
                .enumerate()
                .filter(|(_, chunk)| blob.should_store_chunk(chunk))
                .map(|(index, chunk)| (index, PyBytes::new(py, chunk)))
                .collect();
            (id, PyBytes::new(py, &blob.zoom), chunks)
        })
        .collect())
}

/// theBIGbam Rust bindings for Python.
#[pymodule]
fn thebigbam_rs(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(process_all_samples, m)?)?;
    m.add_function(wrap_pyfunction!(crate::cds::cds_mapping_stats, m)?)?;
    m.add_function(wrap_pyfunction!(crate::cds::cds_gc_means, m)?)?;
    m.add_function(wrap_pyfunction!(encode_query_hits, m)?)?;
    m.add_function(wrap_pyfunction!(export_matrix, m)?)?;
    m.add_function(wrap_pyfunction!(rarefy_export, m)?)?;
    m.add_function(wrap_pyfunction!(decode_dense_chunk, m)?)?;
    m.add_function(wrap_pyfunction!(decode_sparse_chunk, m)?)?;
    m.add_function(wrap_pyfunction!(decode_sparse_chunk_with_metadata, m)?)?;
    m.add_function(wrap_pyfunction!(decode_integer_payload, m)?)?;
    m.add_function(wrap_pyfunction!(decompress_blob, m)?)?;
    m.add("__doc__", "theBIGbam Rust bindings - fast BAM processing")?;
    Ok(())
}
