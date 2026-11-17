//! DuckDB setup, reference insertion, writers, and calculation diagnostics.
//!
//! `configuration` owns memory budgets and bulk-write settings; `schema` owns
//! table definitions and variable metadata; `views` owns presentation views and
//! cleanup. `annotations` and `contigs` own reference insertion. `reporting` owns
//! timings and size reports. `metrics` and `packaging` append sample/MAG metrics
//! and phage mechanism/terminus rows. `writer` owns private state and coordinates
//! domain implementations. `crate::db` preserves the public API through exports.

pub(crate) mod annotations;
pub(crate) mod configuration;
pub(crate) mod contigs;
pub(crate) mod metrics;
pub(crate) mod packaging;
pub(crate) mod reporting;
pub(crate) mod schema;
pub(crate) mod views;

pub(crate) mod writer;

pub(crate) mod mag_lookup;
