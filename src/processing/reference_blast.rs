//! Reference BLAST search scopes. Execution/parsing contracts stay scope-specific.

mod contig;
mod mag;
mod local_hit;
mod global;

pub(super) use contig::run_autoblast;
pub(super) use mag::run_mag_interblast;
pub(super) use global::run_global;
