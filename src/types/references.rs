//! Reference evidence and contig membership contracts shared across layers.

use std::collections::HashMap;

/// Repeats data from BLAST self-alignment.
/// Represents a repeated region within a contig.
#[derive(Clone, Debug)]
pub struct RepeatsData {
    pub contig_name: String,
    /// Start position of the first copy (query start)
    pub position1: i32,
    /// End position of the first copy (query end)
    pub position2: i32,
    /// Start position of the second copy (subject start) - can be > position2prime if inverted
    pub position1prime: i32,
    /// End position of the second copy (subject end)
    pub position2prime: i32,
    /// Percentage identity
    pub pident: f64,
    /// True if direct repeat (same orientation), false if inverted repeat
    pub is_direct: bool,
}

/// Contig→MAG membership mapping, built once per run from mag_contig_map + DB IDs.
/// Maps contig_name → (mag_name, mag_id, offset_in_mag, mag_length).
pub type MagMemberLookup = HashMap<String, (String, i64, u32, u32)>;
