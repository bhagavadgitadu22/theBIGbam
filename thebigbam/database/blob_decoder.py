"""
Decode compressed BLOB feature data from Feature_blob table.

Binary format: Header (32 bytes) + BaseResolution + ZoomLevels + SparseMetadata?

This module mirrors the Rust blob encoder (src/blob.rs) and provides
numpy-based decoding for use in Bokeh visualization and CSV export.
"""

import struct

import numpy as np
from thebigbam_rs import decode_dense_chunk, decode_sparse_chunk

# ============================================================================
# Binary format magic bytes (fixed protocol constants)
# ============================================================================

MAGIC = b"TBB\x01"
ZOOM_MAGIC = b"TBZ\x01"

# ============================================================================
# Module-level caches — loaded lazily from the database on first access.
# Column_scales: per-feature BLOB scales and sparse metadata scales.
# Codon_table: codon/amino-acid lookup arrays for BLOB decoding.
# Variable: which features live in Contig_blob vs Feature_blob.
# Structural constants (chunk size, zoom bins, GC windows) live in Database_metadata.
# ============================================================================

_scales_cache = None
_codon_cache = None
_contig_features_cache = None

def init_scales(conn):
    """Load all caches from the database. Call once per DB session."""
    global _scales_cache, _codon_cache, _contig_features_cache
    if _scales_cache is not None:
        return
    rows = conn.execute("SELECT Feature_name, Column_name, Scale FROM Column_scales").fetchall()
    _scales_cache = {(r[0], r[1]): int(r[2]) for r in rows}

    rows = conn.execute(
        "SELECT Codon, AminoAcid, AminoAcid_name FROM Codon_table ORDER BY Codon"
    ).fetchall()
    if rows:
        codon_list = [r[0] for r in rows]
        aa_set = {}
        for _, letter, name in rows:
            if letter not in aa_set:
                aa_set[letter] = f"{letter} ({name})"
        aa_list = [aa_set[k] for k in sorted(aa_set)]
        _codon_cache = {"codons": codon_list, "amino_acids": aa_list}

    rows = conn.execute(
        "SELECT Variable_name FROM Variable WHERE Feature_table_name = 'Contig_blob'"
    ).fetchall()
    _contig_features_cache = frozenset(r[0] for r in rows)

def _ensure_scales(conn):
    if _scales_cache is None:
        init_scales(conn)
    return _scales_cache

def get_blob_scale(conn, feature_name):
    """Get BLOB value scale divisor for a feature from Column_scales."""
    scales = _ensure_scales(conn)
    key = (feature_name, "Value")
    if key not in scales:
        row = conn.execute("SELECT Value_scale FROM Variable WHERE Variable_name=?", (feature_name,)).fetchone()
        scales[key] = {"raw": 1, "times100": 100, "times1000": 1000, "times10": 10}.get(str(row[0]), 1) if row else 1
    if feature_name in {"hit_count", "hit_count_within_mag", "hit_identity", "hit_identity_within_mag"}:
        marker = conn.execute("SELECT Value FROM Database_metadata WHERE Key='Blast_hit_storage'").fetchone()
        if not marker or marker[0] != "query-v1":
            raise ValueError("Legacy BLAST hit tracks are unsupported. Rebuild the database for query-only hits.")
    return scales[key]

def _get_metadata_value(conn, key, default):
    """Read a single value from Database_metadata by key."""
    row = conn.execute(
        "SELECT Value FROM Database_metadata WHERE Key = ?", (key,)
    ).fetchone()
    return int(row[0]) if row else default

def get_chunk_size(conn):
    """Get base-resolution chunk size from Database_metadata."""
    return _get_metadata_value(conn, "Chunk_size", 65536)

def get_zoom_bin_sizes(conn):
    """Get zoom level bin sizes from Database_metadata."""
    row = conn.execute(
        "SELECT Value FROM Database_metadata WHERE Key = ?", ("Zoom_bin_sizes",)
    ).fetchone()
    if row:
        return [int(x) for x in row[0].split(",")]
    return [100, 1000, 10000]

def get_gc_window_size(conn, feature_name):
    """Get GC window size for a windowed contig feature, or 1 for base-resolution."""
    if feature_name == "gc_content":
        return _get_metadata_value(conn, "GC_content_window_size", 500)
    elif feature_name == "gc_skew":
        return _get_metadata_value(conn, "GC_skew_window_size", 1000)
    return 1

def _metadata_stats_scale():
    """Sparse metadata stats scale (mean/median/std)."""
    return float(_scales_cache.get(("Sparse_metadata", "Metadata_statistics"), 100))

def _metadata_prevalence_scale():
    """Sparse metadata prevalence scale."""
    return float(_scales_cache.get(("Sparse_metadata", "Sequence_prevalence"), 1000))

CODON_CATEGORIES = {0: "Synonymous", 1: "Non-synonymous", 2: "Intergenic"}

def _get_codon_table():
    """Codon list (alphabetical, matching Rust CODON_TABLE index order). Loaded from Codon_table DB."""
    if _codon_cache is not None:
        return _codon_cache["codons"]
    return None

def _get_amino_acid_table():
    """Amino acid display strings (alphabetical, matching Rust AMINO_ACID_TABLE index order). Loaded from Codon_table DB."""
    if _codon_cache is not None:
        return _codon_cache["amino_acids"]
    return None


# ============================================================================
# Low-level Decoding
# ============================================================================

def _zstd_decompress(data):
    """Decompress with the common bounded Rust implementation."""
    from thebigbam_rs import decompress_blob
    return bytes(decompress_blob(bytes(data)))



def _decode_integer_values(data, count=None, delta=False):
    """Use the same strict integer/overflow contract as Rust chunk decoding."""
    from thebigbam_rs import decode_integer_payload
    return np.asarray(decode_integer_payload(bytes(data), count, delta), dtype=np.int64)


def _read_sized_block(data, offset):
    if offset < 0 or offset + 4 > len(data):
        raise ValueError("Truncated BLOB block length")
    size = struct.unpack_from("<I", data, offset)[0]
    start = offset + 4
    end = start + size
    if end > len(data):
        raise ValueError("Truncated BLOB block")
    return data[start:end], end


def get_zoom_reference_length(zoom_blob):
    """Read the reference length used to validate base chunks; None means no blob."""
    if zoom_blob is None:
        return None
    if len(zoom_blob) < 16 or bytes(zoom_blob[:4]) != ZOOM_MAGIC:
        raise ValueError("Invalid standalone zoom header")
    return struct.unpack_from("<I", zoom_blob, 8)[0]


def _validate_positions(positions, length=None, chunk_index=None, chunk_size=None):
    if np.any(positions < 0) or np.any(positions[1:] < positions[:-1]):
        raise ValueError("Invalid sparse positions: negative or unsorted")
    if length is not None and np.any(positions >= length):
        raise ValueError("Sparse position outside reference")
    if chunk_index is not None and np.any(positions // chunk_size != chunk_index):
        raise ValueError("Sparse position outside chunk")


def _validate_chunk_rows(chunk_rows, chunk_size, total_values=None):
    if chunk_size <= 0 or (total_values is not None and total_values < 0):
        raise ValueError("Invalid chunk size or reference length")
    previous = -1
    for index, _ in chunk_rows:
        if index < 0 or index <= previous:
            raise ValueError("Chunk indices must be nonnegative, unique and increasing")
        if total_values is not None and index * chunk_size >= total_values:
            raise ValueError("Chunk outside reference")
        previous = index


# ============================================================================
# Header Parsing
# ============================================================================

def _parse_header(blob):
    """Parse the 32-byte BLOB header. Returns dict with header fields."""
    if len(blob) < 32:
        raise ValueError(f"BLOB too short ({len(blob)} bytes, need at least 32)")

    magic = blob[0:4]
    if magic != MAGIC:
        raise ValueError(f"Invalid BLOB magic: {magic!r} (expected {MAGIC!r})")

    version = blob[4]
    flags_byte = blob[5]
    scale_code = blob[6]
    num_zoom_levels = blob[7]
    contig_length = struct.unpack_from("<I", blob, 8)[0]
    base_block_offset = struct.unpack_from("<I", blob, 12)[0]
    base_block_compressed_size = struct.unpack_from("<I", blob, 16)[0]
    zoom_index_offset = struct.unpack_from("<I", blob, 20)[0]
    sparse_meta_offset = struct.unpack_from("<I", blob, 24)[0]
    sparse_meta_compressed_size = struct.unpack_from("<I", blob, 28)[0]

    return {
        "version": version,
        "sparse": bool(flags_byte & 0x01),
        "has_stats": bool(flags_byte & 0x02),
        "has_sequence": bool(flags_byte & 0x04),
        "has_codons": bool(flags_byte & 0x08),
        "has_partner": bool(flags_byte & 0x10),
        "scale_code": scale_code,
        "num_zoom_levels": num_zoom_levels,
        "contig_length": contig_length,
        "base_block_offset": base_block_offset,
        "base_block_compressed_size": base_block_compressed_size,
        "zoom_index_offset": zoom_index_offset,
        "sparse_meta_offset": sparse_meta_offset,
        "sparse_meta_compressed_size": sparse_meta_compressed_size,
    }


# ============================================================================
# Dense BLOB Decoding
# ============================================================================

def _decode_dense_base(blob, header, window_size=1):
    """Decode dense base-resolution data from BLOB."""
    offset = header["base_block_offset"]
    if offset < 0 or offset + 6 > len(blob):
        raise ValueError("Truncated dense base header")
    num_chunks = struct.unpack_from("<H", blob, offset)[0]
    offset += 6
    if window_size <= 0:
        raise ValueError("Invalid window size")
    length = (header["contig_length"] + window_size - 1) // window_size
    if num_chunks != (length + 65535) // 65536:
        raise ValueError("Dense chunk count does not match reference length")
    all_chunks = []
    for index in range(num_chunks):
        compressed_data, offset = _read_sized_block(blob, offset)
        expected = min(65536, length - index * 65536)
        all_chunks.append(np.asarray(decode_dense_chunk(compressed_data, expected), dtype=np.int64))
    values = np.concatenate(all_chunks) if all_chunks else np.array([], dtype=np.int64)
    return values.astype(np.int32)


# ============================================================================
# Sparse BLOB Decoding
# ============================================================================

def _decode_sparse_base(blob, header):
    """Decode sparse base-resolution data from BLOB."""
    offset = header["base_block_offset"]
    if offset < 0 or offset + 4 > len(blob):
        raise ValueError("Truncated sparse base header")
    event_count = struct.unpack_from("<I", blob, offset)[0]
    offset += 4
    if event_count == 0:
        return np.array([], dtype=np.uint32), np.array([], dtype=np.int32)
    positions, offset = _read_sized_block(blob, offset)
    values, offset = _read_sized_block(blob, offset)
    # Legacy full BLOBs store metadata separately; validate their base frame using
    # the current common chunk decoder, with an explicit no-metadata flags byte.
    frame = (struct.pack("<II", event_count, len(positions)) + positions
             + struct.pack("<I", len(values)) + values + b"\x00")
    pos, val = decode_sparse_chunk(frame, contig_length=header["contig_length"])
    return np.asarray(pos, dtype=np.uint32), np.asarray(val, dtype=np.int32)


def decode_raw_chunks(chunk_rows, scale_divisor, chunk_size, total_values=None):
    """Decode dense rows, preserving chunk coordinates and validating known counts.

    total_values is the logical array length (window count for GC tracks). Without
    it, only the last supplied chunk may be short; its exact length is unavailable.
    """
    _validate_chunk_rows(chunk_rows, chunk_size, total_values)
    all_chunks, coordinates = [], []
    for row, (chunk_index, raw_bytes) in enumerate(chunk_rows):
        expected = None
        if total_values is not None:
            expected = min(chunk_size, total_values - chunk_index * chunk_size)
        elif row < len(chunk_rows) - 1:
            expected = chunk_size
        values = np.asarray(decode_dense_chunk(bytes(raw_bytes), expected), dtype=np.int64)
        if not 0 < len(values) <= chunk_size:
            raise ValueError("Invalid dense chunk value count")
        start = chunk_index * chunk_size
        if start + len(values) > 2**32:
            raise ValueError("Dense coordinates exceed u32 range")
        coordinates.append(np.arange(start, start + len(values), dtype=np.uint32))
        all_chunks.append(values)
    x = np.concatenate(coordinates) if coordinates else np.array([], dtype=np.uint32)
    y = np.concatenate(all_chunks).astype(np.float64) if all_chunks else np.array([], dtype=np.float64)
    if scale_divisor != 1:
        y = y / scale_divisor
    return {"x": x, "y": y, "sparse": False}



def is_sparse_zoom_blob(zoom_blob_bytes):
    """Check if a standalone zoom BLOB represents sparse data."""
    if isinstance(zoom_blob_bytes, memoryview):
        zoom_blob_bytes = bytes(zoom_blob_bytes)
    if len(zoom_blob_bytes) < 16 or zoom_blob_bytes[:4] != ZOOM_MAGIC:
        return False
    return bool(zoom_blob_bytes[5] & 0x01)



def _decode_chunk_metadata(meta_data, event_count, has_stats, has_sequence, has_codons, has_partner=False):
    """Decode sparse metadata from raw decompressed bytes (same format as full BLOB metadata)."""
    result = {}
    pos = 0
    n = event_count

    if has_stats:
        stats_scale = _metadata_stats_scale()
        result["mean"] = np.frombuffer(meta_data[pos:pos + n * 4], dtype="<i4") / stats_scale
        pos += n * 4
        result["median"] = np.frombuffer(meta_data[pos:pos + n * 4], dtype="<i4") / stats_scale
        pos += n * 4
        result["std"] = np.frombuffer(meta_data[pos:pos + n * 4], dtype="<i4") / stats_scale
        pos += n * 4

    if has_sequence:
        sequences = []
        for _ in range(n):
            seq_len = meta_data[pos]
            pos += 1
            if seq_len > 0:
                sequences.append(meta_data[pos:pos + seq_len].decode("ascii", errors="replace"))
                pos += seq_len
            else:
                sequences.append(None)
        result["sequence"] = sequences
        result["sequence_prevalence"] = np.frombuffer(meta_data[pos:pos + n * 2], dtype="<i2").astype(np.float64) / (_metadata_prevalence_scale() / 100.0)
        pos += n * 2

    if has_codons:
        cat_bytes = meta_data[pos:pos + n]
        pos += n
        codon_id_bytes = meta_data[pos:pos + n]
        pos += n
        aa_id_bytes = meta_data[pos:pos + n]
        pos += n
        codons = _get_codon_table()
        amino_acids = _get_amino_acid_table()
        result["codon_category"] = [CODON_CATEGORIES.get(cat_bytes[i]) for i in range(n)]
        result["codon_change"] = [codons[codon_id_bytes[i]] if codons and codon_id_bytes[i] < len(codons) else None for i in range(n)]
        result["aa_change"] = [amino_acids[aa_id_bytes[i]] if amino_acids and aa_id_bytes[i] < len(amino_acids) else None for i in range(n)]

    if has_partner:
        result["partner_contig_id"] = np.frombuffer(meta_data[pos:pos + n * 4], dtype="<i4").copy()
        pos += n * 4

    return result


def _validated_sparse_chunk(data):
    from thebigbam_rs import decode_sparse_chunk_with_metadata
    return decode_sparse_chunk_with_metadata(bytes(data))


def decode_raw_sparse_chunks(chunk_rows, scale_divisor, chunk_size, total_values=None):
    """Decode raw sparse chunk blobs from Feature_blob_chunk / Contig_blob_chunk.

    Each chunk blob format:
        [event_count: u32]
        [positions_compressed_size: u32][positions_compressed]
        [values_compressed_size: u32][values_compressed]
        [has_metadata: u8]
        [metadata_compressed_size: u32][metadata_compressed]  // if has_metadata

    Args:
        chunk_rows: list of (chunk_idx, raw_bytes) sorted by chunk_idx
        scale_divisor: value scale divisor (1, 100, 1000, or 10)

    Returns dict: {"x": ndarray, "y": ndarray, "sparse": True, ...metadata}
    """
    _validate_chunk_rows(chunk_rows, chunk_size, total_values)
    all_positions = []
    all_values = []
    all_meta = {}

    for chunk_index, raw_bytes in chunk_rows:
        if isinstance(raw_bytes, memoryview):
            raw_bytes = bytes(raw_bytes)
        # Rust validates the entire frame, including metadata, before returning.
        pos_list, val_list, flags_byte, meta_data = _validated_sparse_chunk(raw_bytes)
        event_count = len(pos_list)
        if event_count == 0:
            continue
        positions = np.array(pos_list, dtype=np.int64)
        values = np.array(val_list, dtype=np.int64)

        _validate_positions(positions, total_values, chunk_index, chunk_size)
        if len(values) != event_count:
            raise ValueError("Sparse position/value counts differ")
        all_positions.append(positions)
        all_values.append(values)

        if meta_data is not None:
            chunk_meta = _decode_chunk_metadata(
                meta_data, event_count, bool(flags_byte & 0x02), bool(flags_byte & 0x04),
                bool(flags_byte & 0x08), bool(flags_byte & 0x10),
            )
            for key, val in chunk_meta.items():
                if key not in all_meta:
                    all_meta[key] = []
                if isinstance(val, np.ndarray):
                    all_meta[key].append(val)
                elif isinstance(val, list):
                    all_meta[key].extend(val)

    if not all_positions:
        return {"x": np.array([], dtype=np.uint32), "y": np.array([], dtype=np.float64), "sparse": True}

    x = np.concatenate(all_positions).astype(np.uint32)
    y = np.concatenate(all_values).astype(np.float64)
    if scale_divisor != 1:
        y = y / scale_divisor

    result = {"x": x, "y": y, "sparse": True}
    for key, val in all_meta.items():
        if isinstance(val, list) and val and isinstance(val[0], np.ndarray):
            result[key] = np.concatenate(val)
        else:
            result[key] = val
    return result


# ============================================================================
# Sparse Metadata Decoding
# ============================================================================

def _decode_sparse_metadata(blob, header, event_count):
    """Decode sparse metadata block."""
    meta_offset = header["sparse_meta_offset"]
    if meta_offset == 0 or event_count == 0:
        return {}

    meta_compressed_size = struct.unpack_from("<I", blob, meta_offset)[0]
    meta_offset += 4
    meta_data = _zstd_decompress(blob[meta_offset:meta_offset + meta_compressed_size])

    result = {}
    pos = 0
    n = event_count

    # Stats: mean[], median[], std[] as i32 arrays
    if header["has_stats"]:
        stats_scale = _metadata_stats_scale()
        mean_bytes = meta_data[pos:pos + n * 4]
        result["mean"] = np.frombuffer(mean_bytes, dtype="<i4") / stats_scale
        pos += n * 4

        median_bytes = meta_data[pos:pos + n * 4]
        result["median"] = np.frombuffer(median_bytes, dtype="<i4") / stats_scale
        pos += n * 4

        std_bytes = meta_data[pos:pos + n * 4]
        result["std"] = np.frombuffer(std_bytes, dtype="<i4") / stats_scale
        pos += n * 4

    # Sequences: [len: u8, bytes[len]] per event, then prevalence[n] as i16
    if header["has_sequence"]:
        sequences = []
        for _ in range(n):
            seq_len = meta_data[pos]
            pos += 1
            if seq_len > 0:
                seq = meta_data[pos:pos + seq_len].decode("ascii", errors="replace")
                pos += seq_len
                sequences.append(seq)
            else:
                sequences.append(None)
        result["sequence"] = sequences

        prev_bytes = meta_data[pos:pos + n * 2]
        result["sequence_prevalence"] = np.frombuffer(prev_bytes, dtype="<i2").astype(np.float64) / (_metadata_prevalence_scale() / 100.0)
        pos += n * 2

    # Codons: category[], codon_id[], aa_id[] each as u8 arrays
    if header["has_codons"]:
        cat_bytes = meta_data[pos:pos + n]
        pos += n
        codon_id_bytes = meta_data[pos:pos + n]
        pos += n
        aa_id_bytes = meta_data[pos:pos + n]
        pos += n

        codon_tbl = _get_codon_table()
        aa_tbl = _get_amino_acid_table()
        categories = []
        codons = []
        amino_acids = []
        for i in range(n):
            cat = cat_bytes[i]
            categories.append(CODON_CATEGORIES.get(cat))
            cid = codon_id_bytes[i]
            codons.append(codon_tbl[cid] if codon_tbl and cid < len(codon_tbl) else None)
            aid = aa_id_bytes[i]
            amino_acids.append(aa_tbl[aid] if aa_tbl and aid < len(aa_tbl) else None)

        result["codon_category"] = categories
        result["codon_change"] = codons
        result["aa_change"] = amino_acids

    # Partner contig_id: n × i32 little-endian (-1 = no partner)
    if header.get("has_partner"):
        result["partner_contig_id"] = np.frombuffer(meta_data[pos:pos + n * 4], dtype="<i4").copy()
        pos += n * 4

    return result


# ============================================================================
# Zoom Level Decoding
# ============================================================================

def _decode_zoom_level(level_data, sparse, num_bins):
    if not sparse:
        if len(level_data) != num_bins * 4:
            raise ValueError("Dense zoom value count does not match reference length")
        return [{"mean": int(v)} for v in np.frombuffer(level_data, dtype="<i4")]
    if len(level_data) < 4:
        raise ValueError("Truncated sparse zoom header")
    count = struct.unpack_from("<I", level_data, 0)[0]
    offset = 4
    if count == 0:
        if len(level_data) != 4:
            raise ValueError("Trailing sparse zoom payload")
        return []
    indices, offset = _read_sized_block(level_data, offset)
    values, offset = _read_sized_block(level_data, offset)
    if offset != len(level_data):
        raise ValueError("Trailing sparse zoom payload")
    indices = _decode_integer_values(indices, count, delta=True)
    values = _decode_integer_values(values, count)
    _validate_positions(indices, num_bins)
    if np.any(indices[1:] == indices[:-1]):
        raise ValueError("Duplicate sparse zoom bin")
    return [{"idx": int(i), "max": int(v), "mean": int(v)} for i, v in zip(indices, values)]


def _decode_zoom_levels(blob, header, zoom_bin_sizes):
    """Decode all zoom levels from BLOB.

    Format: sparse features store only max_value(i32), dense features store only mean(i32).
    """
    offset = header["zoom_index_offset"]
    is_sparse = header["sparse"]
    levels = []

    effective_bins = [10000] if header["num_zoom_levels"] == 1 else zoom_bin_sizes
    for level_idx in range(header["num_zoom_levels"]):
        compressed, offset = _read_sized_block(blob, offset)
        level_data = _zstd_decompress(compressed)

        bin_size = effective_bins[level_idx] if level_idx < len(effective_bins) else 10000
        contig_length = header["contig_length"]
        num_bins = (contig_length + bin_size - 1) // bin_size

        bins = _decode_zoom_level(level_data, is_sparse, num_bins)

        levels.append({"bin_size": bin_size, "bins": bins})

    return levels


# ============================================================================
# Public API
# ============================================================================

def decode_blob(blob_bytes, scale_divisor, window_size=1):
    """
    Decode a Feature_blob BLOB to arrays.

    Args:
        blob_bytes: Raw BLOB bytes
        scale_divisor: value scale divisor (from get_blob_scale())
        window_size: logical value width for legacy windowed dense blobs (default 1)

    Returns dict:
    - For dense: {"x": ndarray, "y": ndarray}
    - For sparse: {"x": ndarray, "y": ndarray, ...metadata fields}

    Values are automatically descaled. Positions in x are 0-indexed.
    """
    if isinstance(blob_bytes, memoryview):
        blob_bytes = bytes(blob_bytes)

    header = _parse_header(blob_bytes)
    scale = scale_divisor

    if header["sparse"]:
        positions, values = _decode_sparse_base(blob_bytes, header)
        result = {
            "x": positions,
            "y": values.astype(np.float64) / scale if scale != 1 else values.astype(np.float64),
            "sparse": True,
        }
        # Decode metadata if present
        meta = _decode_sparse_metadata(blob_bytes, header, len(positions))
        result.update(meta)
        return result
    else:
        # decode_blob always decodes all chunks (no range)
        values = _decode_dense_base(blob_bytes, header, window_size)
        n = len(values)
        # Legacy windowed blobs now require their known window size explicitly.
        x = np.arange(n, dtype=np.uint32) * window_size
        if window_size > 1:
            x = x + window_size // 2
        return {
            "x": x,
            "y": values.astype(np.float64) / scale if scale != 1 else values.astype(np.float64),
            "sparse": False,
        }


def _zoom_bins_to_dict(bins, bin_size, contig_length, scale, is_sparse):
    """Convert decoded zoom bins to a result dict with bin_start/bin_end/values."""
    n = len(bins)
    if n == 0:
        return None

    if is_sparse:
        bin_indices = np.array([b["idx"] for b in bins], dtype=np.uint32)
        bin_starts = bin_indices * bin_size
        bin_ends = bin_starts + bin_size - 1
        bin_ends[-1] = min(bin_ends[-1], contig_length - 1)
        return {
            "bin_start": bin_starts,
            "bin_end": bin_ends,
            "max": np.array([b["max"] for b in bins], dtype=np.float64) / scale,
            "mean": np.array([b["mean"] for b in bins], dtype=np.float64) / scale,
            "sparse": True,
        }
    else:
        bin_starts = np.arange(n, dtype=np.uint32) * bin_size
        bin_ends = bin_starts + bin_size - 1
        bin_ends[-1] = min(bin_ends[-1], contig_length - 1)
        return {
            "bin_start": bin_starts,
            "bin_end": bin_ends,
            "mean": np.array([b["mean"] for b in bins], dtype=np.float64) / scale,
            "sparse": False,
        }


def decode_zoom_by_bin_size(blob_bytes, target_bin_size, scale_divisor, zoom_bin_sizes):
    """
    Decode pre-computed zoom summaries by target bin size with fallback.

    If target_bin_size is not available, tries to use the next larger available bin size.

    Args:
        blob_bytes: Raw BLOB bytes
        target_bin_size: Desired bin size (100, 1000, 10000, etc.)
        scale_divisor: value scale divisor (from get_blob_scale())
        zoom_bin_sizes: list of zoom bin sizes (from get_zoom_bin_sizes())

    Returns dict or None if no suitable bin size is available.
    """
    if isinstance(blob_bytes, memoryview):
        blob_bytes = bytes(blob_bytes)

    header = _parse_header(blob_bytes)
    scale = scale_divisor
    is_sparse = header["sparse"]
    contig_length = header["contig_length"]
    levels = _decode_zoom_levels(blob_bytes, header, zoom_bin_sizes)

    bin_sizes_to_try = [target_bin_size]
    fallback = [b for b in zoom_bin_sizes if b > target_bin_size]
    if fallback:
        bin_sizes_to_try.append(min(fallback))

    for try_size in bin_sizes_to_try:
        for zoom in levels:
            if zoom["bin_size"] == try_size:
                result = _zoom_bins_to_dict(zoom["bins"], try_size, contig_length, scale, is_sparse)
                return result

    return None


def decode_zoom_standalone(zoom_blob_bytes, target_bin_size, scale_divisor, zoom_bin_sizes):
    """
    Decode zoom levels from a standalone Zoom_data BLOB (TBZ format).

    This is the lightweight alternative to decode_zoom_by_bin_size() that works
    on the separate Zoom_data column, avoiding the need to fetch the full Data BLOB.

    Args:
        zoom_blob_bytes: Raw zoom BLOB bytes (TBZ format)
        target_bin_size: Desired bin size (100, 1000, 10000, etc.)
        scale_divisor: value scale divisor (from get_blob_scale())
        zoom_bin_sizes: list of zoom bin sizes (from get_zoom_bin_sizes())

    Returns dict or None if no suitable bin size is available.
    """
    if isinstance(zoom_blob_bytes, memoryview):
        zoom_blob_bytes = bytes(zoom_blob_bytes)

    if len(zoom_blob_bytes) < 16 or zoom_blob_bytes[:4] != ZOOM_MAGIC:
        return None

    flags_byte = zoom_blob_bytes[5]
    num_zoom_levels = zoom_blob_bytes[6]
    contig_length = struct.unpack_from("<I", zoom_blob_bytes, 8)[0]

    scale = scale_divisor
    is_sparse = (flags_byte & 0x01) != 0

    effective_bins = [10000] if num_zoom_levels == 1 else zoom_bin_sizes

    # Determine which zoom level indices match the target (or fallback).
    bin_sizes_to_try = [target_bin_size]
    fallback = [b for b in zoom_bin_sizes if b > target_bin_size]
    if fallback:
        bin_sizes_to_try.append(min(fallback))
    wanted_indices = set()
    for level_idx in range(num_zoom_levels):
        bin_size = effective_bins[level_idx] if level_idx < len(effective_bins) else 10000
        if bin_size in bin_sizes_to_try:
            wanted_indices.add(level_idx)

    # Decode zoom levels from offset 16, only decompressing wanted levels.
    offset = 16
    for level_idx in range(num_zoom_levels):
        compressed, offset = _read_sized_block(zoom_blob_bytes, offset)
        if level_idx not in wanted_indices:
            continue
        level_data = _zstd_decompress(compressed)

        bin_size = effective_bins[level_idx] if level_idx < len(effective_bins) else 10000
        num_bins = (contig_length + bin_size - 1) // bin_size

        bins = _decode_zoom_level(level_data, is_sparse, num_bins)

        return _zoom_bins_to_dict(bins, bin_size, contig_length, scale, is_sparse)

    return None


# ============================================================================
# Feature ID Mapping (read from DB Variable table)
# ============================================================================

_FEATURE_ID_CACHE: dict[str, int] = {}

def feature_name_to_id(name, conn):
    """Look up Feature_id from the Variable table (1-based).

    Uses the DB as source of truth so Python never goes out of sync
    with the Rust VARIABLES array.  Results are cached module-wide
    since the Variable table is immutable during serve.
    """
    if not _FEATURE_ID_CACHE:
        for row in conn.execute("SELECT Variable_name, Variable_id FROM Variable").fetchall():
            _FEATURE_ID_CACHE[row[0]] = row[1]
    return _FEATURE_ID_CACHE.get(name)


def is_contig_blob_feature(name):
    """True if `name` is stored in Contig_blob (per-contig) rather than Feature_blob (per-sample).

    Loaded from Variable.Feature_table_name at init_scales() time.
    """
    if _contig_features_cache is not None:
        return name in _contig_features_cache
    return False

