"""
CLI command: thebigbam inspect

Decode and display Feature_blob or Contig_blob contents as TSV.
Supports comma-separated lists for --feature, --contig, and --sample.

Output format: contig\tsample\tfeature\tposition_start\tposition_end\tvalue
Consecutive positions with the same value are collapsed into one row (RLE).
"""

import io as _io
import sys
from collections import defaultdict

import duckdb
import numpy as np

from thebigbam.database.blob_decoder import (
    decode_raw_chunks,
    decode_raw_sparse_chunks,
    decode_zoom_standalone,
    feature_name_to_id,
    get_blob_scale,
    get_chunk_size,
    get_gc_window_size,
    get_zoom_bin_sizes,
    init_scales,
    is_contig_blob_feature,
    is_sparse_zoom_blob,
)
from thebigbam.database.diagnostics import stage


def add_inspect_args(parser):
    parser.add_argument('-d', '--db', required=True, help='Path to DuckDB database')
    parser.add_argument('--feature', required=True, help='Feature name(s), comma-separated (e.g. mismatches,coverage,gc_content)')
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--contig', help='Contig name(s), comma-separated')
    group.add_argument('--mag', help='MAG name(s), comma-separated (expands to all member contigs; adds MAG column to output)')
    parser.add_argument('--sample', default=None, help='Sample name(s), comma-separated (required for sample-level features, omit for contig-level)')
    parser.add_argument('--region', default=None, help='Genomic region to display (e.g. 1000-2000)')
    parser.add_argument('--zoom', type=int, default=None, choices=[0, 1, 2],
                        help='Show zoom level instead of base resolution (0=100bp, 1=1000bp, 2=10000bp)')


def run_inspect(args):
    conn = duckdb.connect(args.db, read_only=True)
    init_scales(conn)

    features = [f.strip() for f in args.feature.split(',')]
    samples = [s.strip() for s in args.sample.split(',')] if args.sample else []

    # Parse region filter
    region_start, region_end = None, None
    if args.region:
        parts = args.region.split('-')
        if len(parts) != 2:
            sys.exit("ERROR: --region must be in format START-END (e.g. 1000-2000)")
        region_start, region_end = int(parts[0]), int(parts[1])

    zoom_bin_size = {0: 100, 1: 1000, 2: 10000}.get(args.zoom)

    # Resolve contigs and MAG association
    mag_of_contig = {}   # contig_name → mag_name (empty when using --contig)
    contig_offsets = {}  # contig_name → Offset_in_MAG (0 when using --contig)
    mags = [m.strip() for m in args.mag.split(',')] if args.mag else []
    if args.mag:
        # Expand MAG names → member contigs, recording the MAG association and offset
        contigs = []
        members = defaultdict(list)
        for mag, cn, offset in conn.execute("""
            SELECT mg.MAG_name, c.Contig_name, a.Offset_in_MAG FROM Contig c
            JOIN MAG_contigs_association a USING(Contig_id) JOIN MAG mg USING(MAG_id)
            WHERE mg.MAG_name IN (SELECT unnest(?)) ORDER BY a.Offset_in_MAG
        """, [mags]).fetchall():
            members[mag].append((cn, offset))
        for mag_name in mags:
            rows = members[mag_name]
            if not rows:
                print(f"# ERROR: MAG '{mag_name}' not found or has no member contigs, skipping.", file=sys.stderr, flush=True)
                continue
            for cn, offset in rows:
                contigs.append(cn)
                mag_of_contig[cn] = mag_name
                contig_offsets[cn] = int(offset)
    else:
        contigs = [c.strip() for c in args.contig.split(',')]

    # Print header once (use buffer.write to avoid mixed text/binary buffering)
    if mag_of_contig:
        sys.stdout.buffer.write(b"mag\tcontig\tsample\tfeature\tposition_start\tposition_end\tvalue\n")
    else:
        sys.stdout.buffer.write(b"contig\tsample\tfeature\tposition_start\tposition_end\tvalue\n")

    resolved = {name: (cid, length) for name, cid, length in conn.execute(
        "SELECT Contig_name, Contig_id, Contig_length FROM Contig WHERE Contig_name IN (SELECT unnest(?))",
        [contigs]).fetchall()}
    feature_ids = {name: feature_name_to_id(name, conn) for name in features}
    sample_ids = {}
    if samples and any(fid is not None and not is_contig_blob_feature(n) for n, fid in feature_ids.items()):
        sample_ids = dict(conn.execute(
            "SELECT Sample_name, Sample_id FROM Sample WHERE Sample_name IN (SELECT unnest(?))",
            [samples]).fetchall())
    for contig_name in contigs:
        row = resolved.get(contig_name)
        if row is None:
            print(f"# ERROR: Contig '{contig_name}' not found, skipping.", file=sys.stderr, flush=True)
            continue
        contig_id, contig_length = int(row[0]), int(row[1])
        contig_mag = mag_of_contig.get(contig_name, "")
        mag_offset = contig_offsets.get(contig_name, 0)

        # Translate MAG-global region to contig-local coordinates
        if region_start is not None and mag_offset > 0:
            local_rs = region_start - mag_offset
            local_re = region_end - mag_offset
            # Skip this contig entirely if the region doesn't overlap it
            if local_re < 1 or local_rs > contig_length:
                continue
            local_rs = max(1, local_rs)
            local_re = min(contig_length, local_re)
        else:
            local_rs = region_start
            local_re = region_end

        for feature_name in features:
            fid = feature_ids[feature_name]

            if is_contig_blob_feature(feature_name):
                if fid is None:
                    print(f"# ERROR: Unknown feature '{feature_name}', skipping.", file=sys.stderr, flush=True)
                    continue
                _inspect_contig_feature(
                    conn, contig_id, contig_name, feature_name, fid,
                    local_rs, local_re, zoom_bin_size,
                    mag_name=contig_mag, mag_offset=mag_offset,
                )
            elif fid is not None:
                if not samples:
                    print(f"# ERROR: '{feature_name}' is sample-level — --sample required, skipping.", file=sys.stderr, flush=True)
                    continue
                with stage(getattr(args, "diagnose", False), f"Inspect {contig_name} {feature_name}"):
                    _inspect_samples(conn, contig_id, contig_name, samples, sample_ids, feature_name, fid,
                                     local_rs, local_re, zoom_bin_size, contig_mag, mag_offset)
            else:
                print(f"# ERROR: Unknown feature '{feature_name}', skipping.", file=sys.stderr, flush=True)

    conn.close()
    return 0


def _inspect_contig_feature(conn, contig_id, contig_name, feature_name, fid,
                            region_start, region_end, zoom_bin_size,
                            mag_name="", mag_offset=0):
    """Inspect a contig-level feature from Contig_blob / Contig_blob_chunk."""
    if zoom_bin_size is None and feature_name in {
        "direct_repeat_count", "inverted_repeat_count",
        "direct_repeat_identity", "inverted_repeat_identity",
    }:
        return _inspect_repeat_regions(conn, contig_id, contig_name, feature_name,
                                       region_start, region_end, mag_name, mag_offset)
    row = conn.execute(
        "SELECT Zoom_data FROM Contig_blob WHERE Contig_id = ? AND Feature_id = ?",
        [contig_id, fid],
    ).fetchone()
    if row is None:
        return
    zoom_blob = bytes(row[0])

    if zoom_bin_size is not None:
        _print_zoom_rows(conn, zoom_blob, zoom_bin_size, contig_name, "", feature_name, region_start, region_end,
                         mag_name=mag_name, mag_offset=mag_offset)
        return

    scale_div = get_blob_scale(conn, feature_name)
    chunk_sz = get_chunk_size(conn)
    gc_win = get_gc_window_size(conn, feature_name)
    chunk_rows = _fetch_contig_chunks(conn, contig_id, fid, region_start, region_end, chunk_sz, gc_win)
    if not chunk_rows:
        return

    decoder = decode_raw_sparse_chunks if is_sparse_zoom_blob(zoom_blob) else decode_raw_chunks
    from .blob_decoder import get_zoom_reference_length
    length = get_zoom_reference_length(zoom_blob)
    count = (length + gc_win - 1) // gc_win
    data = decoder(chunk_rows, scale_div, chunk_sz, total_values=count)
    x_arr = data["x"]
    y_arr = data["y"]

    if gc_win > 1:
        x_arr = x_arr * gc_win

    _print_rows(contig_name, "", feature_name, x_arr, y_arr, region_start, region_end,
                window_size=gc_win, mag_name=mag_name, mag_offset=mag_offset)


def _inspect_repeat_regions(conn, contig_id, contig_name, feature_name,
                            region_start, region_end, mag_name, mag_offset):
    """Export repeat intervals from alignment coordinates, not sparse endpoint events."""
    table = "Contig_directRepeats" if feature_name.startswith("direct_") else "Contig_invertedRepeats"
    identity = feature_name.endswith("identity")
    aggregate = "CAST(MAX(r.Pident) AS DOUBLE) / ?" if identity else "COUNT(*)"
    params = [contig_id]
    if identity:
        scale = conn.execute("SELECT Scale FROM Column_scales WHERE Feature_name=? AND Column_name='Pident'", [table]).fetchone()
        params.append(int(scale[0]) if scale else 10000)
    rows = conn.execute(f"""
        WITH repeats AS (SELECT LEAST(Position1,Position2) AS lo,
            GREATEST(Position1,Position2) AS hi, Pident FROM {table} WHERE Contig_id=?),
        boundaries AS (SELECT lo AS pos FROM repeats UNION SELECT hi+1 FROM repeats),
        segments AS (SELECT pos AS lo, LEAD(pos) OVER (ORDER BY pos)-1 AS hi FROM boundaries)
        SELECT s.lo, s.hi, {aggregate} AS value FROM segments s
        JOIN repeats r ON r.lo<=s.hi AND r.hi>=s.lo
        WHERE s.hi IS NOT NULL GROUP BY s.lo,s.hi ORDER BY s.lo
    """, params).fetchall()
    starts, ends, values = [], [], []
    for lo, hi, value in rows:
        lo = max(lo, region_start) if region_start is not None else lo
        hi = min(hi, region_end) if region_end is not None else hi
        if lo <= hi:
            starts.append(lo + mag_offset)
            ends.append(hi + mag_offset)
            values.append(value)
    _write_rle(contig_name, "", feature_name, np.asarray(starts, dtype=np.int64),
               np.asarray(ends, dtype=np.int64), np.round(values, 4), mag_name=mag_name)


def _inspect_samples(conn, contig_id, contig_name, samples, sample_ids, feature_name, fid,
                     start, end, zoom_bin_size, mag, offset):
    """Bound the number of resident tracks, preserving requested sample order."""
    from .blob_decoder import get_zoom_reference_length

    chunk_size = get_chunk_size(conn)
    for i in range(0, len(samples), 32):
        batch = samples[i:i + 32]
        ids = [sample_ids[name] for name in batch if name in sample_ids]
        where = "Contig_id=? AND Feature_id=? AND Sample_id IN (SELECT unnest(?))"
        params = [contig_id, fid, ids]
        zoom = dict(conn.execute(f"SELECT Sample_id, Zoom_data FROM Feature_blob WHERE {where}",
                                 params).fetchall()) if ids else {}
        chunks = defaultdict(list)
        if zoom and zoom_bin_size is None:
            if start is not None:
                where += " AND Chunk_idx BETWEEN ? AND ?"
                params.extend([max(0, (start - 1) // chunk_size), (end - 1) // chunk_size])
            for sid, index, data in conn.execute(
                f"SELECT Sample_id, Chunk_idx, Data FROM Feature_blob_chunk WHERE {where} ORDER BY Chunk_idx",
                params,
            ).fetchall():
                chunks[sid].append((index, data))
        for name in batch:
            sid = sample_ids.get(name)
            if sid is None:
                print(f"# ERROR: Sample '{name}' not found, skipping.", file=sys.stderr, flush=True)
                continue
            if sid not in zoom:
                continue
            blob = zoom[sid]
            if zoom_bin_size is not None:
                _print_zoom_rows(conn, blob, zoom_bin_size, contig_name, name, feature_name, start, end,
                                 mag_name=mag, mag_offset=offset)
            elif chunks[sid]:
                decoder = decode_raw_sparse_chunks if is_sparse_zoom_blob(blob) else decode_raw_chunks
                data = decoder(chunks[sid], get_blob_scale(conn, feature_name), chunk_size,
                               total_values=get_zoom_reference_length(blob))
                _print_rows(contig_name, name, feature_name, data["x"], data["y"], start, end,
                            mag_name=mag, mag_offset=offset)


def _fetch_contig_chunks(conn, contig_id, fid, region_start, region_end, chunk_sz, gc_win):
    """Fetch Contig_blob_chunk rows, optionally limited to region."""
    if region_start is not None:
        first_idx = max(0, (region_start - 1) // gc_win // chunk_sz)
        last_idx = (region_end - 1) // gc_win // chunk_sz
        rows = conn.execute(
            "SELECT Chunk_idx, Data FROM Contig_blob_chunk "
            "WHERE Contig_id=? AND Feature_id=? AND Chunk_idx BETWEEN ? AND ? ORDER BY Chunk_idx",
            [contig_id, fid, first_idx, last_idx],
        ).fetchall()
    else:
        rows = conn.execute(
            "SELECT Chunk_idx, Data FROM Contig_blob_chunk "
            "WHERE Contig_id=? AND Feature_id=? ORDER BY Chunk_idx",
            [contig_id, fid],
        ).fetchall()
    return [(r[0], r[1]) for r in rows] if rows else []


def _print_zoom_rows(conn, zoom_blob, bin_size, contig_name, sample_name, feature_name,
                     region_start, region_end, mag_name="", mag_offset=0):
    """Print zoom summary bins as RLE TSV rows."""
    data = decode_zoom_standalone(zoom_blob, bin_size, get_blob_scale(conn, feature_name), get_zoom_bin_sizes(conn))
    if data is None:
        return

    bin_starts = data["bin_start"]
    bin_ends = data["bin_end"]
    if region_start is not None:
        mask = (bin_starts >= (region_start - 1)) & (bin_starts <= (region_end - 1))
        bin_starts = bin_starts[mask]
        bin_ends = bin_ends[mask]
        if "mean" in data:
            data["mean"] = data["mean"][mask]

    if len(bin_starts) == 0:
        return

    means = np.round(data["mean"], 4)
    pos_starts = (bin_starts + 1 + mag_offset).astype(np.int64)
    pos_ends = (bin_ends + 1 + mag_offset).astype(np.int64)

    # RLE: merge consecutive bins with same value
    _write_rle(contig_name, sample_name, feature_name, pos_starts, pos_ends, means, mag_name=mag_name)


def _print_rows(contig_name, sample_name, feature_name, x_arr, y_arr,
                region_start, region_end, window_size=1, mag_name="", mag_offset=0):
    """Apply region filter and print RLE TSV rows.

    Args:
        window_size: For windowed features (gc_content=500, gc_skew=1000),
                     each entry spans window_size bp. position_end = position_start + window_size - 1.
        mag_name: MAG the contig belongs to (empty string when not using --mag mode).
        mag_offset: Offset of this contig within the MAG (0 when not in MAG mode).
                    Added to all output positions so they are in MAG-global coordinates.
    """
    if region_start is not None:
        mask = (x_arr >= (region_start - 1)) & (x_arr <= (region_end - 1))
        x_arr = x_arr[mask]
        y_arr = y_arr[mask]

    n = len(x_arr)
    if n == 0:
        return

    y_rounded = np.round(y_arr, 4)
    pos_starts = (x_arr + 1 + mag_offset).astype(np.int64)  # 0-based → 1-based + MAG offset
    pos_ends = (x_arr + window_size + mag_offset).astype(np.int64)  # end of each window/position

    # Find runs: same value AND consecutive entries (next start == prev end + 1)
    if n == 1:
        _write_rle(contig_name, sample_name, feature_name,
                   pos_starts, pos_ends, y_rounded, mag_name=mag_name)
        return

    value_changes = np.diff(y_rounded) != 0
    # Entries are adjacent if the next start immediately follows the previous end
    gaps = pos_starts[1:] != (pos_ends[:-1] + 1)
    breaks = value_changes | gaps

    change_idx = np.where(breaks)[0] + 1
    run_starts = np.concatenate([[0], change_idx])
    run_ends = np.concatenate([change_idx - 1, [n - 1]])

    rle_pos_starts = pos_starts[run_starts]
    rle_pos_ends = pos_ends[run_ends]
    run_values = y_rounded[run_starts]

    _write_rle(contig_name, sample_name, feature_name, rle_pos_starts, rle_pos_ends, run_values,
               mag_name=mag_name)


def _write_rle(contig_name, sample_name, feature_name, pos_starts, pos_ends, values, mag_name=""):
    """Write RLE rows to stdout in bulk."""
    n = len(pos_starts)
    if n == 0:
        return

    if mag_name:
        prefix = f"{mag_name}\t{contig_name}\t{sample_name}\t{feature_name}\t"
    else:
        prefix = f"{contig_name}\t{sample_name}\t{feature_name}\t"
    prefix_b = prefix.encode()

    # Format numeric columns with numpy, then prepend prefix
    buf = _io.BytesIO()
    np.savetxt(buf, np.column_stack([pos_starts, pos_ends, values]),
               fmt=['%d', '%d', '%.4f'], delimiter='\t')
    raw_lines = buf.getvalue().rstrip(b'\n').split(b'\n')
    sys.stdout.buffer.write(b'\n'.join(prefix_b + line for line in raw_lines) + b'\n')
