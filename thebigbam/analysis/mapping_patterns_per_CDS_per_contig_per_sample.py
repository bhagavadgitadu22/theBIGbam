#!/usr/bin/env python3
"""Export per-CDS mapping signals from a theBIGbam database.

Produces a TSV with one row per (sample, CDS) combination, containing
coverage, GC, mismatch, and structural variant metrics.

Sparse feature values (mismatches, insertions, deletions, clippings) are
stored as prevalence per mille in blobs (ValueScale::Times1000). After
decoding, values are fractional prevalences. For each event type we export
both the number of affected positions and the sum of prevalences across
those positions.

All feature data is decoded from Feature_blob / Feature_blob_chunk tables
using Rust-accelerated decompression. SQL queries are batched: 2 per
(contig, sample) instead of per-feature.
"""

import argparse
import csv
import sys
from collections import defaultdict

import duckdb
import numpy as np

from thebigbam.database.blob_decoder import (
    decode_raw_chunks,
    decode_raw_sparse_chunks,
    feature_name_to_id,
    get_blob_scale,
    get_chunk_size,
)
from thebigbam.database.diagnostics import stage

_BASE_COLUMNS = [
    "sample_name",
    "contig_name",
    "gene_name",
    "contig_aligned_fraction",
    "gene_aligned_fraction",
    "contig_coverage_trimmed_mean",
    "gene_coverage_median",
    "coverage_ratio",
    "gene_secondary_coverage_median",
    "mismatches_positions",
    "mismatches_prevalence",
    "synonymous_positions",
    "synonymous_prevalence",
    "nonsynonymous_positions",
    "nonsynonymous_prevalence",
    "s_sites",
    "n_sites",
    "dnds_ratio",
    "insertions_positions",
    "insertions_prevalence",
    "deletions_positions",
    "deletions_prevalence",
    "left_clippings_positions",
    "left_clippings_prevalence",
    "right_clippings_positions",
    "right_clippings_prevalence",
]

_MAG_EXTRA_COLUMNS = {
    "contig_name": "mag_name",
    "contig_aligned_fraction": "mag_aligned_fraction",
    "contig_coverage_trimmed_mean": "mag_coverage_trimmed_mean",
}


def _build_columns(include_mag):
    cols = []
    for c in _BASE_COLUMNS:
        if include_mag and c in _MAG_EXTRA_COLUMNS:
            cols.append(_MAG_EXTRA_COLUMNS[c])
        cols.append(c)
    return cols

# Feature names to decode per (contig, sample).
# The actual encoding (Dense/Sparse) is verified at runtime from the Variable table.
_DENSE_FEATURE_NAMES = ["primary_reads", "secondary_reads"]
_SPARSE_FEATURE_NAMES = ["mismatches", "insertions", "deletions", "left_clippings", "right_clippings"]

_BASES = "ACGT"


def _compute_sn_sites(nuc_seq, codon_to_aa):
    """Compute (S_sites, N_sites) from a nucleotide sequence."""
    seq = nuc_seq.upper()
    syn = 0
    nonsyn = 0
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        if len(codon) != 3 or not all(b in _BASES for b in codon):
            continue
        orig_aa = codon_to_aa.get(codon)
        if orig_aa is None or orig_aa == "*":
            continue
        for pos in range(3):
            for alt in _BASES:
                if alt == codon[pos]:
                    continue
                mutant = codon[:pos] + alt + codon[pos + 1:]
                mut_aa = codon_to_aa.get(mutant)
                if mut_aa is not None:
                    if mut_aa == orig_aa:
                        syn += 1
                    else:
                        nonsyn += 1
    return (syn, nonsyn)


def _column_exists(conn, table_name, column_name):
    try:
        conn.execute(f'SELECT "{column_name}" FROM {table_name} LIMIT 0')
        return True
    except (duckdb.CatalogException, duckdb.BinderException):
        return False


def _table_exists(conn, table_name):
    return (
        conn.execute(
            "SELECT 1 FROM information_schema.tables WHERE table_name = ?",
            [table_name],
        ).fetchone()
        is not None
    )


# ============================================================================
# Blob decoding — batched per sample, grouped by contig
# ============================================================================

CONTIG_BATCH_SIZE = 10_000


def _resolve_feature_ids(conn):
    id_to_name = {}
    name_to_id = {}
    for name in _DENSE_FEATURE_NAMES + _SPARSE_FEATURE_NAMES:
        fid = feature_name_to_id(name, conn)
        if fid is not None:
            id_to_name[fid] = name
            name_to_id[name] = fid
    return id_to_name, name_to_id


def _prefetch_batch_features(conn, sample_id, contig_id_batch, id_to_name):
    """Prefetch all feature blob data for a batch of contigs in 2 SQL queries."""
    params = [sample_id, contig_id_batch, list(id_to_name)]
    where = "Sample_id=? AND Contig_id IN (SELECT unnest(?)) AND Feature_id IN (SELECT unnest(?))"

    zoom_by_contig = defaultdict(dict)
    for row in conn.execute(
        f"SELECT Contig_id, Feature_id FROM Feature_blob "
        f"WHERE {where}",
        params,
    ).fetchall():
        contig_id, fid = row
        if fid in id_to_name:
            zoom_by_contig[contig_id][fid] = True

    chunks_by_contig = defaultdict(lambda: defaultdict(list))
    for row in conn.execute(
        f"SELECT Contig_id, Feature_id, Chunk_idx, Data FROM Feature_blob_chunk "
        f"WHERE {where} "
        f"ORDER BY Contig_id, Feature_id, Chunk_idx",
        params,
    ).fetchall():
        contig_id, fid, chunk_idx, data = row
        if fid in id_to_name:
            chunks_by_contig[contig_id][fid].append((chunk_idx, data))

    return zoom_by_contig, chunks_by_contig


def _decode_contig_features(conn, contig_id, contig_length, zoom_by_contig, chunks_by_contig, chunk_sz, name_to_id):
    """Decode all features for one contig from prefetched data."""
    zoom_map = zoom_by_contig.get(contig_id, {})
    chunks_map = chunks_by_contig.get(contig_id, {})

    result = {}

    for name in _DENSE_FEATURE_NAMES:
        fid = name_to_id.get(name)
        if fid is None or fid not in zoom_map or fid not in chunks_map:
            result[name] = np.zeros(contig_length, dtype=np.float64)
            continue
        scale_div = get_blob_scale(conn, name)
        data = decode_raw_chunks(chunks_map[fid], scale_div, chunk_sz, total_values=contig_length)
        arr = np.zeros(contig_length, dtype=np.float64)
        x, y = data["x"], data["y"]
        valid = x < contig_length
        arr[x[valid].astype(np.intp)] = y[valid]
        result[name] = arr

    _empty_sparse = {"x": np.array([], dtype=np.uint32), "y": np.array([], dtype=np.float64)}
    for name in _SPARSE_FEATURE_NAMES:
        fid = name_to_id.get(name)
        if fid is None or fid not in zoom_map or fid not in chunks_map:
            result[name] = _empty_sparse
            continue
        scale_div = get_blob_scale(conn, name)
        result[name] = decode_raw_sparse_chunks(chunks_map[fid], scale_div, chunk_sz, total_values=contig_length)

    return result


def _gene_stats(features, genes):
    from thebigbam_rs import cds_mapping_stats

    spans = [(start - 1, end) for start, end, *_ in genes]
    tracks = [(features[name]["x"].tolist(), features[name]["y"].tolist()) for name in _SPARSE_FEATURE_NAMES]
    codes = {"Synonymous": 1, "Non-synonymous": 2}
    categories = bytes(codes.get(c, 0) for c in features["mismatches"].get("codon_category", ()))
    return cds_mapping_stats(spans, features["primary_reads"].tobytes(),
                             features["secondary_reads"].tobytes(), tracks, categories)


def process_sample(conn, sample_id, sample_name, references, id_to_name, name_to_id,
                   include_mag, has_sites, codons):
    """Fetch annotations and requested feature chunks for one reference batch at a time."""
    chunk_sz = get_chunk_size(conn)
    for offset in range(0, len(references), CONTIG_BATCH_SIZE):
        group = references[offset:offset + CONTIG_BATCH_SIZE]
        batch = [r[0] for r in group]
        sites = "S_sites, N_sites" if has_sites else "Nucleotide_sequence"
        genes = defaultdict(list)
        for cid, start, end, *fields in conn.execute(f"""
            SELECT Contig_id, "Start", "End", {sites} FROM Contig_annotation
            WHERE "Type"='CDS' AND Contig_id IN (SELECT unnest(?))
            ORDER BY Contig_id, "Start"
        """, [batch]).fetchall():
            if not has_sites:
                fields = _compute_sn_sites(fields[0], codons) if fields[0] else (None, None)
            genes[cid].append((start, end, *fields))
        if not genes:
            continue
        zoom_by_contig, chunks_by_contig = _prefetch_batch_features(
            conn, sample_id, list(genes), id_to_name
        )
        for contig_id, contig_name, contig_length, contig_af, contig_cov_tmean, *mag in group:
            if contig_id not in genes:
                continue
            if include_mag:
                mag_name, mag_af, mag_cov_tmean = mag
            features = _decode_contig_features(
                conn, contig_id, contig_length, zoom_by_contig, chunks_by_contig,
                chunk_sz, name_to_id
            )

            contig_genes = genes[contig_id]
            stats = _gene_stats(features, contig_genes)
            for idx, (gene, stat) in enumerate(zip(contig_genes, stats, strict=True), 1):
                start, end, s_sites, n_sites = gene
                gene_name = f"{contig_name}_tbb_{idx}"
                gene_cov_med, gene_sec_med, covered, bins = stat
                gene_af = round(covered / (end - start + 1) * 100, 2) if end >= start else 0
                ((total_pos, total_prev), (syn_pos, syn_prev), (nonsyn_pos, nonsyn_prev),
                 (ins_pos, ins_prev), (del_pos, del_prev), (lc_pos, lc_prev), (rc_pos, rc_prev)) = [
                    (count, round(value, 4) if count else 0) for count, value in bins
                ]

                coverage_ratio = 0
                if contig_cov_tmean is not None and contig_cov_tmean > 0:
                    coverage_ratio = round(gene_cov_med / contig_cov_tmean, 4)

                dnds = 0
                if (syn_prev and nonsyn_prev
                        and syn_prev > 0 and n_sites and s_sites):
                    dnds = round((nonsyn_prev * s_sites) / (syn_prev * n_sites), 4)

                row = [
                    sample_name,
                ]
                if include_mag:
                    row.append(mag_name)
                row.extend([
                    contig_name,
                    gene_name,
                ])
                if include_mag:
                    row.append(mag_af)
                row.append(contig_af)
                row.append(gene_af)
                if include_mag:
                    row.append(mag_cov_tmean)
                row.extend([
                    contig_cov_tmean,
                    gene_cov_med,
                    coverage_ratio,
                    gene_sec_med,
                    total_pos,
                    total_prev,
                    syn_pos,
                    syn_prev,
                    nonsyn_pos,
                    nonsyn_prev,
                    s_sites,
                    n_sites,
                    dnds,
                    ins_pos,
                    ins_prev,
                    del_pos,
                    del_prev,
                    lc_pos,
                    lc_prev,
                    rc_pos,
                    rc_prev,
                ])
                yield tuple(row)


DESCRIPTION = """\
Export per-CDS mapping signals from a theBIGbam database.

Use --view to control the filtering level:
  --view contig (default): filters on contig-level coverage/aligned_fraction.
      Output contains no MAG columns.
  --view mag: filters on MAG-level coverage/aligned_fraction. All contigs
      belonging to a qualifying MAG are included. Output includes MAG columns.
      Requires a MAG-mode database.

Output columns (one row per sample x CDS):
- sample_name: BAM sample name
- mag_name: (--view mag only) MAG the contig belongs to
- contig_name: contig the CDS belongs to
- gene_name: stable identifier <contig_name>_tbb_<N>, numbered per contig by start position
- mag_aligned_fraction: (--view mag only) percentage of the MAG covered by aligned reads (0-100)
- contig_aligned_fraction: percentage of the contig covered by aligned reads (0-100)
- gene_aligned_fraction: percentage of positions in the CDS covered by at least one primary read (0-100)
- mag_coverage_trimmed_mean: (--view mag only) trimmed mean primary read depth across the whole MAG
- contig_coverage_trimmed_mean: trimmed mean primary read depth across the whole contig
- gene_coverage_median: median primary read depth across the CDS
- coverage_ratio: gene_coverage_median / contig_coverage_trimmed_mean
- gene_secondary_coverage_median: median secondary (non-primary) read depth across the CDS
- mismatches_positions: number of positions in the CDS with at least one mismatch
- mismatches_prevalence: sum of per-position mismatch prevalences (count/coverage) across the CDS
- synonymous_positions: number of mismatch positions classified as synonymous
- synonymous_prevalence: sum of per-position prevalences for synonymous mismatches
- nonsynonymous_positions: number of mismatch positions classified as non-synonymous
- nonsynonymous_prevalence: sum of per-position prevalences for non-synonymous mismatches
- s_sites: number of synonymous sites in the CDS (from codon degeneracy)
- n_sites: number of non-synonymous sites in the CDS
- dnds_ratio: (nonsynonymous_prevalence x s_sites) / (synonymous_prevalence x n_sites)
- insertions_positions: number of positions in the CDS with at least one insertion
- insertions_prevalence: sum of per-position insertion prevalences across the CDS
- deletions_positions: number of positions in the CDS with at least one deletion
- deletions_prevalence: sum of per-position deletion prevalences across the CDS
- left_clippings_positions: number of positions with left soft-clipping events
- left_clippings_prevalence: sum of per-position left-clipping prevalences
- right_clippings_positions: number of positions with right soft-clipping events
- right_clippings_prevalence: sum of per-position right-clipping prevalences
"""


def add_args(parser):
    """Register arguments on an existing subparser."""
    parser.add_argument("--db", required=True, help="Path to the theBIGbam DuckDB database")
    parser.add_argument("--output", required=True, help="Path to the output TSV file")
    parser.add_argument(
        "--view", choices=["contig", "mag"], default="contig",
        help="Aggregation level for filtering: 'contig' (default) filters per-contig; "
             "'mag' filters per-MAG and includes MAG columns (requires MAG-mode database)",
    )
    parser.add_argument(
        "--min_aligned_fraction",
        type=float,
        default=0,
        help="Minimum aligned fraction percentage (0-100) to include a contig or MAG, depending on --view (default: 0, no filter)",
    )
    parser.add_argument(
        "--min_coverage_depth",
        type=float,
        default=10,
        help="Minimum trimmed mean coverage depth to include a contig or MAG, depending on --view (default: 10)",
    )


def run(args):
    """Entry point called by CLI dispatcher."""

    if not 0 <= args.min_aligned_fraction <= 100:
        print("Error: --min_aligned_fraction must be between 0 and 100.", file=sys.stderr, flush=True)
        sys.exit(1)

    view_mode = args.view

    conn = duckdb.connect(args.db, read_only=True)

    _cov_scales = {r[0]: float(r[1]) for r in conn.execute(
        "SELECT Column_name, Scale FROM Column_scales WHERE Feature_name = 'Coverage'"
    ).fetchall()}
    _s_af = _cov_scales["Aligned_fraction_percentage"]
    _s_tm = _cov_scales["Coverage_trimmed_mean"]

    from thebigbam.database.database_getters import is_mag_mode
    include_mag = False
    if view_mode == "mag":
        if not is_mag_mode(conn):
            print(
                "Error: --view mag requires a MAG-mode database. "
                "This database was built in contig mode.",
                file=sys.stderr, flush=True,
            )
            sys.exit(1)
        if not _table_exists(conn, "MAG_coverage"):
            print(
                "Error: --view mag requires a MAG_coverage table. "
                "No MAG-level coverage data found.",
                file=sys.stderr, flush=True,
            )
            sys.exit(1)
        include_mag = True
    if not _table_exists(conn, "Contig_annotation"):
        print("Error: No Contig_annotation table. Run annotation first.", file=sys.stderr, flush=True)
        sys.exit(1)

    if not _table_exists(conn, "Sample"):
        print("Error: No Sample table. Database has no BAM data.", file=sys.stderr, flush=True)
        sys.exit(1)

    samples = conn.execute(
        "SELECT Sample_id, Sample_name FROM Sample ORDER BY Sample_id"
    ).fetchall()
    if not samples:
        print("Error: No samples found in database.", file=sys.stderr, flush=True)
        sys.exit(1)

    id_to_name, name_to_id = _resolve_feature_ids(conn)
    has_sites = _column_exists(conn, "Contig_annotation", "S_sites")
    codons = {} if has_sites else dict(conn.execute("SELECT Codon, AminoAcid FROM Codon_table").fetchall())
    has_coverage = _table_exists(conn, "Coverage")
    print(f"Processing {len(samples)} sample(s), {len(name_to_id)} feature(s)...", file=sys.stderr, flush=True)
    # Only load qualifying references for the current sample. Keep uncovered
    # MAG members without a coverage record out of the per-sample report.
    extra, joins, level = "", "", "p"
    if include_mag:
        extra = f", m.MAG_name, g.Aligned_fraction_percentage / {_s_af}, g.Coverage_trimmed_mean / {_s_tm}"
        joins = """JOIN MAG_contigs_association a ON a.Contig_id=p.Contig_id
                   JOIN MAG m ON m.MAG_id=a.MAG_id
                   JOIN MAG_coverage g ON g.MAG_id=m.MAG_id AND g.Sample_id=p.Sample_id"""
        level = "g"
    query = f"""
        SELECT p.Contig_id, c.Contig_name, c.Contig_length,
               p.Aligned_fraction_percentage / {_s_af}, p.Coverage_trimmed_mean / {_s_tm} {extra}
        FROM Coverage p JOIN Contig c USING(Contig_id) {joins}
        WHERE p.Sample_id=? AND {level}.Aligned_fraction_percentage >= ?
          AND {level}.Coverage_trimmed_mean >= ? ORDER BY p.Contig_id
    """
    filter_level = "MAG" if view_mode == "mag" else "contig"
    print(
        f"Filters (at {filter_level} level): aligned_fraction >= {args.min_aligned_fraction}%, "
        f"coverage_depth >= {args.min_coverage_depth}",
        file=sys.stderr, flush=True,
    )

    af_threshold = args.min_aligned_fraction * _s_af
    cov_threshold = args.min_coverage_depth * _s_tm

    total_rows = 0

    columns = _build_columns(include_mag)

    with open(args.output, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(columns)

        for sample_id, sample_name in samples:
            with stage(getattr(args, "diagnose", False), f"CDS mapping for {sample_name}"):
                references = conn.execute(query, [sample_id, af_threshold, cov_threshold]).fetchall() if has_coverage else []
                sample_rows = 0
                for row in process_sample(conn, sample_id, sample_name, references, id_to_name,
                                          name_to_id, include_mag, has_sites, codons):
                    writer.writerow(row)
                    sample_rows += 1

            total_rows += sample_rows
            print(f"  Done: {sample_name} ({sample_rows} CDS)", file=sys.stderr, flush=True)

    conn.close()
    print(f"Wrote {total_rows} rows to {args.output}", file=sys.stderr, flush=True)


def main():
    parser = argparse.ArgumentParser(
        description=DESCRIPTION,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    add_args(parser)
    args = parser.parse_args()
    return run(args)


if __name__ == "__main__":
    raise SystemExit(main())
