"""Purge mapping-derived data from a theBIGbam database.

Produces a smaller DB that retains genome-level data (annotations, sequences,
BLAST repeats, GC content) and is ready to be reprocessed with
``thebigbam calculate --extend``.
"""

import os
import sys
import tempfile
from graphlib import TopologicalSorter
from pathlib import Path
from time import perf_counter

import duckdb

from thebigbam.database.database_getters import update_database_metadata
from thebigbam.database.diagnostics import stage

COMPRESSION_METADATA_KEYS = [
    "Min_aligned_fraction",
    "Min_coverage_depth",
    "Coverage_percentage",
    "Variation_percentage",
    "Min_occurrences",
]

MAPPING_TABLES = {
    "Sample", "Sample_processing", "Coverage", "Feature_blob", "Feature_blob_chunk",
    "Phage_mechanisms", "Phage_termini", "Misassembly", "Microdiversity",
    "Side_misassembly", "Topology", "MAG_coverage",
}


def _stage(diagnose, label):
    return stage(diagnose, label, stream=sys.stdout)


def _identifier(name):
    return '"' + name.replace('"', '""') + '"'


def _attach(conn, path, alias, read_only=False):
    # DuckDB ATTACH expects a string literal rather than a bind parameter.
    literal = str(path.resolve()).replace("'", "''")
    mode = " (READ_ONLY)" if read_only else ""
    conn.execute(f"ATTACH '{literal}' AS {alias}{mode}")


def _copy_tables(conn, diagnose):
    # Include custom tables and schemas. Load parents before children because
    # COPY ... (SCHEMA) also recreates foreign key constraints.
    tables = conn.execute("""
        SELECT schema_name, table_name FROM duckdb_tables()
        WHERE database_name = 'original' AND NOT internal ORDER BY 1, 2
    """).fetchall()
    order = TopologicalSorter()
    for key in tables:
        order.add(key)
    for schema, table, parent in conn.execute("""
        SELECT schema_name, table_name, referenced_table FROM duckdb_constraints()
        WHERE database_name = 'original' AND constraint_type = 'FOREIGN KEY'
    """).fetchall():
        if parent != table:
            order.add((schema, table), (schema, parent))

    reset_counts = {row[0] for row in conn.execute("""
        SELECT table_name FROM information_schema.columns
        WHERE table_catalog = 'original' AND table_schema = 'main'
          AND column_name = 'Number_of_samples' AND table_name IN ('Contig', 'MAG')
    """).fetchall()}
    mapping = {name.lower() for name in MAPPING_TABLES}
    deleted = {}
    for schema, table in order.static_order():
        name = f"{_identifier(schema)}.{_identifier(table)}"
        if schema == "main" and table.lower() in mapping:
            with _stage(diagnose, f"Skip {table} (count rows only)"):
                count = conn.execute(f"SELECT COUNT(*) FROM original.{name}").fetchone()[0]
                if count:
                    deleted[table] = count
            continue

        projection = "*"
        if schema == "main" and table in reset_counts:
            projection += " REPLACE (NULL AS Number_of_samples)"
        with _stage(diagnose, f"Copy {schema}.{table}"):
            conn.execute(f"INSERT INTO purged.{name} SELECT {projection} FROM original.{name}")
    return deleted


def _build_database(source, destination, diagnose):
    with duckdb.connect() as conn:
        with _stage(diagnose, "Open databases"):
            _attach(conn, source, "original", read_only=True)
            _attach(conn, destination, "purged")
            conn.execute("USE purged")
        with _stage(diagnose, "Copy schema"):
            conn.execute("COPY FROM DATABASE original TO purged (SCHEMA)")
            views = conn.execute("""
                SELECT view_name FROM duckdb_views()
                WHERE database_name = 'purged' AND schema_name = 'main' AND NOT internal
            """).fetchall()
            for (view,) in views:
                if view.startswith("Explicit_") or view == "Contig_blast_hits_symmetric":
                    conn.execute(f"DROP VIEW purged.main.{_identifier(view)}")

        deleted = _copy_tables(conn, diagnose)
        with _stage(diagnose, "Reset metadata"):
            conn.executemany("DELETE FROM Database_metadata WHERE Key = ?",
                             [(key,) for key in COMPRESSION_METADATA_KEYS])
            update_database_metadata(conn)
        with _stage(diagnose, "Checkpoint output"):
            conn.execute("CHECKPOINT purged")
    return deleted


def purge_mapping_data(input_db, output_db, diagnose=False):
    started = perf_counter()
    source, output = Path(input_db), Path(output_db)
    if not source.exists():
        raise FileNotFoundError(f"Input database not found: {input_db}")
    if source.resolve() == output.resolve():
        raise ValueError("Input and output paths must differ")
    if os.path.lexists(output):
        raise FileExistsError(f"Output path already exists: {output_db}")

    if diagnose:
        print(f"[diagnose] Input size {source.stat().st_size / 2**20:.1f} MiB", flush=True)
    print(f"Copying retained data from {input_db} to {output_db} ...", flush=True)
    # Stage only the final database on the output filesystem. A failed copy
    # leaves no partial database or WAL at the requested path.
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=".thebigbam-purge-") as tmpdir:
        staged = Path(tmpdir) / "purged.db"
        deleted = _build_database(source, staged, diagnose)
        if os.path.lexists(output):
            raise FileExistsError(f"Output path already exists: {output_db}")
        staged.rename(output)

    if diagnose:
        print(f"[diagnose] Total elapsed {perf_counter() - started:.3f} s", flush=True)
    orig_size = os.path.getsize(input_db) / (1024 * 1024)
    new_size = os.path.getsize(output_db) / (1024 * 1024)
    print("\nPurged mapping data:", flush=True)
    for table, count in deleted.items():
        if count > 0:
            print(f"  {table}: {count} rows removed", flush=True)
    print(f"\nSize: {orig_size:.1f} MiB -> {new_size:.1f} MiB ({orig_size - new_size:.1f} MiB saved)", flush=True)
    print(f"\nReady for: thebigbam calculate --extend -b <bams> -o {output_db}", flush=True)


def add_purge_args(parser):
    parser.add_argument('--diagnose', action='store_true',
                        help='Report elapsed time for each table, schema, metadata, checkpoint and total purge.')
    parser.add_argument('-d', '--db', required=True, help='Input database to purge')
    parser.add_argument('-o', '--output', required=True, help='Output path for purged database')


def run_purge(args):
    try:
        purge_mapping_data(args.db, args.output, diagnose=getattr(args, "diagnose", False))
        return 0
    except Exception as e:
        print(f"Error: {e}", flush=True)
        return 2
