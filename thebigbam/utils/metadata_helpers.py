"""Shared CSV import for Sample, Contig and MAG metadata."""

import csv
from decimal import Decimal, InvalidOperation
from pathlib import Path

import duckdb

from thebigbam.database.database_getters import is_mag_mode, update_database_metadata

_INTEGER_BITS = {"TINYINT": 8, "SMALLINT": 16, "INTEGER": 32, "BIGINT": 64, "HUGEINT": 128}
_SAMPLE_COUNTS = {"number_of_reads", "number_of_mapped_reads", "number_of_bases", "number_of_pairs"}


def add_metadata_args(parser, table):
    parser.add_argument("--db", required=True, help="Path to DuckDB database")
    parser.add_argument("--csv", dest="csv_file", required=True,
                        help=f"CSV with a {table} column and one row per {table} name.")
    parser.add_argument("--force", action="store_true",
                        help=f"Update existing columns except {table}_id and {table}_name. Blank cells keep old values.")


def _quote(name):
    return '"' + name.replace('"', '""') + '"'


def _whole_number(value):
    try:
        return int(value)
    except ValueError:
        # Do not pass through a binary float, which loses integers above 2**53.
        try:
            number = Decimal(value)
        except InvalidOperation as exc:
            raise ValueError("Expected a whole number") from exc
        if not number.is_finite() or number != number.to_integral_value():
            raise ValueError("Expected a finite whole number")
        return number


def infer_column_type(values):
    inferred = None
    for value in values:
        if not value or not value.strip():
            continue
        try:
            number = _whole_number(value)
        except ValueError:
            try:
                float(value)
            except ValueError:
                return "TEXT"
            inferred = "DOUBLE"
        else:
            if inferred != "DOUBLE":
                if not -(2**31) <= number < 2**31:
                    inferred = "BIGINT"
                elif inferred is None:
                    inferred = "INTEGER"
    return inferred or "TEXT"


def convert_value(value, col_type):
    if value is None or not value.strip():
        return None
    if col_type in _INTEGER_BITS:
        limit = 1 << (_INTEGER_BITS[col_type] - 1)
        number = _whole_number(value)
        if not -limit <= number < limit:
            raise ValueError(f"Outside the {col_type} range")
        return int(number)
    if col_type in ("DOUBLE", "FLOAT", "REAL"):
        return float(value)
    return value


def _read_csv(path, table):
    with open(path, newline="", encoding="utf-8-sig") as file:
        reader = csv.DictReader(file, strict=True)
        headers = reader.fieldnames or []
        if table not in headers or len(headers) < 2:
            raise ValueError(f"CSV requires a '{table}' column and at least one metadata column")
        if any(not col.strip() for col in headers) or len({c.casefold() for c in headers}) != len(headers):
            raise ValueError("CSV column names must be nonempty and unique")
        columns = [c for c in headers if c != table]
        protected = {f"{table}_id".casefold(), f"{table}_name".casefold()}
        for col in columns:
            if col.casefold() in protected:
                raise ValueError(f"Cannot change structural identifier '{col}'")
        rows = {}
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Wrong number of fields on CSV line {reader.line_num}")
            name = row.pop(table)
            if not name.strip() or name in rows:
                raise ValueError(f"Empty or duplicate {table} '{name}' on CSV line {reader.line_num}")
            rows[name] = row
    return columns, rows


def _validate_counts(name, counts):
    for col, value in counts.items():
        if value is not None and value < 0:
            raise ValueError(f"Negative {col} for sample '{name}'")
    reads = counts.get("number_of_reads")
    if reads is not None:
        if (counts.get("number_of_mapped_reads") or 0) > reads:
            raise ValueError(f"Mapped reads exceed total reads for sample '{name}'")
        if 2 * (counts.get("number_of_pairs") or 0) > reads:
            raise ValueError(f"Read pairs exceed total reads for sample '{name}'")


def _apply_metadata(conn, table, columns, rows, force):
    if table == "MAG" and not is_mag_mode(conn):
        raise ValueError("Database is not in MAG mode")
    schema = {col.casefold(): typ for col, typ, *_ in conn.execute(f"DESCRIBE {table}").fetchall()}
    conflicts = [col for col in columns if col.casefold() in schema]
    if conflicts and not force:
        raise ValueError(f"Columns already exist: {', '.join(conflicts)}. Use --force to update them.")

    # Fetch only referenced entities. Include current counts for partial sample corrections.
    check_counts = table == "Sample" and any(c.casefold() in _SAMPLE_COUNTS for c in columns)
    count_cols = sorted(_SAMPLE_COUNTS.intersection(schema)) if check_counts else []
    fields = ", ".join([f"{table}_name", *count_cols])
    existing = conn.execute(
        f"SELECT {fields} FROM {table} WHERE {table}_name IN (SELECT unnest(?))", [list(rows)]
    ).fetchall()
    matched = {name: dict(zip(count_cols, counts)) for name, *counts in existing}
    skipped = [name for name in rows if name not in matched]
    if not matched:
        return 0, skipped

    types = {}
    for col in columns:
        key = col.casefold()
        if key in schema:
            types[col] = schema[key]
        elif table == "Sample" and key in _SAMPLE_COUNTS:
            types[col] = "BIGINT"
        else:
            types[col] = infer_column_type(rows[name][col] for name in matched)

    # Bind one list per column so large contig imports use a single joined update.
    values = {col: [] for col in columns}
    for name, counts in matched.items():
        changes_counts = False
        for col, typ in types.items():
            try:
                value = convert_value(rows[name][col], typ)
            except ValueError as exc:
                raise ValueError(f"Invalid {typ} for '{col}' on {table} '{name}': {rows[name][col]!r} ({exc})") from exc
            values[col].append(value)
            if check_counts and col.casefold() in _SAMPLE_COUNTS and value is not None:
                counts[col.casefold()] = value
                changes_counts = True
        if changes_counts:
            _validate_counts(name, counts)

    assignments = []
    inputs = ["unnest(?) AS entity"]
    for i, (col, typ) in enumerate(types.items()):
        quoted = _quote(col)
        if col.casefold() not in schema:
            conn.execute(f"ALTER TABLE {table} ADD COLUMN {quoted} {typ}")
        inputs.append(f"CAST(unnest(?) AS {typ}) AS v{i}")
        assignments.append(f"{quoted} = coalesce(src.v{i}, dst.{quoted})")
    conn.execute(
        f"UPDATE {table} AS dst SET {', '.join(assignments)} "
        f"FROM (SELECT {', '.join(inputs)}) AS src WHERE dst.{table}_name = src.entity",
        [list(matched), *values.values()],
    )
    update_database_metadata(conn)
    return len(matched), skipped


def run_metadata(args, table):
    try:
        columns, rows = _read_csv(args.csv_file, table)
        if not Path(args.db).is_file():
            raise ValueError(f"Database not found: {args.db}")
        with duckdb.connect(args.db) as conn:
            conn.begin()
            updated, skipped = _apply_metadata(conn, table, columns, rows, args.force)
            conn.commit()
        print(f"Updated {updated} {table} row(s)", flush=True)
        if skipped:
            print(f"Warning: {len(skipped)} unmatched {table} name(s): {', '.join(skipped[:10])}", flush=True)
        return 0
    except (OSError, ValueError, csv.Error, duckdb.Error) as exc:
        print(f"Error: {exc}", flush=True)
        return 1
