import os
import re
import traceback

import duckdb

from thebigbam.database.database_getters import update_database_metadata
from thebigbam.database.diagnostics import stage
from thebigbam.utils.metadata_helpers import convert_value


def config_feature_subplot(subplot, module, plot_type, color, title, alpha=0.8, fill_alpha=0.4, size=1, help=""):
    """Configure feature subplot parameters."""
    if plot_type == "bars":
        alpha = 0.6
        size = 1
    return {
        "subplot": subplot,
        "module": module,
        "type": plot_type,
        "color": color,
        "alpha": alpha,
        "fill_alpha": fill_alpha,
        "size": size,
        "title": title,
        "help": help
    }


def add_add_variable_args(parser):
    parser.add_argument('--db', required=True, help='Path to DuckDB database')
    parser.add_argument('--name', dest='variable_name', required=True, help='Name for the new variable')
    parser.add_argument('--type', dest='type', required=True, help='Plot type (bars or curve)')
    parser.add_argument('--color', required=True, help='Color for the variable (hex code: example #FF0000 for red)')
    parser.add_argument('--title', required=True, help='Title for the variable')
    parser.add_argument('--csv', dest='csv_file', required=True, help='CSV file with variable data. Required columns Contig,Sample,First_position,Last_position,Value. If all values for Sample are empty a Contig feature will be added instead of Contig/Sample pair feature.')
    parser.add_argument('--force', action='store_true', default=False, help='Replace an existing custom variable with the same name')


def _exact_coordinate(value):
    try:
        return convert_value(value, "INTEGER")
    except ValueError:
        return None  # Report the invalid record with its CSV line number below.


def _stage_intervals(conn, csv_file):
    # Ordinary integers stay in DuckDB. For scientific and decimal notation
    # use the metadata parser because DuckDB rounds fractional integer casts.
    conn.create_function("exact_coordinate", _exact_coordinate, ["VARCHAR"], "INTEGER", null_handling="special")
    conn.execute("""
        CREATE TEMP TABLE intervals AS
        SELECT row_number() OVER () AS line_no, trim(Contig) AS cname,
            coalesce(trim(Sample), '') AS sname,
            CASE WHEN regexp_full_match(trim(First_position), '[+-]?[0-9]+')
                 THEN try_cast(First_position AS INTEGER) ELSE exact_coordinate(First_position) END AS first_pos,
            CASE WHEN regexp_full_match(trim(Last_position), '[+-]?[0-9]+')
                 THEN try_cast(Last_position AS INTEGER) ELSE exact_coordinate(Last_position) END AS last_pos,
            try_cast(Value AS DOUBLE) AS score
        FROM read_csv(?, header=true, delim=',', all_varchar=true, parallel=false)
    """, [os.fspath(csv_file)])
    total, blank = conn.execute("SELECT count(*), count(*) FILTER (sname='') FROM intervals").fetchone()
    if blank and blank != total:
        raise ValueError("Mixed Sample values — either fill Sample for all rows or leave empty for all.")
    contig_only = blank == total
    sample_id, sample_join = "NULL::INTEGER AS Sample_id", ""
    if not contig_only:
        sample_id, sample_join = "s.Sample_id", "LEFT JOIN Sample s ON s.Sample_name=i.sname"
    conn.execute(f"""
        CREATE TEMP TABLE matched AS
        SELECT i.*, c.Contig_id, c.Contig_length, {sample_id}
        FROM intervals i LEFT JOIN Contig c ON c.Contig_name=i.cname {sample_join}
    """)
    conn.execute("DROP TABLE intervals")
    error = conn.execute("""
        SELECT line_no, problem FROM (
            SELECT line_no, CASE
                WHEN first_pos IS NULL THEN 'Expected a whole INTEGER for First_position'
                WHEN last_pos IS NULL THEN 'Expected a whole INTEGER for Last_position'
                WHEN score IS NULL THEN 'Invalid number for Value'
                WHEN Contig_id IS NULL THEN 'Unknown contig ' || coalesce(cname, '')
                WHEN first_pos > last_pos THEN 'first_position > last_position'
                WHEN first_pos < 0 OR last_pos > Contig_length THEN 'Position out of bounds for ' || cname
                WHEN sname <> '' AND Sample_id IS NULL THEN 'Unknown sample ' || sname
            END AS problem FROM matched
        ) WHERE problem IS NOT NULL ORDER BY line_no LIMIT 1
    """).fetchone()
    if error:
        raise ValueError(f"{error[1]} at line {error[0]}")
    if contig_only:
        conn.execute("CREATE TEMP VIEW accepted AS SELECT * FROM matched")
    else:
        conn.execute("""CREATE TEMP TABLE present AS
            SELECT DISTINCT Contig_id, Sample_id FROM matched SEMI JOIN Coverage USING(Contig_id, Sample_id)""")
        missing = conn.execute("""SELECT DISTINCT cname, sname FROM matched
            ANTI JOIN present USING(Contig_id, Sample_id)""")
        while batch := missing.fetchmany(1024):
            for contig, sample in batch:
                print(f"WARNING: No presence record for contig '{contig}' and sample '{sample}'. "
                      "Associated data was not written into the database")
        conn.execute("""CREATE TEMP VIEW accepted AS
            SELECT * FROM matched SEMI JOIN present USING(Contig_id, Sample_id)""")
    overlap = conn.execute("""
        SELECT cname, sname, line_no FROM accepted
        QUALIFY lag(last_pos) OVER (PARTITION BY Contig_id, Sample_id ORDER BY first_pos, last_pos) >= first_pos
        LIMIT 1
    """).fetchone()
    if overlap:
        raise ValueError(f"Overlapping ranges detected for contig '{overlap[0]}', sample '{overlap[1]}' at line {overlap[2]}")
    return contig_only, conn.execute("SELECT count(*) FROM accepted").fetchone()[0]


def run_add_variable(args):
    DB = args.db
    var_name = args.variable_name
    vtype = args.type
    color = args.color
    title = args.title
    csv_file = args.csv_file

    # --- Validate plot type ---
    if vtype not in ("bars", "curve"):
        print("ERROR: Invalid plot type. Must be 'bars' or 'curve'.", flush=True)
        return 1

    # --- Validate variable name ---
    if not re.match(r"^[A-Za-z_][A-Za-z0-9_]*$", var_name):
        print("ERROR: Invalid variable name. Use only letters, digits, and underscores, not starting with a digit.", flush=True)
        return 1

    cfg = config_feature_subplot(var_name, "Custom", vtype, color, title)
    subplot = cfg.get("subplot")
    alpha = cfg.get("alpha")
    fill_alpha = cfg.get("fill_alpha")
    size = cfg.get("size")

    # --- Connect ---
    conn = duckdb.connect(DB)

    try:
        conn.begin()
        existing = conn.execute(
            "SELECT Variable_id, Feature_table_name, Module, Module_order FROM Variable WHERE Variable_name=?",
            (var_name,),
        ).fetchone()
        if existing:
            existing_id, existing_table, module, existing_order = existing
            if module != "Custom":
                raise ValueError(f"Built-in variable '{var_name}' cannot be replaced.")
            if not args.force:
                raise ValueError(f"Variable '{var_name}' already exists. Use --force to replace it.")
            if existing_table not in (f"Contig_{var_name}", f"Feature_{var_name}") or conn.execute(
                "SELECT 1 FROM Variable WHERE lower(Feature_table_name)=lower(?) AND Variable_id<>?",
                (existing_table, existing_id),
            ).fetchone():
                raise ValueError(f"Variable '{var_name}' does not have a dedicated custom table.")

        diagnose = getattr(args, "diagnose", False)
        with stage(diagnose, "Read and validate intervals"):
            contig_only, count = _stage_intervals(conn, csv_file)
        feature_table = f"Contig_{var_name}" if contig_only else f"Feature_{var_name}"

        if existing:
            if not count:
                raise ValueError("No valid replacement records. Existing variable retained.")
            conn.execute(f'DROP TABLE "{existing_table}"')
            conn.execute("DELETE FROM Variable WHERE Variable_id=?", (existing_id,))
            next_var_id, next_module_order = existing_id, existing_order
        else:
            next_var_id = conn.execute("SELECT COALESCE(MAX(Variable_id), 0) + 1 FROM Variable").fetchone()[0]
            next_module_order = conn.execute(
                "SELECT COALESCE(MAX(Module_order), 0) + 1 FROM Variable WHERE Module='Custom'"
            ).fetchone()[0]
        conn.execute("""
        INSERT INTO Variable (Variable_id, Variable_name, Subplot, Module, Module_order, "Type", Color, Alpha, Fill_alpha, "Size", Title, Help, Feature_table_name)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, (next_var_id, var_name, subplot, "Custom", next_module_order, vtype, color, float(alpha), float(fill_alpha), float(size), title, "", feature_table))

        # --- Create associated feature table ---
        if contig_only:
            conn.execute(f"""
            CREATE TABLE {feature_table} (
                Contig_id INTEGER,
                First_position INTEGER,
                Last_position INTEGER,
                Value REAL
            );
            """)
        else:
            conn.execute(f"""
            CREATE TABLE {feature_table} (
                Contig_id INTEGER,
                Sample_id INTEGER,
                First_position INTEGER,
                Last_position INTEGER,
                Value REAL
            );
            """)

        with stage(diagnose, f"Insert {count} intervals"):
            fields = "Contig_id" if contig_only else "Contig_id, Sample_id"
            conn.execute(f"""INSERT INTO {feature_table}
                SELECT {fields}, first_pos, last_pos, score FROM accepted ORDER BY line_no""")

        update_database_metadata(conn)
        conn.commit()
        print(f"Variable '{var_name}' added and {count} records inserted into '{feature_table}'", flush=True)

    except (ValueError, OSError, duckdb.Error) as exc:
        print(f"Error: {exc}", flush=True)
        return 1
    except Exception:
        traceback.print_exc()
        return 1

    finally:
        conn.close()

    return 0


def add_remove_variable_args(parser):
    parser.add_argument('--db', required=True, help='Path to DuckDB database')
    parser.add_argument('--name', dest='variable_name', required=True, help='Name of the variable to remove')


def run_remove_variable(args):
    DB = args.db
    var_name = args.variable_name

    conn = duckdb.connect(DB)
    cur = conn.cursor()

    try:
        # Check that the variable exists
        cur.execute(
            "SELECT Variable_id, Feature_table_name, Module FROM Variable WHERE Variable_name=?",
            (var_name,)
        )
        row = cur.fetchone()
        if not row:
            print(f"Error: variable '{var_name}' does not exist in the database.", flush=True)
            return 1

        variable_id, feature_table_name, module = row

        if module != 'Custom':
            print(f"Error: variable '{var_name}' is a built-in variable and cannot be removed.", flush=True)
            return 1

        # Drop the associated feature table
        cur.execute(f"DROP TABLE IF EXISTS {feature_table_name}")

        # Remove the Variable metadata row
        cur.execute("DELETE FROM Variable WHERE Variable_id=?", (variable_id,))

        update_database_metadata(conn)
        conn.commit()
        print(f"Variable '{var_name}' removed from the database.", flush=True)

    except Exception:
        traceback.print_exc()
        return 1

    finally:
        conn.close()

    return 0


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    add_add_variable_args(parser)
    args = parser.parse_args()
    raise SystemExit(run_add_variable(args))