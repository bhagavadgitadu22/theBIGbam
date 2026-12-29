"""Set-based deletion with recovery across DuckDB foreign-key commit boundaries."""
from collections import defaultdict
from contextlib import contextmanager

import duckdb

from thebigbam.database.diagnostics import stage

# Only child tables referencing a parent deleted in a later transaction
# need undo rows. Large chunk payloads stay in the final transaction.
_UNDO = "_thebigbam_removal_v1"
_COMMON = {
    "Coverage", "Phage_mechanisms", "Misassembly", "Microdiversity", "Side_misassembly",
    "Topology", "Feature_blob", "Feature_blob_chunk",
}
_REFERENCE = {
    "Contig_sequence", "Contig_directRepeats", "Contig_invertedRepeats",
    "Terminal_repeat_search", "Terminal_repeat_evidence", "Contig_GCContent", "Contig_GCSkew",
    "Contig_direct_repeat_count", "Contig_inverted_repeat_count",
    "Contig_direct_repeat_identity", "Contig_inverted_repeat_identity",
    "Contig_blob", "Contig_blob_chunk", "Contig_annotation_core", "Contig_qualifier",
}


def _quote(name):
    return '"' + name.replace('"', '""') + '"'


@contextmanager
def _transaction(conn):
    conn.begin()
    try:
        yield
        conn.commit()
    except BaseException:
        try:
            conn.rollback()
        except duckdb.TransactionException:
            pass
        raise


def _restore(conn):
    if not conn.execute("SELECT 1 FROM duckdb_schemas() WHERE schema_name=? AND database_name=current_database()",
                        [_UNDO]).fetchone():
        return
    with _transaction(conn):
        # The manifest is committed together with its backups. Restore packaging
        # rows before their dependent termini.
        backups = conn.execute(f"SELECT name FROM {_UNDO}.manifest ORDER BY phase DESC").fetchall()
        for (name,) in backups:
            table = _quote(name)
            conn.execute(f"INSERT INTO main.{table} SELECT * FROM {_UNDO}.{table}")
            conn.execute(f"DROP TABLE {_UNDO}.{table}")
        conn.execute(f"DROP TABLE {_UNDO}.manifest")
        conn.execute(f"DROP SCHEMA {_UNDO}")


def _catalog(conn):
    columns = defaultdict(set)
    for table, column in conn.execute("""
        SELECT c.table_name, c.column_name FROM information_schema.columns c
        JOIN information_schema.tables t USING(table_catalog, table_schema, table_name)
        WHERE table_catalog=current_database() AND table_schema='main' AND table_type='BASE TABLE'
    """).fetchall():
        columns[table].add(column)
    return columns


def _plan(conn, kind, name, columns):
    if kind == "Contig" and "MAG" in columns:
        raise ValueError("Cannot remove an individual contig in MAG mode. Use remove-mag.")
    if kind not in columns:
        raise ValueError(f"No {kind} table in database")
    rows = conn.execute(f"SELECT {kind}_id FROM {kind} WHERE {kind}_name=?", [name]).fetchall()
    if len(rows) != 1:
        raise ValueError(f"Expected one {kind} named '{name}', found {len(rows)}")
    key = int(rows[0][0])
    sample = kind == "Sample"
    column = "Sample_id" if sample else "Contig_id"
    parents = {kind: f"{kind}_id = {key}"}
    if kind == "MAG":
        conn.execute("CREATE TEMP TABLE removal_ids AS SELECT Contig_id FROM MAG_contigs_association WHERE MAG_id=?", [key])
        if conn.execute("""SELECT 1 FROM MAG_contigs_association JOIN removal_ids USING(Contig_id)
                           WHERE MAG_id<>? LIMIT 1""", [key]).fetchone():
            raise ValueError("MAG shares contigs with another MAG")
        parents["Contig"] = "Contig_id IN (SELECT Contig_id FROM removal_ids)"
    predicate = parents["Sample" if sample else "Contig"]
    tables = _COMMON | ({"Sample_processing", "MAG_coverage"} if sample else _REFERENCE)
    if "Feature_table_name" in columns.get("Variable", ()):
        custom = "AND Module='Custom'" if "Module" in columns["Variable"] else ""
        for (table,) in conn.execute(f"""SELECT DISTINCT Feature_table_name FROM Variable
                WHERE Feature_table_name IS NOT NULL {custom}""").fetchall():
            if table.startswith(("Feature_", "Contig_")) and column in columns.get(table, ()):
                tables.add(table)
    children = {t: predicate for t in tables if column in columns.get(t, ())}
    if kind == "MAG":
        for table in ("MAG_coverage", "MAG_contigs_association"):
            if table in columns:
                children[table] = parents["MAG"]
    if "Phage_termini" in columns and "Phage_mechanisms" in children:
        children["Phage_termini"] = f"Packaging_id IN (SELECT Packaging_id FROM Phage_mechanisms WHERE {predicate})"
    if not sample:
        if "Contig_blast_hits" in columns:
            children["Contig_blast_hits"] = " OR ".join(
                predicate.replace("Contig_id", f"Contig_id_{i}", 1) for i in (1, 2))
            if {"Contig_blob", "Contig_blob_chunk", "Variable"} <= columns.keys():
                incoming = predicate.replace("Contig_id", "Contig_id_2", 1)
                outgoing = predicate.replace("Contig_id", "Contig_id_1", 1)
                conn.execute(f"""CREATE TEMP TABLE hit_queries AS
                    SELECT DISTINCT Contig_id_1 AS Contig_id FROM Contig_blast_hits
                    WHERE ({incoming}) AND NOT ({outgoing})""")
        if "Contig_annotation_core" in columns:
            conn.execute(f"""CREATE TEMP TABLE removal_annotations AS
                             SELECT Annotation_id FROM Contig_annotation_core WHERE {predicate}""")
            for table in ("Annotation_qualifier", "Annotation_segments", "Annotation_sequence"):
                if table in columns:
                    children[table] = "Annotation_id IN (SELECT Annotation_id FROM removal_annotations)"
    if "Coverage" in children:
        affected = "Contig_id" if sample else "Sample_id"
        conn.execute(f"""CREATE TEMP TABLE affected AS
                         SELECT DISTINCT {affected} FROM Coverage WHERE {predicate}""")
    return children, parents


def _refresh_hits(conn, mag):
    # Removing a subject changes the *surviving* query's count, best identity
    # and partner. Within-MAG tracks cannot change when removing a whole MAG.
    if not conn.execute("SELECT 1 FROM hit_queries LIMIT 1").fetchone():
        return
    ids = dict(conn.execute("""SELECT Variable_name, Variable_id FROM Variable
        WHERE Variable_name IN ('hit_count', 'hit_identity')""").fetchall())
    if not ids:
        return
    from thebigbam_rs import encode_query_hits

    for table in ("Contig_blob_chunk", "Contig_blob"):
        conn.execute(f"""DELETE FROM {table} WHERE Contig_id IN (SELECT Contig_id FROM hit_queries)
                         AND Feature_id IN (SELECT unnest(?))""", [list(ids.values())])
    exclude = ""
    if mag:
        exclude = """AND NOT EXISTS (SELECT 1 FROM MAG_contigs_association a
            JOIN MAG_contigs_association b USING(MAG_id)
            WHERE a.Contig_id=h.Contig_id_1 AND b.Contig_id=h.Contig_id_2)"""
    # Group small batches in the query result. DuckDB cannot persist an
    # anonymous tuple in a temporary table.
    ids_to_rebuild = [cid for (cid,) in conn.execute("SELECT Contig_id FROM hit_queries").fetchall()]
    for start in range(0, len(ids_to_rebuild), 256):
        rows = conn.execute(f"""
            SELECT h.Contig_id_1, c.Contig_length,
                list((h.Contig_id_2,h.Position1,h.Position2,h.Pident))
            FROM Contig_blast_hits h JOIN Contig c ON c.Contig_id=h.Contig_id_1
            WHERE h.Contig_id_1 IN (SELECT unnest(?)) AND h.Contig_id_1<>h.Contig_id_2 {exclude}
            GROUP BY h.Contig_id_1,c.Contig_length""", [ids_to_rebuild[start:start + 256]]).fetchall()
        for cid, length, hits in rows:
            tracks = encode_query_hits(length, hits)
            for name, (_, zoom, chunks) in zip(("hit_count", "hit_identity"), tracks):
                if name not in ids:
                    continue
                conn.execute("INSERT INTO Contig_blob VALUES (?, ?, ?)", [cid, ids[name], zoom])
                if chunks:
                    indexes, data = zip(*chunks)
                    conn.execute("INSERT INTO Contig_blob_chunk SELECT ?, ?, unnest(?), unnest(?)",
                                 [cid, ids[name], list(indexes), list(data)])


def _counts(conn, kind, columns):
    if kind != "Sample" and "Annotated_types" in columns and "Contig_annotation_core" in columns:
        conn.execute("DELETE FROM Annotated_types")
        conn.execute("""INSERT INTO Annotated_types(Type_id, Type_name, Frequency)
                        SELECT row_number() OVER (ORDER BY count(*) DESC, "Type"), "Type", count(*)
                        FROM Contig_annotation_core GROUP BY "Type" """)
    if "Coverage" not in columns:
        return
    if kind != "Sample":
        if "Number_of_mapped_reads" in columns.get("Sample", ()):
            conn.execute("""UPDATE Sample SET Number_of_mapped_reads = totals.n FROM (
                SELECT Sample_id, coalesce(sum(Read_count),0) n FROM affected
                LEFT JOIN Coverage USING(Sample_id) GROUP BY Sample_id
            ) totals WHERE Sample.Sample_id=totals.Sample_id""")
        return
    if "Number_of_samples" in columns.get("Contig", ()):
        conn.execute("""UPDATE Contig SET Number_of_samples = totals.n FROM (
            SELECT Contig_id, count(DISTINCT Sample_id) n FROM affected
            LEFT JOIN Coverage USING(Contig_id) GROUP BY Contig_id
        ) totals WHERE Contig.Contig_id=totals.Contig_id""")
    if "Number_of_samples" in columns.get("MAG", ()):
        conn.execute("""UPDATE MAG SET Number_of_samples = totals.n FROM (
            SELECT MAG_id, count(DISTINCT Sample_id) n FROM MAG_contigs_association
            LEFT JOIN Coverage USING(Contig_id) WHERE MAG_id IN (
                SELECT MAG_id FROM MAG_contigs_association JOIN affected USING(Contig_id))
            GROUP BY MAG_id
        ) totals WHERE MAG.MAG_id=totals.MAG_id""")


def _execute(conn, kind, name, diagnose):
    from thebigbam.database.database_getters import update_database_metadata

    with stage(diagnose, "Plan removal"):
        columns = _catalog(conn)
        children, parents = _plan(conn, kind, name, columns)
        foreign = conn.execute("""SELECT table_name, referenced_table FROM duckdb_constraints()
            WHERE database_name=current_database() AND schema_name='main' AND constraint_type='FOREIGN KEY'""").fetchall()
        early = {child for child, parent in foreign if parent in parents and child in children}
        # DuckDB checks FK indexes against committed rows. All other deletes
        # (including the large Feature_blob_chunk table) can commit with parents.
        phases = [{"Phage_termini"} & children.keys(), early - {"Phage_termini"}]
    backups = []
    for phase, tables in enumerate(phases):
        if not tables:
            continue
        with _transaction(conn):
            if not backups:
                conn.execute(f"CREATE SCHEMA {_UNDO}")
                conn.execute(f"CREATE TABLE {_UNDO}.manifest(name VARCHAR, phase INTEGER)")
            for table in sorted(tables):
                quoted = _quote(table)
                predicate = children.pop(table)
                with stage(diagnose, f"Save and delete {table}"):
                    conn.execute(f"CREATE TABLE {_UNDO}.{quoted} AS SELECT * FROM main.{quoted} WHERE {predicate}")
                    conn.execute(f"INSERT INTO {_UNDO}.manifest VALUES (?, ?)", [table, phase])
                    conn.execute(f"DELETE FROM main.{quoted} WHERE {predicate}")
                    backups.append(quoted)

    with _transaction(conn):
        for table, predicate in [*sorted(children.items()), *parents.items()]:
            with stage(diagnose, f"Delete {table}"):
                if table == "Contig" and kind == "MAG":
                    # Keep parent deletes within a physical vector, as in Rust drop_empty.
                    blocks = conn.execute(f"""WITH starts AS (
                        SELECT min(start) base FROM pragma_storage_info('Contig')
                        WHERE column_name='Contig_id' GROUP BY row_group_id
                    ), targets AS (SELECT rowid rid FROM Contig WHERE {predicate})
                    SELECT min(rid),max(rid) FROM targets ASOF JOIN starts ON rid>=base
                    GROUP BY base,(rid-base)//2048""").fetchall()
                    for lo, hi in blocks:
                        conn.execute(f"DELETE FROM Contig WHERE rowid BETWEEN ? AND ? AND {predicate}", [lo, hi])
                else:
                    conn.execute(f"DELETE FROM main.{_quote(table)} WHERE {predicate}")
        if kind != "Sample" and {"Contig_blast_hits", "Contig_blob", "Contig_blob_chunk", "Variable"} <= columns.keys():
            with stage(diagnose, "Refresh affected BLAST tracks"):
                _refresh_hits(conn, kind == "MAG")
        with stage(diagnose, "Update affected counts and metadata"):
            _counts(conn, kind, columns)
            update_database_metadata(conn)
        if backups:
            for table in backups:
                conn.execute(f"DROP TABLE {_UNDO}.{table}")
            conn.execute(f"DROP TABLE {_UNDO}.manifest")
            conn.execute(f"DROP SCHEMA {_UNDO}")


def remove(db_path, kind, name, diagnose=False):
    with stage(diagnose, f"Remove {kind}"), duckdb.connect(db_path) as conn:
        _restore(conn)
        try:
            _execute(conn, kind, name, diagnose)
        except BaseException:
            _restore(conn)
            raise
    print(f"Removed {kind} '{name}' and associated data.", flush=True)
