import duckdb
import pytest

from thebigbam.database.purge_data import purge_mapping_data


@pytest.mark.parametrize("mode", ["contig", "mag", "legacy"])
def test_purge_mapping_data_handles_sample_count_schemas(tmp_path, monkeypatch, mode):
    monkeypatch.setattr("importlib.metadata.version", lambda _name: "test-version")
    source = tmp_path / "source.db"
    output = tmp_path / "purged.db"
    with duckdb.connect(str(source)) as conn:
        conn.execute("CREATE TABLE Contig (Contig_id INTEGER, Contig_name VARCHAR)")
        conn.execute("INSERT INTO Contig VALUES (1, 'contig-1')")
        if mode == "contig":
            conn.execute("ALTER TABLE Contig ADD COLUMN Number_of_samples INTEGER DEFAULT 1")
        if mode == "mag":
            conn.execute("CREATE TABLE MAG (MAG_id INTEGER, MAG_name VARCHAR, Number_of_samples INTEGER)")
            conn.execute("INSERT INTO MAG VALUES (1, 'bin-1', 1)")
            conn.execute("CREATE TABLE MAG_contigs_association (MAG_id INTEGER, Contig_id INTEGER)")
            conn.execute("INSERT INTO MAG_contigs_association VALUES (1, 1)")
            conn.execute("CREATE TABLE MAG_coverage (MAG_id INTEGER, Sample_id INTEGER)")
            conn.execute("INSERT INTO MAG_coverage VALUES (1, 1)")
        conn.execute("CREATE TABLE Sample (Sample_id INTEGER)")
        conn.execute("INSERT INTO Sample VALUES (1)")
        conn.execute("CREATE TABLE Coverage (Contig_id INTEGER, Sample_id INTEGER)")
        conn.execute("INSERT INTO Coverage VALUES (1, 1)")
        conn.execute("CREATE TABLE Database_metadata (Key VARCHAR, Value VARCHAR)")
        conn.execute("INSERT INTO Database_metadata VALUES ('View_mode', ?), ('Min_coverage_depth', '1')", [mode])

    purge_mapping_data(str(source), str(output))

    with duckdb.connect(str(output), read_only=True) as conn:
        assert conn.execute("SELECT Contig_id, Contig_name FROM Contig").fetchall() == [(1, "contig-1")]
        for table in ("Sample", "Coverage"):
            assert conn.execute(f'SELECT COUNT(*) FROM "{table}"').fetchone() == (0,)
        if mode in ("contig", "mag"):
            table = "MAG" if mode == "mag" else "Contig"
            assert conn.execute(f'SELECT Number_of_samples FROM "{table}"').fetchall() == [(None,)]
        if mode == "mag":
            assert conn.execute("SELECT MAG_id, MAG_name FROM MAG").fetchall() == [(1, "bin-1")]
            assert conn.execute("SELECT * FROM MAG_contigs_association").fetchall() == [(1, 1)]
            assert conn.execute("SELECT COUNT(*) FROM MAG_coverage").fetchone() == (0,)
        assert conn.execute("SELECT Value FROM Database_metadata WHERE Key = 'View_mode'").fetchone() == (mode,)
        assert conn.execute("SELECT Value FROM Database_metadata WHERE Key = 'Min_coverage_depth'").fetchone() is None

    with duckdb.connect(str(source), read_only=True) as conn:
        assert conn.execute("SELECT COUNT(*) FROM Coverage").fetchone() == (1,)
        if mode in ("contig", "mag"):
            table = "MAG" if mode == "mag" else "Contig"
            assert conn.execute(f'SELECT Number_of_samples FROM "{table}"').fetchone() == (1,)


def test_direct_purge_preserves_schema_and_retained_blobs(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr("importlib.metadata.version", lambda _name: "test-version")
    source = tmp_path / "original's.db"
    output = tmp_path / "purged.db"
    with duckdb.connect(str(source)) as conn:
        conn.execute("""
            CREATE TABLE Database_metadata(Key VARCHAR, Value VARCHAR);
            INSERT INTO Database_metadata VALUES ('Modules', 'Coverage'), ('Min_occurrences', '2');
            CREATE TABLE Contig(Contig_id INTEGER PRIMARY KEY, Number_of_samples INTEGER);
            INSERT INTO Contig VALUES (1, 1);
            CREATE TABLE Annotation(Contig_id INTEGER REFERENCES Contig(Contig_id), Data BLOB);
            INSERT INTO Annotation VALUES (1, from_hex('00FF0D0A'));
            CREATE INDEX annotation_index ON Annotation(Contig_id);
            CREATE VIEW Retained AS SELECT * FROM Annotation;
            CREATE TABLE Sample(Sample_id INTEGER PRIMARY KEY);
            INSERT INTO Sample VALUES (1);
            CREATE TABLE Sample_processing(Sample_id INTEGER PRIMARY KEY, State VARCHAR);
            INSERT INTO Sample_processing VALUES (1, 'complete');
            CREATE TABLE Feature_blob_chunk(Sample_id INTEGER, Data BLOB);
            INSERT INTO Feature_blob_chunk VALUES (1, from_hex('C0FFEE'));
            CREATE VIEW Explicit_coverage AS SELECT Sample_id FROM Sample;
            CREATE SCHEMA custom;
            CREATE TABLE custom."extra track" AS SELECT 12 AS score;
        """)
    purge_mapping_data(source, output, diagnose=True)
    log = capsys.readouterr().out
    assert "Copy main.Annotation completed in" in log
    assert "Skip Feature_blob_chunk (count rows only)" in log
    assert "Copy main.Feature_blob_chunk" not in log
    assert "Checkpoint output completed in" in log
    assert "Total elapsed" in log
    with duckdb.connect(str(output), read_only=True) as conn:
        assert conn.execute("SELECT hex(Data) FROM Retained").fetchone() == ("00FF0D0A",)
        assert conn.execute('SELECT * FROM custom."extra track"').fetchone() == (12,)
        assert conn.execute("SELECT * FROM Contig").fetchall() == [(1, None)]
        assert conn.execute("SELECT * FROM Sample_processing").fetchall() == []
        assert conn.execute("SELECT * FROM Feature_blob_chunk").fetchall() == []
        assert conn.execute("SELECT * FROM Database_metadata").fetchall() == [("Modules", "Coverage")]
        assert conn.execute("SELECT index_name FROM duckdb_indexes()").fetchall() == [("annotation_index",)]
        assert conn.execute("SELECT count(*) FROM duckdb_constraints() WHERE constraint_type='FOREIGN KEY'").fetchone() == (1,)
        assert ("Explicit_coverage",) not in conn.execute("SHOW TABLES").fetchall()
    with duckdb.connect(str(source), read_only=True) as conn:
        assert conn.execute("SELECT * FROM Explicit_coverage").fetchall() == [(1,)]
        assert conn.execute("SELECT hex(Data) FROM Feature_blob_chunk").fetchone() == ("C0FFEE",)


def test_failed_purge_leaves_no_partial_database(tmp_path, monkeypatch, capsys):
    source = tmp_path / "source.db"
    output = tmp_path / "output.db"
    with duckdb.connect(str(source)) as conn:
        conn.execute("CREATE TABLE Database_metadata(Key VARCHAR, Value VARCHAR)")

    def fail(_conn):
        raise RuntimeError("metadata failure")

    monkeypatch.setattr("thebigbam.database.purge_data.update_database_metadata", fail)
    with pytest.raises(RuntimeError, match="metadata failure"):
        purge_mapping_data(source, output)
    assert "[diagnose]" not in capsys.readouterr().out
    assert list(tmp_path.iterdir()) == [source]
    output.write_bytes(b"prior result")
    with pytest.raises(FileExistsError):
        purge_mapping_data(source, output)
    assert output.read_bytes() == b"prior result"
