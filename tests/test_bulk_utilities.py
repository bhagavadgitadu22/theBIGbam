from importlib.metadata import version
from types import SimpleNamespace

import duckdb
import numpy as np
import pytest

from thebigbam.database import database_getters as getters
from thebigbam.database.add_variable import run_add_variable


@pytest.fixture
def db(tmp_path, monkeypatch):
    monkeypatch.setattr("importlib.metadata.version", lambda name: "test" if name == "thebigbam" else version(name))
    path = tmp_path / "db.duckdb"
    with duckdb.connect(str(path)) as con:
        con.execute("""
            CREATE TABLE Database_metadata(Key VARCHAR, Value VARCHAR);
            CREATE TABLE Sample(Sample_id INT PRIMARY KEY, Sample_name VARCHAR, Number_of_mapped_reads BIGINT);
            INSERT INTO Sample VALUES(1,'001',10),(2,'002',9);
            CREATE TABLE Sample_processing(Sample_id INT PRIMARY KEY);
            INSERT INTO Sample_processing VALUES(1),(2);
            CREATE TABLE Contig(Contig_id INT PRIMARY KEY, Contig_name VARCHAR, Contig_length INT, Number_of_samples INT);
            INSERT INTO Contig VALUES (1,'a',100,1),(2,'b',100,2),(3,'c',100,1);
            CREATE TABLE Coverage(Contig_id INT REFERENCES Contig(Contig_id), Sample_id INT REFERENCES Sample(Sample_id),
                Read_count INT, PRIMARY KEY(Contig_id,Sample_id));
            INSERT INTO Coverage VALUES(1,1,2),(2,1,8),(2,2,4),(3,2,5);
            CREATE TABLE Feature_blob_chunk AS SELECT Contig_id,Sample_id,'data'::BLOB AS Data FROM Coverage;
            CREATE TABLE Contig_blast_hits(Contig_id_1 INT REFERENCES Contig(Contig_id),
                Contig_id_2 INT REFERENCES Contig(Contig_id),Position1 INT,Position2 INT,Pident INT);
            INSERT INTO Contig_blast_hits VALUES(1,3,1,5,90),(3,1,2,4,98),(3,2,1,5,90);
            CREATE TABLE Phage_mechanisms(Packaging_id INT PRIMARY KEY, Contig_id INT REFERENCES Contig(Contig_id),
                Sample_id INT REFERENCES Sample(Sample_id));
            INSERT INTO Phage_mechanisms VALUES(1,1,1),(2,3,2);
            CREATE TABLE Phage_termini(Packaging_id INT REFERENCES Phage_mechanisms(Packaging_id));
            INSERT INTO Phage_termini VALUES(1),(2);
            CREATE TABLE Contig_annotation_core(Contig_id INT REFERENCES Contig(Contig_id),Annotation_id INT);
            INSERT INTO Contig_annotation_core VALUES(1,11),(2,12),(3,13);
            CREATE TABLE Annotation_segments AS SELECT Annotation_id FROM Contig_annotation_core;
            CREATE TABLE Variable(Variable_id INT PRIMARY KEY,Variable_name VARCHAR UNIQUE, Subplot VARCHAR,
                Module VARCHAR, Module_order INT, Type VARCHAR, Color VARCHAR, Alpha REAL, Fill_alpha REAL,
                Size REAL, Title VARCHAR, Help VARCHAR, Feature_table_name VARCHAR);
            INSERT INTO Variable(Variable_id,Variable_name,Module,Feature_table_name) VALUES(1,'depth','Custom','Feature_depth');
            CREATE TABLE Feature_depth AS SELECT * FROM Coverage;
        """)
    return str(path)


def mag_tables(db):
    with duckdb.connect(db) as conn:
        conn.execute("""
            CREATE TABLE MAG(MAG_id INT PRIMARY KEY,MAG_name VARCHAR,Number_of_samples INT);
            INSERT INTO MAG VALUES(1,'bin',2),(2,'keep',1);
            CREATE TABLE MAG_contigs_association(MAG_id INT REFERENCES MAG(MAG_id),Contig_id INT REFERENCES Contig(Contig_id));
            INSERT INTO MAG_contigs_association VALUES(1,1),(1,2),(2,3);
            CREATE TABLE MAG_coverage(MAG_id INT REFERENCES MAG(MAG_id),Sample_id INT);
            INSERT INTO MAG_coverage VALUES(1,1),(1,2),(2,2);
        """)


def snapshot(db):
    with duckdb.connect(db) as conn:
        assert not conn.execute("SELECT 1 FROM duckdb_schemas() WHERE schema_name='_thebigbam_removal_v1'").fetchone()
        return {t: conn.execute(f'SELECT * FROM "{t}" ORDER BY ALL').fetchall()
                for (t,) in conn.execute("SHOW TABLES").fetchall()}


@pytest.mark.parametrize("remove,name", [(getters.remove_mag, "bin"), (getters.remove_contig, "a"),
                                         (getters.remove_sample, "001")])
def test_recovery(db, monkeypatch, remove, name):
    if remove == getters.remove_mag:
        mag_tables(db)
    before = snapshot(db)

    def fail(conn):
        raise RuntimeError("injected failure")

    monkeypatch.setattr(getters, "update_database_metadata", fail)
    with pytest.raises(RuntimeError, match="injected failure"):
        remove(db, name)
    assert snapshot(db) == before


def test_remove_mag(db, capsys):
    mag_tables(db)
    getters.remove_mag(db, "bin", diagnose=True)
    assert "Save and delete Coverage" in capsys.readouterr().err
    after = snapshot(db)
    assert after["Contig"] == [(3, "c", 100, 1)]
    assert after["MAG_contigs_association"] == [(2, 3)]
    assert after["MAG_coverage"] == [(2, 2)]
    assert after["Coverage"] == after["Feature_depth"] == [(3, 2, 5)]
    assert after["Sample"] == [(1, "001", 0), (2, "002", 5)]
    assert after["Contig_blast_hits"] == []
    assert after["Phage_termini"] == [(2,)]
    assert after["Annotation_segments"] == [(13,)]


def test_remove_sample(db):
    mag_tables(db)
    getters.remove_sample(db, "001")
    after = snapshot(db)
    assert after["Sample_processing"] == [(2,)]
    assert after["MAG"] == [(1, "bin", 1), (2, "keep", 1)]
    assert after["Coverage"] == after["Feature_depth"] == [(2, 2, 4), (3, 2, 5)]
    assert [r[-1] for r in after["Contig"]] == [0, 1, 1]


@pytest.mark.integration
def test_remove_contig_updates_hits(db):
    with duckdb.connect(db) as conn:
        conn.execute("""
            INSERT INTO Variable(Variable_id,Variable_name,Module) VALUES(29,'hit_count','Genome'),(30,'hit_identity','Genome');
            CREATE TABLE Contig_blob(Contig_id INTEGER REFERENCES Contig(Contig_id),Feature_id INT, Zoom_data BLOB);
            CREATE TABLE Contig_blob_chunk(Contig_id INT, Feature_id INT, Chunk_idx INT, Data BLOB);
            INSERT INTO Contig_blob VALUES(3,29,'stale');
        """)
    getters.remove_contig(db, "a")
    after = snapshot(db)
    assert after["Contig_blast_hits"] == [(3, 2, 1, 5, 90)]
    assert [(r[0], r[1]) for r in after["Contig_blob"]] == [(3, 29), (3, 30)]
    assert after["Contig_blob"][0][2] != b"stale"


def test_variable_bulk(db, tmp_path, capsys):
    csv = tmp_path / "var.csv"
    args = SimpleNamespace(db=db, variable_name="score", type="bars", color="red", title="test",
                           csv_file=csv, force=True, diagnose=True)
    header = "Contig,Sample,First_position,Last_position,Value\n"
    csv.write_text(header + "a,001,1,2,3\na,002,1,2,4\na,002,2,3,7\nb,001,10,15,5\n")
    assert run_add_variable(args) == 0
    assert capsys.readouterr().out.count("No presence record") == 1
    before = snapshot(db)
    assert before["Feature_score"] == [(1, 1, 1, 2, 3), (2, 1, 10, 15, 5)]
    for bad in ("a,001,2,4,4", "a,001,3.1,5,2", "b,,3,4,5", "a,003,5,6,8"):
        csv.write_text(header + "a,001,1,2,3\n" + bad + "\n")
        assert run_add_variable(args) == 1
    assert snapshot(db) == before


@pytest.mark.integration
def test_cds_stats():
    from thebigbam_rs import cds_gc_means, cds_mapping_stats

    spans = [(0, 4), (2, 5)]
    depths = np.array([0., 1., 2., 4., 8.]).tobytes()
    events = [([1, 2, 4], [0.1, 0.2, 0.4])] + [([], [])] * 4
    stats = cds_mapping_stats(spans, depths, depths, events, bytes([1, 2, 0]))
    assert stats[0][:3] == (1.5, 1.5, 3)
    assert stats[1][:3] == (4, 4, 3)
    assert stats[0][3][1:3] == [(1, 0.1), (1, 0.2)]
    assert stats[1][3][0] == pytest.approx((2, 0.6))
    assert cds_gc_means(spans, [0, 1], [20., 50.], 3) == [27.5, 40.]
    assert cds_gc_means([(2, 4)], [0, 2], [3., 8.], 2) == [None]


def test_restore_interrupted_delete_before_next_removal(db):
    # Simulate process termination after the FK-dependent rows committed.
    before = snapshot(db)
    with duckdb.connect(db) as conn:
        conn.execute("""
            CREATE SCHEMA _thebigbam_removal_v1;
            CREATE TABLE _thebigbam_removal_v1.manifest AS SELECT 'Coverage' AS name, 1 AS phase;
            CREATE TABLE _thebigbam_removal_v1.Coverage AS SELECT * FROM Coverage WHERE Sample_id=1;
            DELETE FROM Coverage WHERE Sample_id=1;
        """)
    with pytest.raises(ValueError, match="Expected one"):
        getters.remove_sample(db, "missing")
    assert snapshot(db) == before


def test_diagnose_never_enters_list_output(db, capsys):
    from thebigbam.cli import main

    assert main(["list-contigs", "--diagnose", "-d", db]) == 0
    log = capsys.readouterr()
    assert log.out == "a\nb\nc\n"
    assert "[diagnose] Total completed" in log.err


def test_inspect_batch_order_and_chunk_filter(monkeypatch):
    from thebigbam.database import blob_decoder, inspect_blob

    rows = []
    monkeypatch.setattr(inspect_blob, "get_chunk_size", lambda c: 10)
    monkeypatch.setattr(inspect_blob, "get_blob_scale", lambda c, name: 1)
    monkeypatch.setattr(inspect_blob, "is_sparse_zoom_blob", lambda blob: False)
    monkeypatch.setattr(blob_decoder, "get_zoom_reference_length", lambda blob: 20)
    monkeypatch.setattr(inspect_blob, "decode_raw_chunks",
                        lambda chunks, *a, **kw: {"x": [i for i, data in chunks], "y": [data for i, data in chunks]})
    monkeypatch.setattr(inspect_blob, "_print_rows", lambda *a, **kw: rows.append((a[1], a[3], a[4])))
    with duckdb.connect() as conn:
        conn.execute("""
            CREATE TABLE Feature_blob AS SELECT 1 Contig_id, i Sample_id, 9 Feature_id,
                'zoom'::BLOB Zoom_data FROM range(34) r(i);
            CREATE TABLE Feature_blob_chunk AS SELECT Contig_id,Sample_id,Feature_id,j Chunk_idx,
                cast(cast(Sample_id AS VARCHAR) AS BLOB) AS Data FROM Feature_blob CROSS JOIN range(2) r(j);
        """)
        ids = {str(i): i for i in reversed(range(34))}
        inspect_blob._inspect_samples(conn, 1, "a", list(ids), ids, "primary_reads", 9, 11, 20, None, "", 0)
    assert rows == [(name, [1], [name.encode()]) for name in ids]


def test_variable_exact_scientific_positions(db, tmp_path, capsys):
    csv = tmp_path / "coordinates.csv"
    args = SimpleNamespace(db=db, variable_name="signal", type="bars", color="red", title="test",
                           csv_file=csv, force=True)
    header = "Contig,Sample,First_position,Last_position,Value\n"
    csv.write_text(header + "a,001,1.0,2e+01,1.25e1\nb,001,210e-1,1e2,2.5e-3\n")
    assert run_add_variable(args) == 0
    before = snapshot(db)
    assert before["Feature_signal"] == [(1, 1, 1, 20, 12.5), (2, 1, 21, 100, pytest.approx(0.0025))]
    for bad in ("1e-1", "1e-999", "1.00000000000000000000001", "NaN", "Infinity", "1e9999"):
        csv.write_text(header + f"a,001,{bad},20,3\n")
        assert run_add_variable(args) == 1
        assert "First_position" in capsys.readouterr().out
    csv.write_text(header + "a,,1,1.25e1,3\n")
    assert run_add_variable(args) == 1
    assert "Last_position" in capsys.readouterr().out
    assert snapshot(db) == before
