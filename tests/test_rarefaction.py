import argparse
import csv
import math

import duckdb
import pytest

from thebigbam.database.export_data import add_export_args, run_export


@pytest.fixture
def database(tmp_path):
    db = tmp_path / "test.db"
    with duckdb.connect(str(db)) as conn:
        conn.execute("""
            CREATE TABLE Database_metadata(Key VARCHAR, Value VARCHAR);
            INSERT INTO Database_metadata VALUES ('View_mode','mag'), ('Min_aligned_fraction','0'),
                ('Min_coverage_depth','0');
            CREATE TABLE Column_scales(Feature_name VARCHAR, Column_name VARCHAR, Scale INTEGER);
            INSERT INTO Column_scales VALUES ('Coverage','Coverage_mean',10000),
                ('Coverage','Aligned_fraction_percentage',10000);
            CREATE TABLE Sample(Sample_id INTEGER,Sample_name VARCHAR, Number_of_reads BIGINT,
                Number_of_bases BIGINT, Number_of_pairs BIGINT);
            INSERT INTO Sample VALUES (3,'small',10,1000,5),(7,'library',1000,100000,500);
            CREATE TABLE Contig(Contig_id INTEGER, Contig_name VARCHAR, Contig_length INTEGER);
            INSERT INTO Contig VALUES (11,'a',1000), (8,'b',2000), (20,'uncovered',1000);
            CREATE TABLE Coverage(Contig_id INTEGER,Sample_id INTEGER,Read_count INTEGER,
                Coverage_mean INTEGER,Aligned_fraction_percentage INTEGER);
            INSERT INTO Coverage VALUES (11,7,100,100000,800000),(8,7,900,450000,1000000);
            CREATE VIEW Explicit_coverage AS SELECT Contig_name, Sample_name, Read_count,
                Coverage_mean/10000.0 AS Coverage_mean FROM Coverage JOIN Sample USING(Sample_id)
                JOIN Contig USING(Contig_id);
            CREATE TABLE MAG(MAG_id INTEGER, MAG_name VARCHAR, MAG_length INTEGER);
            INSERT INTO MAG VALUES (5,'bin',4000);
            CREATE TABLE MAG_contigs_association AS SELECT Contig_id,5 MAG_id FROM Contig;
        """)
    return db


def args(db, metric, *flags):
    parser = argparse.ArgumentParser()
    add_export_args(parser)
    return parser.parse_args(["-d", str(db), "-o", str(db.with_suffix(".tsv")), "--metric", metric, *flags])


def export(db, metric, *flags):
    command = args(db, metric, *flags)
    assert run_export(command) == 0
    with open(command.output, newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        return header, {row[0]: list(map(float, row[1:])) for row in reader}


@pytest.mark.integration
def test_seed_and_equivalent_units(database, capsys):
    flags = ("--rarefy-reads", "500", "--seed", "5")
    header, counts = export(database, "Read_count", *flags)
    assert header == ["Contig", "library"]
    assert "small" in capsys.readouterr().err
    assert sum(row[0] for row in counts.values()) == 500
    assert counts["uncovered"] == [0]
    for unit, target in [("reads", "500"), ("bases", "50000"), ("pairs", "250")]:
        assert export(database, "Read_count", f"--rarefy-{unit}", target, "--seed", "5")[1] == counts
    assert export(database, "Read_count", "--rarefy-reads", "500", "--seed", "8")[1] != counts
    bases = export(database, "Aligned_bases", *flags)[1]
    assert bases["a"][0] == counts["a"][0] * 100
    assert bases["b"][0] == counts["b"][0] * 100
    assert export(database, "Coverage_mean", "--view", "mag", *flags)[1]["bin"] == pytest.approx([12.5])
    assert export(database, "Read_count", "--view", "mag", *flags)[1]["bin"] == [500]


@pytest.mark.integration
def test_full_depth_and_thresholds(database):
    flags = ("--rarefy-reads", "1000")
    assert export(database, "Aligned_fraction_percentage", *flags)[1]["a"] == [80]
    assert export(database, "Expected_aligned_fraction", *flags)[1]["a"] == pytest.approx(
        [100 * (1 - math.exp(-0.883 * 10))]
    )
    assert export(database, "Aligned_fraction_percentage", "--view", "mag", *flags)[1]["bin"] == [70]
    with duckdb.connect(str(database)) as conn:
        conn.execute("UPDATE Database_metadata SET Value='10' WHERE Key='Min_coverage_depth'")
    assert export(database, "Read_count", "--rarefy-reads", "500")[1]["a"] == [0]
    assert export(database, "Read_count", *flags, "--min_aligned_fraction", "81")[1]["a"] == [0]
    assert export(database, "Read_count", *flags, "--min_coverage_depth", "11")[1]["a"] == [0]
    assert export(database, "Read_count", *flags)[1]["a"] == [100]


@pytest.mark.integration
def test_unmapped_and_legacy_fallback(database, capsys):
    with duckdb.connect(str(database)) as conn:
        conn.execute("DELETE FROM Coverage WHERE Contig_id=8")
        conn.execute("ALTER TABLE Sample DROP COLUMN Number_of_bases")
    counts = export(database, "Read_count", "--rarefy-reads", "500")[1]
    assert 0 < counts["a"][0] < 100
    assert "BAM-derived" in capsys.readouterr().err


@pytest.mark.parametrize("metric,flags", [
    ("Read_count", ["--rarefy-reads", "500", "--min_aligned_fraction", "29"]),
    ("Read_count", ["--rarefy-reads", "500", "--min_coverage_depth", "1"]),
    ("Read_count", ["--rarefy-reads", "500", "--min_coverage_depth", "nan"]),
    ("Read_count", ["--rarefy-reads", "1001"]),
    ("Read_count", ["--rarefy-pairs", "0"]),
    ("Read_count", ["--rarefy-bases", "100"]),
    ("Coverage_median", ["--rarefy-reads", "500"]),
    ("Read_count", ["--seed", "12"]),
])
def test_errors_before_output(database, metric, flags):
    with duckdb.connect(str(database)) as conn:
        conn.execute("UPDATE Database_metadata SET Value='30' WHERE Key='Min_aligned_fraction'")
        conn.execute("UPDATE Database_metadata SET Value='2' WHERE Key='Min_coverage_depth'")
        conn.execute("UPDATE Sample SET Number_of_bases=NULL")
    assert run_export(args(database, metric, *flags)) == 2
    assert not database.with_suffix(".tsv").exists()


def test_targets_exclusive_and_plain_export(database):
    with pytest.raises(SystemExit):
        args(database, "Read_count", "--rarefy-reads", "5", "--rarefy-pairs", "5")
    assert export(database, "Read_count")[1]["a"] == [100, 0]
    assert export(database, "Aligned_bases")[1]["a"] == [10000, 0]


@pytest.mark.integration
def test_replicate_means_and_detection(database):
    flags = ("--rarefy-reads", "1", "--seed", "17")
    single = export(database, "Read_count", *flags)
    assert export(database, "Read_count", *flags, "--replicates", "1") == single
    repeated = (*flags, "--replicates", "500")
    header, counts = export(database, "Read_count", *repeated)
    assert header == ["Contig", "library", "small"]
    assert export(database, "Read_count", *repeated)[1] == counts
    # Each draw selects exactly one mapped read in library, none in small.
    assert counts == export(database, "Detection_probability", *repeated)[1]
    assert counts["uncovered"] == [0, 0]
    assert 0.04 < counts["a"][0] < 0.16
    assert counts["a"][0] + counts["b"][0] == pytest.approx(1)
    assert export(database, "Aligned_bases", *repeated)[1]["a"] == pytest.approx([100 * counts["a"][0], 0])
    # One read gives 0.1x on a or 0.05x on b, and 0.025x on the complete MAG.
    filtered = (*repeated, "--min_coverage_depth", "0.08")
    expected = {"a": counts["a"], "b": [0, 0], "uncovered": [0, 0]}
    for metric in ("Detection_probability", "Read_count"):
        assert export(database, metric, *filtered)[1] == expected
    assert export(database, "Detection_probability", *repeated, "--view", "mag")[1]["bin"] == [1, 0]
    assert export(database, "Detection_probability", *filtered, "--view", "mag")[1]["bin"] == [0, 0]


@pytest.mark.parametrize("metric,flags", [
    ("Detection_probability", []),
    ("Read_count", ["--replicates", "1"]),
    ("Read_count", ["--rarefy-reads", "5", "--replicates", "0"]),
    ("Read_count", ["--rarefy-reads", "5", "--replicates", "-1"]),
])
def test_invalid_replicate_options(database, metric, flags):
    assert run_export(args(database, metric, *flags)) == 2
    assert not database.with_suffix(".tsv").exists()


@pytest.mark.integration
def test_standard_text_and_mag_export(database):
    with duckdb.connect(str(database)) as conn:
        conn.execute("""
            UPDATE Sample SET Sample_name='z"quote' WHERE Sample_id=3;
            UPDATE Contig SET Contig_name='a\tref' WHERE Contig_id=11;
            CREATE VIEW Explicit_phage_mechanisms AS
                SELECT 'a\tref' AS Contig_name, 'library' AS Sample_name, 'a"b\nc' AS Packaging_mechanism;
            CREATE VIEW Explicit_coverage_per_MAG AS
                SELECT 'bin' AS MAG_name, 'library' AS Sample_name, 25.0 AS Coverage_mean;
        """)
    command = args(database, "Packaging_mechanism")
    assert run_export(command) == 0
    with open(command.output, newline="") as stream:
        assert list(csv.reader(stream, delimiter="\t")) == [
            ["Contig", "library", 'z"quote'], ["a\tref", 'a"b\nc', ""], ["b", "", ""], ["uncovered", "", ""]
        ]
    assert export(database, "Aligned_bases", "--view", "mag")[1] == {"bin": [100000, 0]}


def test_output_cannot_overwrite_database(database):
    command = args(database, "Read_count")
    command.output = str(database)
    assert run_export(command) == 2
    assert export(database, "Read_count")[1]["a"] == [100, 0]


@pytest.mark.integration
@pytest.mark.parametrize("option,flags", [
    ("--diagnose", []),
    ("-diagnose", ["--rarefy-reads", "500", "--replicates", "7", "--seed", "13"]),
])
def test_export_diagnostics_leave_output_unchanged(database, capfd, option, flags):
    from thebigbam.cli import main

    output = database.with_suffix(".tsv")
    cmd = ["export", "-d", str(database), "--metric", "Read_count", "-o", str(output), *flags]
    assert main(cmd) == 0
    original = output.read_bytes()
    assert "[diagnose]" not in capfd.readouterr().err
    assert main([*cmd, option]) == 0
    log = capfd.readouterr()
    assert output.read_bytes() == original
    assert "[diagnose]" not in log.out
    for key in ("SQL", "TSV writing", "Temporary matrix", "references/s", "Process peak RSS", "Total completed"):
        assert key in log.err
    if flags:
        for key in ("Poisson fit", "7 executed", "ms/replicate", "Transpose", "24 bytes"):
            assert key in log.err
    else:
        assert "matrix construction" in log.err
        assert "Poisson" not in log.err
