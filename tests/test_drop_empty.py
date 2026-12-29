import argparse

import duckdb
import pysam
import pytest

from thebigbam.database.calculating_data import add_calculate_args, run_calculate_args


def calculate(db, bam, *args):
    parser = argparse.ArgumentParser()
    add_calculate_args(parser)
    argv = ["-o", str(db), "-b", str(bam), "--min_aligned_fraction", "30", "-s", "single-short", *args]
    if "--extend" not in args:
        argv += ["-m", "coverage"]
    run_calculate_args(parser.parse_args(argv))


def make_bam(path, target, length):
    header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": name, "LN": 100} for name in ["a", "b", "c"]]}
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        read = pysam.AlignedSegment()
        read.query_name = "r"
        read.query_sequence = "A" * length
        read.reference_id = target
        read.reference_start = 0
        read.mapping_quality = 60
        read.cigarstring = f"{length}M"
        bam.write(read)
    pysam.index(str(path))


@pytest.fixture
def inputs(tmp_path):
    bams = tmp_path / "bams"
    bams.mkdir()
    make_bam(bams / "good.bam", 0, 90)
    make_bam(bams / "weak.bam", 2, 10)
    return tmp_path / "out.db", bams


def names(conn, table):
    return [row[0] for row in conn.execute(f"SELECT {table}_name FROM {table} ORDER BY 1").fetchall()]


@pytest.mark.integration
@pytest.mark.parametrize("refs,samples", [(False, False), (True, False), (False, True), (True, True)])
def test_contig_cleanup(inputs, refs, samples):
    db, bams = inputs
    gff = db.parent / "test.gff"
    gff.write_text("##gff-version 3\n" + "".join(
        f"##sequence-region {name} 1 100\n{name}\ttest\tCDS\t1\t90\t.\t+\t0\tID={name};product=protein\n"
        for name in "abc"
    ))
    args = ["-g", str(gff), "-t", "2"]
    if refs:
        args.append("--drop-empty-references")
    if samples:
        args.append("--drop-empty-samples")
    calculate(db, bams, *args)
    with duckdb.connect(str(db), read_only=True) as conn:
        assert names(conn, "Contig") == (["a"] if refs else ["a", "b", "c"])
        assert names(conn, "Sample") == (["good"] if samples else ["good", "weak"])
        assert conn.execute("SELECT COUNT(*) FROM Coverage").fetchone() == (1,)
        assert conn.execute("SELECT COUNT(*) FROM Sample_processing").fetchone() == (1 if samples else 2,)
        assert conn.execute("SELECT COUNT(*) FROM Contig_annotation_core").fetchone() == (1 if refs else 3,)
        assert conn.execute("SELECT COUNT(*) FROM Annotation_qualifier ANTI JOIN Contig_annotation_core "
                            "USING (Annotation_id)").fetchone() == (0,)


@pytest.mark.integration
@pytest.mark.parametrize("threads", ["1", "2"])
def test_mag_cleanup_preserves_unsupported_members(inputs, threads):
    db, bams = inputs
    asm = db.parent / "asm"
    asm.mkdir()
    for mag, members in [("supported", "ab"), ("empty", "c")]:
        (asm / f"{mag}.fa").write_text("".join(f">{name}\n{'A' * 100}\n" for name in members))
    calculate(db, bams, "-a", str(asm), "--view", "mag", "-t", threads,
              "--drop-empty-references", "--drop-empty-samples")
    with duckdb.connect(str(db), read_only=True) as conn:
        assert names(conn, "MAG") == ["supported"]
        assert names(conn, "Contig") == ["a", "b"]
        assert names(conn, "Sample") == ["good"]
        assert conn.execute("SELECT MAG_length, Number_of_samples FROM MAG").fetchall() == [(200, 1)]
        for table in ["MAG_contigs_association", "Contig_sequence"]:
            assert conn.execute(f"SELECT count(*) FROM {table}").fetchone() == (2,)
        assert conn.execute("SELECT count(*) FROM Contig_blob ANTI JOIN Contig USING (Contig_id)").fetchone() == (0,)


@pytest.mark.integration
def test_extend_considers_all_samples(inputs):
    db, bams = inputs
    calculate(db, bams, "-t", "1")
    with duckdb.connect(str(db)) as conn:
        conn.execute("""
            ALTER TABLE Contig ADD COLUMN Strain VARCHAR;
            INSERT INTO Contig (Contig_id,Contig_name,Contig_length)
                SELECT i+4,'unused_'||i,100 FROM range(5000) t(i);
            INSERT INTO Contig_blast_hits VALUES (1,3,1,5,1,5,90), (3,2,1,5,1,5,90);
            CREATE TABLE Contig_track(Contig_id INTEGER, Value INTEGER);
            INSERT INTO Contig_track VALUES (1,42), (3,23);
            INSERT INTO Variable (Variable_id, Variable_name, Module, Feature_table_name)
                VALUES (9999, 'track', 'Custom', 'Contig_track');
        """)
    new = db.parent / "new.bam"
    make_bam(new, 1, 90)
    calculate(db, new, "--extend", "-t", "1", "--drop-empty-references", "--drop-empty-samples")
    with duckdb.connect(str(db), read_only=True) as conn:
        assert names(conn, "Contig") == ["a", "b"]
        assert names(conn, "Sample") == ["good", "new"]
        assert conn.execute("SELECT * FROM Contig_track").fetchall() == [(1, 42)]
        assert conn.execute("SELECT COUNT(*) FROM Contig_blast_hits").fetchone() == (0,)
        assert conn.execute("SELECT COUNT(*) FROM Variable WHERE Module='Custom'").fetchone() == (1,)

    # A later BAM can support a previously dropped reference from its header.
    later = db.parent / "later.bam"
    make_bam(later, 2, 90)
    calculate(db, later, "--extend", "-t", "1", "--drop-empty-references")
    with duckdb.connect(str(db), read_only=True) as conn:
        assert names(conn, "Contig") == ["a", "b", "c"]
        assert conn.execute("SELECT Number_of_samples FROM Contig WHERE Contig_name='c'").fetchone() == (1,)


@pytest.mark.integration
def test_all_filtered(inputs):
    db, bams = inputs
    calculate(db, bams / "weak.bam", "-t", "1", "--drop-empty-references", "--drop-empty-samples")
    with duckdb.connect(str(db), read_only=True) as conn:
        assert names(conn, "Contig") == []
        assert names(conn, "Sample") == []
        assert conn.execute("SELECT * FROM Explicit_coverage").fetchall() == []
