from types import SimpleNamespace

import duckdb
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from thebigbam.database.add_variable import run_add_variable
from thebigbam.utils.add_contig_annotations import run_add_contig_annotations
from thebigbam.utils.add_contig_metadata import run_add_contig_metadata
from thebigbam.utils.add_mag_metadata import run_add_mag_metadata
from thebigbam.utils.add_sample_metadata import run_add_sample_metadata


@pytest.fixture
def args(tmp_path):
    db = str(tmp_path / "test.db")
    with duckdb.connect(db) as conn:
        conn.execute("""
            CREATE TABLE Database_metadata(Key VARCHAR, Value VARCHAR);
            INSERT INTO Database_metadata VALUES ('View_mode', 'mag');
            CREATE TABLE Sample(Sample_id INTEGER PRIMARY KEY, Sample_name VARCHAR UNIQUE,
                Number_of_reads BIGINT, Number_of_mapped_reads INTEGER, Circular_mapping BOOLEAN, tag VARCHAR);
            INSERT INTO Sample VALUES (1,'a',10,8,false,'old'),(2,'b',12,4,true,'keep');
            CREATE TABLE Contig(Contig_id INTEGER PRIMARY KEY, Contig_name VARCHAR UNIQUE, Contig_length INTEGER);
            INSERT INTO Contig VALUES (1,'a',10),(2,'b',12);
            CREATE TABLE MAG(MAG_id INTEGER PRIMARY KEY, MAG_name VARCHAR UNIQUE, MAG_length INTEGER);
            INSERT INTO MAG VALUES (1,'a',10),(2,'b',12);
            CREATE TABLE Coverage(Contig_id INTEGER REFERENCES Contig(Contig_id),
                                  Sample_id INTEGER REFERENCES Sample(Sample_id));
            INSERT INTO Coverage VALUES (1,1);
        """)
    return SimpleNamespace(db=db, csv_file=tmp_path / "in.csv", force=True)


@pytest.mark.parametrize("table,run,col", [
    ("Sample", run_add_sample_metadata, "Number_of_reads"),
    ("Contig", run_add_contig_metadata, "Contig_length"),
    ("MAG", run_add_mag_metadata, "MAG_length"),
])
def test_partial_update(args, table, run, col):
    for suffix in ["ID", "NAME"]:
        args.csv_file.write_text(f"{table},{table}_{suffix}\na,3\n")
        assert run(args) == 1
    args.csv_file.write_text(f'{table},{col.lower()},"new""column"\na,50,hello\nb,,world\nz,11,skip\n')
    args.force = False
    assert run(args) == 1
    args.force = True
    assert run(args) == 0
    with duckdb.connect(args.db) as conn:
        assert conn.execute(f'SELECT {col},"new""column" FROM {table} ORDER BY {table}_id').fetchall() == [
            (50, "hello"), (12, "world")
        ]


def test_counts_and_existing_types(args):
    args.csv_file.write_text("Sample,tag,Number_of_reads,Number_of_pairs,Number_of_bases,Circular_mapping\n"
                             "a,001,40000000,20000000,6000000000,true\n")
    assert run_add_sample_metadata(args) == 0
    with duckdb.connect(args.db) as conn:
        assert conn.execute("SELECT tag,Number_of_pairs,Number_of_bases,Circular_mapping "
                            "FROM Sample ORDER BY Sample_id").fetchall() == [
            ("001", 20000000, 6000000000, True), ("keep", None, None, True)
        ]


@pytest.mark.parametrize("csv", [
    "Number_of_reads\na,7", "Number_of_pairs\na,6", "Number_of_bases\na,-1",
    "Number_of_reads\na,12.5", "tag\na,x\na,y", "tag,TAG\na,x,y",
    "newcol,Circular_mapping\na,x,true\nb,y,invalid",
])
def test_rejected_import_leaves_no_changes(args, csv):
    args.csv_file.write_text("Sample," + csv + "\n")
    assert run_add_sample_metadata(args) == 1
    with duckdb.connect(args.db) as conn:
        assert conn.execute("SELECT * FROM Sample ORDER BY Sample_id").fetchall() == [
            (1, "a", 10, 8, False, "old"), (2, "b", 12, 4, True, "keep")
        ]


def test_variable_replacement(args):
    with duckdb.connect(args.db) as conn:
        conn.execute("""
            CREATE TABLE Variable(Variable_id INTEGER PRIMARY KEY, Variable_name VARCHAR UNIQUE, Subplot VARCHAR,
                Module VARCHAR, Module_order INTEGER, Type VARCHAR, Color VARCHAR, Alpha REAL, Fill_alpha REAL,
                Size REAL, Title VARCHAR, Help VARCHAR, Feature_table_name VARCHAR);
            INSERT INTO Variable(Variable_id,Variable_name,Module,Feature_table_name)
                VALUES (1,'coverage','Coverage','Feature_blob');
            CREATE TABLE Feature_blob(value INTEGER);
            INSERT INTO Feature_blob VALUES (42);
        """)
    args.type, args.color, args.title = "bars", "blue", "test"
    header = "Contig,Sample,First_position,Last_position,Value\n"
    args.csv_file.write_text(header + "a,,1,2,5\n")
    args.variable_name = "coverage"
    assert run_add_variable(args) == 1
    args.variable_name = "custom"
    assert run_add_variable(args) == 0
    args.csv_file.write_text(header + "a,,1,20,6\n")
    assert run_add_variable(args) == 1
    with duckdb.connect(args.db) as conn:
        assert conn.execute("SELECT * FROM Feature_blob").fetchall() == [(42,)]
        assert conn.execute("SELECT Value FROM Contig_custom").fetchall() == [(5,)]
    args.csv_file.write_text(header + "a,,1,2,6\n")
    assert run_add_variable(args) == 0
    with duckdb.connect(args.db) as conn:
        assert conn.execute("SELECT Value FROM Contig_custom").fetchall() == [(6,)]


@pytest.mark.parametrize("force", [False, True])
def test_gff_structural_qualifiers(tmp_path, force):
    source = tmp_path / "a.gff"
    source.write_text("a\tx\tCDS\t1\t3\t.\t+\t0\tID=x;Parent=y;Derives_from=z;locus-tag=l;product=p\n")
    args = SimpleNamespace(genbank=str(source), csv_file=tmp_path / "in.csv", output=tmp_path / "out.gff",
                           match_by="feature_type", prefix="", force=force, keep_multiple=not force)
    for col in ["ID", "Parent", "Derives_from", "locus_tag", "locus-tag"]:
        args.csv_file.write_text(f"feature_type,{col}\nCDS,new\n")
        assert run_add_contig_annotations(args) == 1
        assert not args.output.exists()
    args.match_by = "ID"
    args.csv_file.write_text("ID,product\nx,new\n")
    assert run_add_contig_annotations(args) == 0
    assert ("product=new" if force else "product=p^new") in args.output.read_text()


def test_genbank_gene_fallback(tmp_path):
    record = SeqRecord(Seq("ATG"), id="seq", annotations={"molecule_type": "DNA"})
    feature = SeqFeature(SimpleLocation(0, 3), type="CDS", qualifiers={"gene": ["old"]})
    record.features.append(feature)
    args = SimpleNamespace(genbank=str(tmp_path / "in.gb"), csv_file=tmp_path / "in.csv",
                           output=tmp_path / "out.gb", match_by="feature_type", prefix="", force=True,
                           keep_multiple=False)
    args.csv_file.write_text("feature_type,gene\nCDS,new\n")
    SeqIO.write(record, args.genbank, "genbank")
    assert run_add_contig_annotations(args) == 1
    feature.qualifiers["locus_tag"] = ["tag"]
    SeqIO.write(record, args.genbank, "genbank")
    assert run_add_contig_annotations(args) == 0
    assert SeqIO.read(args.output, "genbank").features[0].qualifiers["gene"] == ["new"]
