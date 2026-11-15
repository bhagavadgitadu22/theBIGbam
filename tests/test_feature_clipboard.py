import duckdb
import pytest
from bokeh.models import Range1d

from thebigbam.plotting.renderers.genome_tracks import GeneMapRenderer
from thebigbam.plotting.repositories.genome_tracks import GenomeTrackRepository
from thebigbam.plotting.services.genome_tracks import AnnotationFeatureData, GeneMapData, _feature_clipboard


@pytest.fixture
def clipboard_repository():
    conn = duckdb.connect()
    conn.execute("CREATE TABLE Contig (Contig_id INTEGER, Contig_name VARCHAR)")
    conn.execute("CREATE TABLE Contig_sequence (Contig_id INTEGER, Sequence VARCHAR)")
    conn.execute("""CREATE TABLE Contig_annotation (
        Annotation_id INTEGER, Contig_id INTEGER, Start INTEGER, "End" INTEGER, Strand INTEGER,
        Nucleotide_sequence VARCHAR, Protein_sequence VARCHAR, Segments STRUCT(start INTEGER, "end" INTEGER)[]
    )""")
    conn.execute("INSERT INTO Contig VALUES (10, 'original_contig'), (20, 'missing')")
    conn.execute("INSERT INTO Contig_sequence VALUES (10, 'ATGCCCAAATTT')")
    conn.execute("""INSERT INTO Contig_annotation VALUES
        (1, 10, 1, 3, 1, NULL, NULL, NULL),
        (2, 10, 1, 9, -1, NULL, NULL, [{'start':1,'end':3}, {'start':7,'end':9}]),
        (3, 10, 1, 9, -1, 'TTTCAT', 'FH', NULL),
        (4, 20, 1, 3, 1, NULL, NULL, NULL),
        (5, 10, 10, 20, 1, NULL, NULL, NULL),
        (6, 10, 0, 3, 0, NULL, NULL, NULL)
    """)
    yield GenomeTrackRepository(conn)
    conn.close()


def test_batched_feature_sequences_respect_strand_segments_and_missing_reference(clipboard_repository):
    repository = clipboard_repository
    data = _feature_clipboard(repository.feature_clipboard([1, 2, 3, 4, 5, 6]))
    assert repository.query_count == 1
    assert data[1] == ("original_contig:1-3 (+)", "ATG", None)
    assert data[2] == ("original_contig:1-9 (-)", "TTTCAT", None)
    # Stored sequences are already oriented; do not reverse complement again.
    assert data[3] == ("original_contig:1-9 (-)", "TTTCAT", "FH")
    assert data[4] == ("missing:1-3 (+)", None, None)
    assert data[5][1] is None
    assert data[6][1] is None
    assert repository.feature_clipboard([]) == []
    assert repository.query_count == 1


def test_gene_map_clipboard_rows_follow_overlapping_features():
    features = (
        AnnotationFeatureData(8, 10, 15, -1, "gene", positions="ctg:10-15 (-)", nucleotide_sequence="TTTCAT"),
        AnnotationFeatureData(9, 1, 90, 1, "CDS", positions="ctg:1-90 (+)", protein_sequence="MK"),
        AnnotationFeatureData(10, 10, 15, -1, "gene", positions="duplicate:10-15 (-)"),
    )
    plot = GeneMapRenderer().render(GeneMapData("ctg", 100, features), 150, Range1d(1, 100))
    source = plot.renderers[0].data_source.data
    assert source["annotation_id"] == [8, 9, 10]
    assert source["positions"] == [f.positions for f in features]
    assert source["protein_sequence"] == [None, "MK", None]
    assert source["nucleotide_sequence"] == ["TTTCAT", None, None]
    assert [min(xs) for xs in source["xs"]] == [9, 0, 9]
