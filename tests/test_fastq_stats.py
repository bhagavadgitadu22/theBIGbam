import gzip
from pathlib import Path

import duckdb
import pysam
import pytest

from thebigbam.utils.read_mapping import _count_input, _input_totals, map_with_mapper


def test_fastq_counts_and_pair_validation(tmp_path):
    path = tmp_path / "interleaved.fq.gz"
    with gzip.open(path, "wt") as out:
        out.write("@read/1\nACGT\n+\nIIII\n@read/2\nGC\n+\nII\n")
    counts = _count_input(path)
    assert _input_totals([counts], True) == (2, 6, 1)
    assert _input_totals([counts], False) == (2, 6, 0)
    assert _input_totals([counts, (2, 5)], False) == (4, 11, 2)
    with pytest.raises(ValueError, match="different read counts"):
        _input_totals([counts, (1, 4)], False)
    with pytest.raises(ValueError, match="odd number"):
        _input_totals([(3, 10)], True)


@pytest.mark.integration
@pytest.mark.parametrize("circular", [False, True])
def test_original_totals_survive_unmapped_filter_and_calculate(tmp_path, circular):
    from thebigbam.database.calculating_data import calculating_all_features_parallel

    data = Path(__file__).parent
    assembly = tmp_path / "reference.fasta"
    assembly.write_bytes((data / "fasta/test_10000bp.fasta").read_bytes())
    inputs = []
    for mate in (1, 2):
        fastq = data / f"fastq/50_read_pairs_for_test_10kbp_R{mate}.fastq"
        path = tmp_path / f"r{mate}.fastq.gz"
        with gzip.open(path, "wb") as out:
            out.write(fastq.read_bytes())
            out.write(f"@unmapped/{mate}\nNNNN\n+\nIIII\n".encode())
        inputs.append(path)
    bam = tmp_path / "sample_with_MD.bam"
    map_with_mapper(2, assembly, "minimap2-sr-secondary", *inputs, bam, circular=circular)
    with pysam.AlignmentFile(bam) as alignment:
        assert "theBIGbam:fastq=102,10008,51" in alignment.header.to_dict()["CO"]
        mapped = sum(not r.is_secondary and not r.is_supplementary for r in alignment)
        assert mapped == 100
    db = tmp_path / "test.db"
    calculating_all_features_parallel(
        ["Coverage"], [str(bam)], str(db), 0, 0, 0, n_sample_cores=2, assembly_path=str(assembly)
    )
    with duckdb.connect(str(db), read_only=True) as conn:
        assert conn.execute(
            "SELECT Number_of_reads, Number_of_mapped_reads, Number_of_bases, "
            "Number_of_pairs, Circular_mapping FROM Sample"
        ).fetchall() == [(102, mapped, 10008, 51, circular)]
