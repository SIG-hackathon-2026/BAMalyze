import gzip

import pytest

from bamalyze.reference import compare_with_header, fasta_gc


def test_fasta_gc_counts_acgt_only_and_is_case_insensitive(tmp_path):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">c1 description\nGGcc\nAATT\n>c2\nNNNNgA\n")
    gc, lengths = fasta_gc(str(fasta))
    # G/C = 4 + 1 = 5, A/T = 4 + 1 = 5 (N ignored)
    assert gc == pytest.approx(50.0)
    assert lengths == {"c1": 8, "c2": 6}


def test_fasta_gc_gzip_and_empty_sequence(tmp_path):
    fasta = tmp_path / "ref.fa.gz"
    with gzip.open(fasta, "wt") as fh:
        fh.write(">only_n\nNNNN\n")
    assert fasta_gc(str(fasta)) == (None, {"only_n": 4})


def test_compare_with_header():
    header = {"c1": 100, "c2": 50}
    assert compare_with_header({"c1": 100, "c2": 50}, header) is None
    assert "Geen enkele sequentienaam" in compare_with_header({"x": 1}, header)
    assert "wijkt af" in compare_with_header({"c1": 99, "c2": 50}, header)
    assert "wijkt af" in compare_with_header({"c1": 100}, header)
