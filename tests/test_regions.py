import gzip
import logging

import pytest

from bamalyze.errors import BamalyzeError
from bamalyze.regions import Region, merge_intervals, read_bed

LENGTHS = {"chr1": 1000, "chr2": 500}


def test_read_bed_parses_sorts_clips_and_names(tmp_path):
    bed = tmp_path / "t.bed"
    bed.write_text(
        "track name=x\n"
        "# comment\n"
        "\n"
        "chr1\t500\t600\tgeneB\n"
        "chr1\t100\t200\tgeneA\n"
        "chr1\t900\t2000\n"  # clipped to the contig end, gets a default name
        "chr2\t-5\t10\t\n"  # negative start clipped to 0, empty name column
        "chr2\t300\t300\tempty\n"  # zero-length: skipped
    )
    regions = read_bed(str(bed), LENGTHS)
    assert regions["chr1"] == [
        Region(100, 200, "geneA"),
        Region(500, 600, "geneB"),
        Region(900, 1000, "chr1:901-1000"),
    ]
    assert regions["chr2"] == [Region(0, 10, "chr2:1-10")]


def test_read_bed_accepts_space_separated_and_gzip(tmp_path):
    bed = tmp_path / "t.bed.gz"
    with gzip.open(bed, "wt") as fh:
        fh.write("chr1 1 5 a\n")
    assert read_bed(str(bed), LENGTHS) == {"chr1": [Region(1, 5, "a")]}


def test_read_bed_warns_about_unknown_contigs_with_chr_hint(tmp_path, caplog):
    bed = tmp_path / "t.bed"
    bed.write_text("1\t1\t5\nchr1\t1\t5\n")
    with caplog.at_level(logging.WARNING, logger="bamalyze"):
        read_bed(str(bed), LENGTHS)
    assert "1 contig(s) uit BED komen niet voor in de BAM: 1" in caplog.text
    assert "'chr'-prefix" in caplog.text


@pytest.mark.parametrize(
    ("content", "message"),
    [
        ("chr1\t1\n", "verwacht minstens 3 kolommen"),
        ("chr1\ta\t5\n", "start/end zijn geen gehele getallen"),
        ("chrX\t1\t5\n", "Geen bruikbare regio's"),
    ],
)
def test_read_bed_errors(tmp_path, content, message):
    bed = tmp_path / "t.bed"
    bed.write_text(content)
    with pytest.raises(BamalyzeError, match=message):
        read_bed(str(bed), LENGTHS)


def test_merge_intervals_merges_overlapping_and_touching():
    regions = [Region(0, 10, "a"), Region(5, 15, "b"), Region(15, 20, "c"), Region(30, 40, "d"), Region(32, 35, "e")]
    assert merge_intervals(regions) == [(0, 20), (30, 40)]


def test_merge_intervals_empty():
    assert merge_intervals([]) == []
