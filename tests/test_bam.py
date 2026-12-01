import pytest

from bamalyze.bam import (
    DEFAULT_EXCLUDE_FLAGS,
    BamInfo,
    default_exclude_flags,
    describe_flags,
    find_index,
    read_bam_info,
)
from bamalyze.errors import BamalyzeError


def test_default_exclude_flags_matches_samtools_depth():
    assert DEFAULT_EXCLUDE_FLAGS == 0x704
    assert default_exclude_flags(include_duplicates=False) == 0x704
    assert default_exclude_flags(include_duplicates=True) == 0x304


def test_describe_flags():
    assert describe_flags(0x704) == ["unmapped", "secondary", "QC-fail", "duplicaten"]
    assert describe_flags(0x803) == ["supplementary", "paired", "proper pair"]
    assert describe_flags(0) == []


@pytest.mark.parametrize("index_name", ["s.bam.bai", "s.bam.csi", "s.bai", "s.csi"])
def test_find_index_next_to_bam(tmp_path, index_name):
    bam = tmp_path / "s.bam"
    bam.touch()
    (tmp_path / index_name).touch()
    assert find_index(str(bam)) == str(tmp_path / index_name)


def test_find_index_prefers_bam_bai(tmp_path):
    bam = tmp_path / "s.bam"
    for name in ("s.bai", "s.bam.bai"):
        (tmp_path / name).touch()
    assert find_index(str(bam)) == str(tmp_path / "s.bam.bai")


def test_find_index_explicit_and_missing(tmp_path):
    index = tmp_path / "custom.bai"
    index.touch()
    assert find_index("x.bam", str(index)) == str(index)
    with pytest.raises(BamalyzeError, match="Index niet gevonden"):
        find_index("x.bam", str(tmp_path / "missing.bai"))
    with pytest.raises(BamalyzeError, match="samtools index"):
        find_index(str(tmp_path / "x.bam"))


def test_read_bam_info(small_bam):
    info = read_bam_info(str(small_bam), str(small_bam) + ".bai")
    assert info.contig_lengths == {"chr1": 100, "chr2": 50}
    assert info.sort_order == "coordinate"
    assert info.mapped_reads("chr1") == 5
    assert info.mapped_reads("chr2") == 0
    assert info.mapped_reads("unknown") == 0
    assert info.total_mapped == 5
    assert info.total_unmapped == 0


def test_bam_info_totals_include_unplaced_reads():
    info = BamInfo({"a": 10}, {"a": (3, 1)}, unplaced_unmapped=4, sort_order="coordinate")
    assert info.total_mapped == 3
    assert info.total_unmapped == 5
