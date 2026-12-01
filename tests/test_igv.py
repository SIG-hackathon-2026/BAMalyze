import pysam
import pytest

from bamalyze.depth import window_depth
from bamalyze.igv import BAI_MAX_CONTIG_LENGTH, build_viewer_alignments
from helpers import Read

LIMIT = 10_000_000


def open_alignments(alignments, tmp_path):
    """Write embedded alignments to disk and open them with their own index."""
    bam = tmp_path / "viewer.bam"
    index = tmp_path / f"viewer.bam.{alignments.index_format}"
    bam.write_bytes(alignments.bam)
    index.write_bytes(alignments.index)
    return pysam.AlignmentFile(str(bam), "rb", index_filename=str(index))


def test_viewer_alignments_keep_only_the_alignment(small_bam, tmp_path):
    alignments = build_viewer_alignments(str(small_bam), str(small_bam) + ".bai", ["chr1", "chr2"], 0x704, 0, LIMIT)

    # The duplicate is filtered like in the depth calculation; the supplementary read stays.
    assert alignments.reads == 4
    assert alignments.index_format == "bai"
    assert alignments.size == len(alignments.bam) + len(alignments.index)
    with open_alignments(alignments, tmp_path) as bam:
        reads = list(bam.fetch("chr1"))
        expected = [(0, "10M"), (5, "5M5D5M"), (60, "10M"), (70, "10M")]
        assert [(r.reference_start, r.cigarstring) for r in reads] == expected
        assert all(r.query_sequence is None and r.query_qualities is None and r.get_tags() == [] for r in reads)
        assert reads[3].flag & 0x800 and reads[2].mapping_quality == 5
        assert reads[0].query_name == "read0"


def test_viewer_alignments_give_the_same_depth_as_the_source(small_bam, tmp_path):
    alignments = build_viewer_alignments(str(small_bam), str(small_bam) + ".bai", ["chr1"], 0x704, 0, LIMIT)
    with pysam.AlignmentFile(str(small_bam)) as source, open_alignments(alignments, tmp_path) as slim:
        expected, _ = window_depth(source, "chr1", 0, 100, 0x704, 0, -1)
        actual, _ = window_depth(slim, "chr1", 0, 100, 0, 0, -1)
    assert actual.tolist() == expected.tolist()


def test_viewer_alignments_follow_mapq_filter_and_contig_selection(small_bam):
    index = str(small_bam) + ".bai"
    assert build_viewer_alignments(str(small_bam), index, ["chr1"], 0x704, 10, LIMIT).reads == 3
    assert build_viewer_alignments(str(small_bam), index, ["chr2"], 0x704, 0, LIMIT).reads == 0


def test_viewer_alignments_over_the_size_limit_are_not_built(small_bam):
    assert build_viewer_alignments(str(small_bam), str(small_bam) + ".bai", ["chr1"], 0x704, 0, 100) is None


def test_long_contigs_get_a_csi_index(bam_factory, tmp_path):
    length = BAI_MAX_CONTIG_LENGTH + 10
    bam_path = tmp_path / "long.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "big", "LN": length}]}
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out:
        read = pysam.AlignedSegment(out.header)
        read.query_name, read.reference_id, read.reference_start, read.cigarstring = "r", 0, length - 100, "10M"
        read.query_sequence = "A" * 10
        out.write(read)
    pysam.index("-c", str(bam_path))
    alignments = build_viewer_alignments(str(bam_path), str(bam_path) + ".csi", ["big"], 0x704, 0, LIMIT)
    assert alignments.index_format == "csi"
    with open_alignments(alignments, tmp_path) as bam:
        assert [r.reference_start for r in bam.fetch("big", length - 200, length)] == [length - 100]


@pytest.mark.parametrize("reads", [[Read(0, 0, "4S10M2I3M")]])
def test_clipped_and_inserted_reads_without_sequence(bam_factory, tmp_path, reads):
    bam_path = bam_factory([("c", 100)], reads)
    alignments = build_viewer_alignments(str(bam_path), str(bam_path) + ".bai", ["c"], 0x704, 0, LIMIT)
    with open_alignments(alignments, tmp_path) as bam:
        (read,) = bam.fetch("c")
    assert read.cigarstring == "4S10M2I3M" and read.query_sequence is None
