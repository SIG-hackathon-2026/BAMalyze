import numpy as np
import pysam
import pytest

from bamalyze.depth import ContigTask, DepthOptions, compute_contig_depth, run_depth_analysis, window_depth
from bamalyze.regions import Region, merge_intervals
from helpers import Read


def options(**overrides):
    values = dict(thresholds=(1, 2), exclude_flags=0x704, min_mapq=0, max_depth=100, bins=10, window=1_000_000)
    values.update(overrides)
    return DepthOptions(**values)


def expected_chr1_depth(min_mapq=0, include_duplicates=False):
    """Hand-computed depth for chr1 of the ``small_bam`` fixture (see helpers.py)."""
    depth = np.zeros(100, dtype=int)
    depth[0:10] += 1  # read A
    depth[5:10] += 1  # read B, first block
    depth[15:20] += 1  # read B, after the deletion
    if include_duplicates:
        depth[50:60] += 1  # read C
    if min_mapq <= 5:
        depth[60:70] += 1  # read D
    depth[70:80] += 1  # read E (supplementary)
    return depth


def test_window_depth_matches_hand_computed_depth(small_bam):
    with pysam.AlignmentFile(str(small_bam)) as bam:
        depth, read_lengths = window_depth(bam, "chr1", 0, 100, 0x704, 0, count_reads_from=-1)
    assert depth.tolist() == expected_chr1_depth().tolist()
    # A, B (10 bases each, the deletion is not part of the read) and D; E is supplementary.
    assert sorted(read_lengths) == [10, 10, 10]


def test_window_depth_applies_filters(small_bam):
    with pysam.AlignmentFile(str(small_bam)) as bam:
        with_dups, _ = window_depth(bam, "chr1", 0, 100, 0x304, 0, -1)
        high_mapq, _ = window_depth(bam, "chr1", 0, 100, 0x704, 30, -1)
    assert with_dups.tolist() == expected_chr1_depth(include_duplicates=True).tolist()
    assert high_mapq.tolist() == expected_chr1_depth(min_mapq=30).tolist()


def test_window_depth_clips_reads_to_the_window(small_bam):
    with pysam.AlignmentFile(str(small_bam)) as bam:
        depth, read_lengths = window_depth(bam, "chr1", 8, 18, 0x704, 0, count_reads_from=8)
    assert depth.tolist() == expected_chr1_depth()[8:18].tolist()
    assert read_lengths == []  # both overlapping reads start before position 8


def test_window_depth_without_reads(small_bam):
    with pysam.AlignmentFile(str(small_bam)) as bam:
        depth, read_lengths = window_depth(bam, "chr2", 0, 50, 0x704, 0, -1)
    assert depth.tolist() == [0] * 50 and read_lengths == []


@pytest.mark.parametrize("window", [1_000_000, 7, 3])
def test_compute_contig_depth_is_independent_of_window_size(small_bam, window):
    task = ContigTask("chr1", 100, mapped_reads=5, intervals=[(0, 100)])
    with pysam.AlignmentFile(str(small_bam)) as bam:
        result = compute_contig_depth(bam, task, options(window=window))
    depth = expected_chr1_depth()

    assert result.depth_hist[:3].tolist() == np.bincount(depth, minlength=3).tolist()
    assert result.depth_sum == depth.sum()
    assert result.depth_sumsq == (depth**2).sum()
    assert result.depth_max == 2
    assert result.analysed_bp == 100
    # Every read is counted once, however many windows it spans.
    assert result.read_length_hist[10] == 3 and result.read_length_hist.sum() == 3
    # 10 bins of 10 bp
    assert result.bin_size == 10
    assert result.bin_count.tolist() == [10] * 10
    assert (result.bin_sum / result.bin_count).tolist() == depth.reshape(10, 10).mean(axis=1).tolist()


def test_compute_contig_depth_caps_histogram_but_keeps_exact_mean(bam_factory):
    reads = [Read(0, 0, "10M") for _ in range(5)]
    bam_path = bam_factory([("c", 10)], reads)
    with pysam.AlignmentFile(str(bam_path)) as bam:
        result = compute_contig_depth(bam, ContigTask("c", 10, 5, [(0, 10)]), options(max_depth=3))
    assert result.depth_hist.tolist() == [0, 0, 0, 10]
    assert result.depth_sum == 50 and result.depth_max == 5


def test_compute_contig_depth_region_statistics(small_bam):
    regions = [Region(0, 10, "a"), Region(8, 20, "b"), Region(40, 45, "empty")]
    task = ContigTask("chr1", 100, 5, merge_intervals(regions), regions)
    with pysam.AlignmentFile(str(small_bam)) as bam:
        result = compute_contig_depth(bam, task, options(window=4))
    depth = expected_chr1_depth()

    assert result.analysed_bp == 25  # [0, 20) and [40, 45)
    for j, region in enumerate(regions):
        segment = depth[region.start : region.end]
        assert result.region_sum[j] == segment.sum()
        assert result.region_min[j] == segment.min()
        assert result.region_ge[j].tolist() == [(segment >= 1).sum(), (segment >= 2).sum()]


def test_contig_without_mapped_reads_is_not_read(small_bam):
    # mapped_reads=0 skips the BAM entirely, even though chr1 has reads.
    with pysam.AlignmentFile(str(small_bam)) as bam:
        result = compute_contig_depth(bam, ContigTask("chr1", 100, 0, [(0, 100)]), options())
    assert result.depth_hist[0] == 100 and result.depth_sum == 0


@pytest.mark.parametrize("processes", [1, 2])
def test_run_depth_analysis_serial_and_parallel(small_bam, processes):
    tasks = [ContigTask("chr2", 50, 0, [(0, 50)]), ContigTask("chr1", 100, 5, [(0, 100)])]
    seen = []
    results = run_depth_analysis(
        str(small_bam), str(small_bam) + ".bai", tasks, options(), processes, on_result=lambda r: seen.append(r.name)
    )
    assert set(results) == {"chr1", "chr2"}
    assert sorted(seen) == ["chr1", "chr2"]
    assert results["chr1"].depth_sum == expected_chr1_depth().sum()
    assert results["chr2"].depth_sum == 0
    if processes == 1:
        assert seen == ["chr1", "chr2"]  # largest first
