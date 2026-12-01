"""Per-base sequencing depth calculation.

Depth is computed like ``samtools depth -a``: a read contributes to every position
covered by one of its aligned blocks (CIGAR ``M``/``=``/``X``); deletions and
skipped regions (``D``/``N``) do not count.

Contigs are processed window by window so memory use is bounded by ``window``,
and contigs can be processed in parallel worker processes. Per contig, the result
is a compact :class:`ContigResult` (histograms and sums), never the full depth array.
"""

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from multiprocessing import Pool

import numpy as np
import pysam

from bamalyze.bam import FLAG_SUPPLEMENTARY
from bamalyze.regions import Region
from bamalyze.stats import add_padded

_ERROR_PROBABILITIES = np.power(10.0, -np.arange(255) / 10.0)


@dataclass(frozen=True)
class DepthOptions:
    """Settings that control the depth calculation.

    Attributes:
        thresholds: Depths for which per-region coverage percentages are counted.
        exclude_flags: Reads with any of these SAM flag bits set are ignored.
        min_mapq: Reads with a lower mapping quality are ignored.
        max_depth: Depths above this value share the last histogram bin.
        bins: Target number of bins per contig for the depth profile.
        window: Number of positions processed at once (bounds memory use).
    """

    thresholds: tuple[int, ...]
    exclude_flags: int
    min_mapq: int
    max_depth: int
    bins: int
    window: int


@dataclass(frozen=True)
class ContigTask:
    """The work for one contig.

    Attributes:
        name: Contig name.
        length: Contig length.
        mapped_reads: Mapped reads according to the index; 0 skips reading entirely.
        intervals: Disjoint, sorted intervals to analyse (the whole contig, or merged BED regions).
        regions: Original BED regions (sorted by start) for per-region statistics; may be empty.
    """

    name: str
    length: int
    mapped_reads: int
    intervals: list[tuple[int, int]]
    regions: list[Region] = field(default_factory=list)
    genome_offset: int = 0
    genome_bin_size: int = 0

    @property
    def target_bp(self) -> int:
        """Number of positions that will be analysed."""
        return sum(end - start for start, end in self.intervals)


@dataclass
class ContigResult:
    """Aggregated depth results for one contig.

    Attributes:
        name: Contig name.
        depth_hist: ``depth_hist[d]`` = analysed positions with depth ``d`` (capped at ``max_depth``).
        depth_sum: Exact sum of depths.
        depth_sumsq: Exact sum of squared depths.
        depth_max: Exact maximum depth.
        bin_size: Width of the profile bins in bp.
        bin_sum: Sum of depths per profile bin.
        bin_count: Number of analysed positions per profile bin.
        region_sum: Sum of depths per BED region.
        region_min: Minimum depth per BED region.
        region_ge: Positions with depth >= each threshold, per BED region (regions x thresholds).
        read_length_hist: ``read_length_hist[L]`` = reads of length ``L`` starting on this contig.
    """

    name: str
    depth_hist: np.ndarray
    depth_sum: float
    depth_sumsq: float
    depth_max: int
    bin_size: int
    bin_sum: np.ndarray
    bin_count: np.ndarray
    region_sum: np.ndarray
    region_min: np.ndarray
    region_ge: np.ndarray
    read_length_hist: np.ndarray
    quality_error_sum: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=np.float64))
    quality_count: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=np.int64))
    genome_quality_error_sum: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=np.float64))
    genome_quality_count: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=np.int64))

    @property
    def analysed_bp(self) -> int:
        """Number of positions that were analysed."""
        return int(self.depth_hist.sum())


def window_depth(
    bam: pysam.AlignmentFile,
    contig: str,
    start: int,
    end: int,
    exclude_flags: int,
    min_mapq: int,
    count_reads_from: int,
    quality_bins: tuple[int, int, int, np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None = None,
) -> tuple[np.ndarray, list[int]]:
    """Compute the depth for every position in ``[start, end)`` of *contig*.

    Read lengths are collected for reads that start at or after *count_reads_from*,
    so a read spanning several windows is counted once. Supplementary alignments are
    not counted as reads (their bases still contribute to depth).

    Returns:
        The depth array (length ``end - start``) and the list of collected read lengths.
    """
    size = end - start
    block_starts: list[int] = []
    block_ends: list[int] = []
    read_lengths: list[int] = []
    for read in bam.fetch(contig, start, end):
        if read.flag & exclude_flags or read.mapping_quality < min_mapq:
            continue
        if read.reference_start >= count_reads_from and not read.flag & FLAG_SUPPLEMENTARY:
            read_lengths.append(read.infer_read_length() or 0)
        if quality_bins is not None and read.query_qualities is not None:
            bin_size, genome_bin_size, offset, sums, counts, genome_sums, genome_counts = quality_bins
            qualities = np.asarray(read.query_qualities, dtype=np.int64)
            missing_qualities = bool(np.any(qualities == 255))
            ref, query = read.reference_start, 0
            for op, length in read.cigartuples or ():
                if op in (0, 7, 8):
                    left, right = max(ref, start), min(ref + length, end)
                    if left < right:
                        for width, shift, target_sum, target_count in (
                            (bin_size, 0, sums, counts),
                            (genome_bin_size, offset, genome_sums, genome_counts),
                        ):
                            pos = left
                            while pos < right:
                                stop = min(right, ((pos + shift) // width + 1) * width - shift)
                                index = (pos + shift) // width - shift // width
                                scores = qualities[query + pos - ref : query + stop - ref]
                                if missing_qualities:
                                    scores = scores[scores != 255]
                                target_sum[index] += _ERROR_PROBABILITIES[scores].sum()
                                target_count[index] += len(scores)
                                pos = stop
                if op in (0, 1, 4, 7, 8):
                    query += length
                if op in (0, 2, 3, 7, 8):
                    ref += length
        for block_start, block_end in read.get_blocks():
            if block_end <= start or block_start >= end:
                continue
            block_starts.append(block_start if block_start > start else start)
            block_ends.append(block_end if block_end < end else end)
    if not block_starts:
        return np.zeros(size, dtype=np.int64), read_lengths
    # Difference array: +1 where a block starts, -1 where it ends; the running sum is the depth.
    diff = np.bincount(np.asarray(block_starts, dtype=np.int64) - start, minlength=size + 1) - np.bincount(
        np.asarray(block_ends, dtype=np.int64) - start, minlength=size + 1
    )
    return np.cumsum(diff[:size]), read_lengths


def compute_contig_depth(bam: pysam.AlignmentFile, task: ContigTask, options: DepthOptions) -> ContigResult:
    """Compute all depth aggregates for one contig using an open BAM file."""
    thresholds = options.thresholds
    depth_hist = np.zeros(options.max_depth + 1, dtype=np.int64)
    bin_size = max(1, math.ceil(task.length / options.bins))
    n_bins = math.ceil(task.length / bin_size)
    bin_sum = np.zeros(n_bins, dtype=np.float64)
    bin_count = np.zeros(n_bins, dtype=np.int64)
    quality_error_sum = np.zeros(n_bins, dtype=np.float64)
    quality_count = np.zeros(n_bins, dtype=np.int64)
    genome_bin_size = task.genome_bin_size or bin_size
    genome_n = (task.genome_offset + task.length - 1) // genome_bin_size - task.genome_offset // genome_bin_size + 1
    genome_quality_error_sum = np.zeros(genome_n, dtype=np.float64)
    genome_quality_count = np.zeros(genome_n, dtype=np.int64)
    depth_sum = depth_sumsq = 0.0
    depth_max = 0
    read_length_hist = np.zeros(1, dtype=np.int64)

    regions = task.regions
    n_regions = len(regions)
    region_sum = np.zeros(n_regions, dtype=np.float64)
    region_min = np.full(n_regions, np.iinfo(np.int64).max, dtype=np.int64)
    region_ge = np.zeros((n_regions, len(thresholds)), dtype=np.int64)
    region_starts = [region.start for region in regions]

    for interval_start, interval_end in task.intervals:
        # Regions inside this merged interval form a contiguous slice of the sorted list.
        first = np.searchsorted(region_starts, interval_start, side="left") if n_regions else 0
        last = np.searchsorted(region_starts, interval_end, side="left") if n_regions else 0
        for win_start in range(interval_start, interval_end, options.window):
            win_end = min(win_start + options.window, interval_end)
            if task.mapped_reads == 0:
                depth = np.zeros(win_end - win_start, dtype=np.int64)
            else:
                count_reads_from = -1 if win_start == interval_start else win_start
                depth, read_lengths = window_depth(
                    bam,
                    task.name,
                    win_start,
                    win_end,
                    options.exclude_flags,
                    options.min_mapq,
                    count_reads_from,
                    (
                        bin_size,
                        genome_bin_size,
                        task.genome_offset,
                        quality_error_sum,
                        quality_count,
                        genome_quality_error_sum,
                        genome_quality_count,
                    ),
                )
                if read_lengths:
                    read_length_hist = add_padded(
                        read_length_hist, np.bincount(np.asarray(read_lengths, dtype=np.int64))
                    )

            depth_hist += np.bincount(np.minimum(depth, options.max_depth), minlength=options.max_depth + 1)
            depth_float = depth.astype(np.float64)
            depth_sum += depth_float.sum()
            depth_sumsq += np.dot(depth_float, depth_float)
            if depth.size:
                depth_max = max(depth_max, int(depth.max()))

            first_bin, last_bin = win_start // bin_size, (win_end - 1) // bin_size
            bin_index = np.arange(win_start, win_end, dtype=np.int64) // bin_size - first_bin
            n_window_bins = last_bin - first_bin + 1
            bin_sum[first_bin : last_bin + 1] += np.bincount(bin_index, weights=depth_float, minlength=n_window_bins)
            bin_count[first_bin : last_bin + 1] += np.bincount(bin_index, minlength=n_window_bins)

            for j in range(first, last):
                region = regions[j]
                if region.end <= win_start or region.start >= win_end:
                    continue
                segment = depth[max(region.start, win_start) - win_start : min(region.end, win_end) - win_start]
                region_sum[j] += segment.sum()
                region_min[j] = min(region_min[j], int(segment.min()))
                for k, threshold in enumerate(thresholds):
                    region_ge[j, k] += int(np.count_nonzero(segment >= threshold))

    return ContigResult(
        name=task.name,
        depth_hist=depth_hist,
        depth_sum=depth_sum,
        depth_sumsq=depth_sumsq,
        depth_max=depth_max,
        bin_size=bin_size,
        bin_sum=bin_sum,
        bin_count=bin_count,
        region_sum=region_sum,
        region_min=region_min,
        region_ge=region_ge,
        read_length_hist=read_length_hist,
        quality_error_sum=quality_error_sum,
        quality_count=quality_count,
        genome_quality_error_sum=genome_quality_error_sum,
        genome_quality_count=genome_quality_count,
    )


# --------------------------------------------------------------------------- #
# Execution (serial or with a process pool)
# --------------------------------------------------------------------------- #
# Each worker process opens the BAM once and keeps it here; pysam file handles
# cannot be shared between processes.
_worker_state: dict[str, object] = {}


def _init_worker(bam_path: str, index_path: str, options: DepthOptions) -> None:
    _worker_state["bam"] = pysam.AlignmentFile(bam_path, "rb", index_filename=index_path)
    _worker_state["options"] = options


def _run_task(task: ContigTask) -> ContigResult:
    return compute_contig_depth(_worker_state["bam"], task, _worker_state["options"])  # type: ignore[arg-type]


def run_depth_analysis(
    bam_path: str,
    index_path: str,
    tasks: Sequence[ContigTask],
    options: DepthOptions,
    processes: int = 1,
    on_result: Callable[[ContigResult], None] | None = None,
) -> dict[str, ContigResult]:
    """Compute depth for all *tasks*, largest first.

    Args:
        bam_path: Path to the BAM file.
        index_path: Path to its index.
        tasks: One task per contig.
        options: Depth calculation settings.
        processes: Number of worker processes; 1 runs in the current process.
        on_result: Called with each result as soon as it is available (e.g. for progress).

    Returns:
        Contig name -> result.
    """
    ordered = sorted(tasks, key=lambda task: -task.target_bp)
    results: dict[str, ContigResult] = {}

    def collect(result: ContigResult) -> None:
        results[result.name] = result
        if on_result is not None:
            on_result(result)

    if processes > 1:
        with Pool(processes, initializer=_init_worker, initargs=(bam_path, index_path, options)) as pool:
            for result in pool.imap_unordered(_run_task, ordered):
                collect(result)
    else:
        with pysam.AlignmentFile(bam_path, "rb", index_filename=index_path) as bam:
            for task in ordered:
                collect(compute_contig_depth(bam, task, options))
    return results
