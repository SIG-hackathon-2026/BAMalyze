"""Preparation of chart data for the report.

The charts themselves are drawn in the browser by the report template; this module
reduces the analysis results to the compact series those charts need.
"""

import math
from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np

from bamalyze.depth import ContigResult
from bamalyze.stats import read_length_stats


def select_plot_contigs(results: Mapping[str, ContigResult], contigs: Sequence[str], max_contigs: int) -> list[str]:
    """Pick the *max_contigs* contigs with the most analysed positions, in *contigs* order."""
    largest = sorted(contigs, key=lambda contig: -results[contig].analysed_bp)[:max_contigs]
    chosen = set(largest)
    return [contig for contig in contigs if contig in chosen]


def depth_profile(result: ContigResult) -> dict[str, Any]:
    """Mean depth per bin along a contig; bins without analysed positions are ``None``."""
    with np.errstate(invalid="ignore", divide="ignore"):
        means = result.bin_sum / result.bin_count
    return {
        "binsize": result.bin_size,
        "mean": [None if not math.isfinite(v) else round(float(v), 2) for v in means],
    }


def depth_profiles(results: Mapping[str, ContigResult], contigs: Sequence[str]) -> dict[str, dict[str, Any]]:
    """Depth profiles for the given contigs, keyed by contig name."""
    return {contig: depth_profile(results[contig]) for contig in contigs}


def quality_profiles(
    results: Mapping[str, ContigResult],
    lengths: Mapping[str, int],
    contigs: Sequence[str],
    plot_contigs: Sequence[str],
    bins: int,
) -> dict[str, Any]:
    """Convert mean base error probabilities to Phred scores per interval."""
    width = max(1, math.ceil(sum(lengths[c] for c in contigs) / bins))
    genome: list[list[Any]] = []
    tracks = {}
    offset = 0
    for contig in contigs:
        result = results[contig]
        length = lengths[contig]
        if contig in plot_contigs:
            tracks[contig] = [
                [
                    i * result.bin_size,
                    min(length, (i + 1) * result.bin_size),
                    round(-10 * math.log10(total / count), 2) if count else None,
                ]
                for i, (total, count) in enumerate(zip(result.quality_error_sum, result.quality_count, strict=True))
            ]
        for i, (total, count) in enumerate(
            zip(result.genome_quality_error_sum, result.genome_quality_count, strict=True)
        ):
            start = max(offset, (offset // width + i) * width)
            end = min(offset + length, (offset // width + i + 1) * width)
            genome.append([start, end, round(-10 * math.log10(total / count), 2) if count else None, contig, offset])
        offset += length
    return {"genome": genome, "tracks": tracks, "length": offset}


def trim_histogram(hist: np.ndarray) -> list[int]:
    """Drop trailing empty bins from a depth histogram (keeps at least one bin)."""
    nonzero = np.nonzero(hist)[0]
    return hist[: (nonzero[-1] + 1 if nonzero.size else 1)].tolist()


def contig_details(results: Mapping[str, ContigResult], plot_contigs: Sequence[str]) -> dict[str, Any]:
    """Depth histogram and read-length statistics per plotted contig (for the report's contig selector)."""
    return {
        contig: {
            "hist": trim_histogram(results[contig].depth_hist),
            "reads": read_length_stats(results[contig].read_length_hist),
        }
        for contig in plot_contigs
    }
