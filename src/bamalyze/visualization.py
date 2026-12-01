"""Preparation of chart data for the report.

The charts themselves are drawn in the browser by the report template; this module
reduces the analysis results to the compact series those charts need.
"""

import math
from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np

from bamalyze.depth import ContigResult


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


def trim_histogram(hist: np.ndarray) -> list[int]:
    """Drop trailing empty bins from a depth histogram (keeps at least one bin)."""
    nonzero = np.nonzero(hist)[0]
    return hist[: (nonzero[-1] + 1 if nonzero.size else 1)].tolist()
