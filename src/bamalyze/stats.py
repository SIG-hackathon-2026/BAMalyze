"""Pure statistical helpers: depth summaries, Nx metrics and histogram arithmetic.

Nothing in this module performs I/O, so every function can be unit-tested with
small hand-made inputs.
"""

import math
from collections.abc import Iterable, Sequence
from typing import Any

import numpy as np

NX_FRACTIONS: tuple[float, ...] = (0.5, 0.9)
"""Fractions used for the Nx metrics reported everywhere (N50 and N90)."""

UNIFORMITY_FRACTION = 0.2
"""Uniformity = percentage of positions with depth >= this fraction of the mean."""


def round_or_none(value: float | None, ndigits: int = 2) -> float | None:
    """Round *value*, mapping ``None``, NaN and infinities to ``None`` (JSON-safe)."""
    if value is None or (isinstance(value, float) and not math.isfinite(value)):
        return None
    return round(float(value), ndigits)


def add_padded(total: np.ndarray, part: np.ndarray) -> np.ndarray:
    """Add histogram *part* to *total*, growing *total* when *part* is longer.

    Returns the (possibly new) total array; callers must use the return value.
    """
    if part.size > total.size:
        total = np.pad(total, (0, part.size - total.size))
    total[: part.size] += part
    return total


def depth_summary(
    hist: np.ndarray,
    depth_sum: float,
    depth_sumsq: float,
    depth_max: int,
    thresholds: Sequence[int],
) -> dict[str, Any] | None:
    """Summarise a depth histogram.

    Args:
        hist: ``hist[d]`` = number of positions with depth ``d`` (last bin may be capped).
        depth_sum: Exact sum of depths over all positions (not affected by the cap).
        depth_sumsq: Exact sum of squared depths.
        depth_max: Exact maximum depth.
        thresholds: Depths for which the percentage of positions ``>=`` is reported.

    Returns:
        ``None`` for an empty histogram, otherwise a dict with ``bases``, ``mean``,
        ``median``, ``sd``, ``max``, ``pct_ge`` (one value per threshold) and ``uniformity``.
    """
    total = int(hist.sum())
    if total == 0:
        return None
    mean = depth_sum / total
    variance = max(0.0, depth_sumsq / total - mean * mean)
    median = int(np.searchsorted(np.cumsum(hist), (total + 1) / 2))
    at_least = np.cumsum(hist[::-1])[::-1]  # at_least[d] = positions with depth >= d

    def pct_at_least(depth: int) -> float:
        return 100.0 * at_least[depth] / total if depth < len(at_least) else 0.0

    uniformity_cutoff = math.ceil(UNIFORMITY_FRACTION * mean)
    return {
        "bases": total,
        "mean": mean,
        "median": median,
        "sd": math.sqrt(variance),
        "max": depth_max,
        "pct_ge": [pct_at_least(t) for t in thresholds],
        "uniformity": pct_at_least(uniformity_cutoff) if mean > 0 else 0.0,
    }


def nx_from_lengths(lengths: Iterable[int], fractions: Sequence[float] = NX_FRACTIONS) -> dict[float, tuple[int, int]]:
    """Compute Nx and Lx for a collection of sequence lengths (e.g. contigs).

    Nx is the length such that sequences of that length or longer contain at least
    ``x`` of all bases; Lx is the number of sequences needed to reach that point.

    Returns:
        ``{fraction: (nx, lx)}``; ``(0, 0)`` when there are no positive lengths.
    """
    ordered = sorted((int(x) for x in lengths if x > 0), reverse=True)
    total = sum(ordered)
    result: dict[float, tuple[int, int]] = {}
    for fraction in fractions:
        accumulated, nx, lx = 0, 0, 0
        for count, length in enumerate(ordered, 1):
            accumulated += length
            if accumulated >= fraction * total:
                nx, lx = length, count
                break
        result[fraction] = (nx, lx)
    return result


def nx_from_histogram(hist: np.ndarray, fractions: Sequence[float] = NX_FRACTIONS) -> dict[float, int]:
    """Compute Nx from a length histogram (``hist[length]`` = number of reads).

    Returns:
        ``{fraction: nx}``; all zeros for an empty histogram.
    """
    lengths = np.arange(hist.size, dtype=np.float64)
    bases = lengths * hist
    total = bases.sum()
    if total <= 0:
        return {fraction: 0 for fraction in fractions}
    bases_at_least = np.cumsum(bases[::-1])[::-1]  # bases in reads with length >= L
    result: dict[float, int] = {}
    for fraction in fractions:
        idx = np.nonzero(bases_at_least >= fraction * total)[0]
        result[fraction] = int(idx[-1]) if idx.size else 0
    return result


def read_length_stats(hist: np.ndarray) -> dict[str, Any]:
    """Summarise a read-length histogram: count, bases, mean, N50, N90, min and max."""
    n_reads = int(hist.sum())
    read_bases = float((np.arange(hist.size) * hist).sum())
    nx = nx_from_histogram(hist)
    observed = np.nonzero(hist)[0]
    return {
        "n": n_reads,
        "bases": read_bases,
        "mean": round_or_none(read_bases / n_reads, 1) if n_reads else None,
        "n50": nx[0.5],
        "n90": nx[0.9],
        "max": int(observed[-1]) if n_reads else 0,
        "min": int(observed[0]) if n_reads else 0,
    }


def assembly_stats(lengths: Sequence[int]) -> dict[str, int]:
    """Assembly-style statistics for a set of contig lengths.

    Returns:
        ``size``, ``n_contigs``, ``longest``, ``n50``, ``l50``, ``n90`` and ``l90``.
    """
    nx = nx_from_lengths(lengths)
    return {
        "size": int(sum(lengths)),
        "n_contigs": len(lengths),
        "longest": int(max(lengths)),
        "n50": nx[0.5][0],
        "l50": nx[0.5][1],
        "n90": nx[0.9][0],
        "l90": nx[0.9][1],
    }
