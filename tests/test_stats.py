import math

import numpy as np
import pytest

from bamalyze.stats import (
    add_padded,
    assembly_stats,
    depth_summary,
    nx_from_histogram,
    nx_from_lengths,
    read_length_stats,
    round_or_none,
)


def test_round_or_none_handles_missing_and_non_finite_values():
    assert round_or_none(None) is None
    assert round_or_none(float("nan")) is None
    assert round_or_none(float("inf")) is None
    assert round_or_none(1.23456) == 1.23
    assert round_or_none(1.25, 1) == 1.2  # banker's rounding, same as round()
    assert round_or_none(np.float64(2.5), 0) == 2.0


def test_add_padded_grows_the_total():
    total = add_padded(np.array([1, 1]), np.array([0, 1, 5]))
    assert total.tolist() == [1, 2, 5]
    assert add_padded(np.array([1, 1, 1]), np.array([2])).tolist() == [3, 1, 1]


def test_depth_summary_of_a_known_distribution():
    depths = np.array([0, 0, 1, 2, 2, 3, 10, 10])
    hist = np.bincount(depths, minlength=12)
    summary = depth_summary(hist, depths.sum(), float((depths**2).sum()), int(depths.max()), [1, 2, 10, 11])

    assert summary["bases"] == 8
    assert summary["mean"] == pytest.approx(3.5)
    assert summary["median"] == 2
    assert summary["sd"] == pytest.approx(np.std(depths))
    assert summary["max"] == 10
    assert summary["pct_ge"] == pytest.approx([75.0, 62.5, 25.0, 0.0])
    # uniformity: depth >= ceil(0.2 * 3.5) = 1
    assert summary["uniformity"] == pytest.approx(75.0)


def test_depth_summary_threshold_beyond_histogram_is_zero_percent():
    hist = np.array([0, 4])
    assert depth_summary(hist, 4, 4, 1, [50])["pct_ge"] == [0.0]


def test_depth_summary_of_empty_histogram_is_none():
    assert depth_summary(np.zeros(5, dtype=int), 0, 0, 0, [1]) is None


def test_depth_summary_all_zero_depth_has_zero_uniformity():
    summary = depth_summary(np.array([5]), 0.0, 0.0, 0, [1])
    assert summary["mean"] == 0
    assert summary["uniformity"] == 0.0


def test_nx_from_lengths():
    # total 100: 40 -> 40%, 40+30 -> 70% (N50=30, L50=2), +20 -> 90% (N90=20, L90=3)
    result = nx_from_lengths([10, 30, 20, 40])
    assert result[0.5] == (30, 2)
    assert result[0.9] == (20, 3)


def test_nx_from_lengths_ignores_non_positive_and_handles_empty():
    assert nx_from_lengths([0, -5, 7])[0.5] == (7, 1)
    assert nx_from_lengths([])[0.5] == (0, 0)


def test_nx_from_histogram_matches_lengths_version():
    lengths = [150, 150, 1000, 5000, 5000, 12000, 300]
    hist = np.bincount(lengths)
    expected = nx_from_lengths(lengths)
    result = nx_from_histogram(hist)
    assert result[0.5] == expected[0.5][0]
    assert result[0.9] == expected[0.9][0]


def test_nx_from_empty_histogram():
    assert nx_from_histogram(np.zeros(3)) == {0.5: 0, 0.9: 0}


def test_read_length_stats():
    stats = read_length_stats(np.bincount([100, 100, 300]))
    # 500 bases: the 300 bp read alone holds >= 50% (N50 = 300); 90% needs the 100 bp reads too.
    assert stats == {"n": 3, "bases": 500.0, "mean": 166.7, "n50": 300, "n90": 100, "max": 300, "min": 100}


def test_read_length_stats_without_reads():
    stats = read_length_stats(np.zeros(1, dtype=int))
    assert stats["n"] == 0 and stats["mean"] is None and stats["max"] == 0 and stats["min"] == 0


def test_assembly_stats():
    stats = assembly_stats([10, 30, 20, 40])
    assert stats == {"size": 100, "n_contigs": 4, "longest": 40, "n50": 30, "l50": 2, "n90": 20, "l90": 3}
    assert not math.isnan(stats["size"])
