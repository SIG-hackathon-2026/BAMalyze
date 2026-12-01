import numpy as np

from bamalyze.depth import ContigResult
from bamalyze.visualization import depth_profile, depth_profiles, select_plot_contigs, trim_histogram


def make_result(name, analysed_bp, bin_sum=(0.0,), bin_count=(1,)):
    empty = np.zeros(0)
    return ContigResult(
        name=name,
        depth_hist=np.array([analysed_bp]),
        depth_sum=0.0,
        depth_sumsq=0.0,
        depth_max=0,
        bin_size=10,
        bin_sum=np.array(bin_sum, dtype=float),
        bin_count=np.array(bin_count),
        region_sum=empty,
        region_min=empty,
        region_ge=empty,
        read_length_hist=np.zeros(1, dtype=int),
    )


def test_select_plot_contigs_keeps_largest_in_original_order():
    results = {"a": make_result("a", 10), "b": make_result("b", 30), "c": make_result("c", 20)}
    assert select_plot_contigs(results, ["a", "b", "c"], 2) == ["b", "c"]
    assert select_plot_contigs(results, ["c", "b", "a"], 2) == ["c", "b"]
    assert select_plot_contigs(results, ["a", "b", "c"], 10) == ["a", "b", "c"]


def test_depth_profile_marks_empty_bins_as_none():
    profile = depth_profile(make_result("a", 3, bin_sum=[10.0, 0.0, 5.0], bin_count=[4, 0, 3]))
    assert profile == {"binsize": 10, "mean": [2.5, None, 1.67]}


def test_depth_profiles_only_for_requested_contigs():
    results = {"a": make_result("a", 1), "b": make_result("b", 1)}
    assert list(depth_profiles(results, ["b"])) == ["b"]


def test_trim_histogram():
    assert trim_histogram(np.array([3, 0, 2, 0, 0])) == [3, 0, 2]
    assert trim_histogram(np.zeros(4, dtype=int)) == [0]
