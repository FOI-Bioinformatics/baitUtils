"""
Tests of the block sign-flip permutation test on paired window depth used by
compare.
"""

import json
import tracemalloc
from pathlib import Path
from unittest.mock import MagicMock

import numpy as np
import pytest

from baitUtils.comparative_analyzer import OligoSetResult
from baitUtils.comparative_report_generator import ComparativeReportGenerator
from baitUtils.differential_analysis import DifferentialAnalyzer


def _set(name, arrays):
    return OligoSetResult(name, f"{name}.fa", {'per_reference': {}}, {'gaps': []}, MagicMock(),
                          coverage_arrays=arrays)


def _shifted_pair():
    """20 windows of 1000 bp; B is A + 1 in every window."""
    rng = np.random.default_rng(0)
    base = np.repeat(rng.integers(5, 60, size=20), 1000)
    return _set("A", {'chr1': base}), _set("B", {'chr1': base + 1})


def test_identical_sets_not_applicable():
    a, _ = _shifted_pair()
    r = DifferentialAnalyzer().compare_window_depth(a, a)
    assert r.mean_difference == 0 and (r.ci_low, r.ci_high) == (0, 0) and not r.test.applicable
    assert "identical depth in every window" in r.test.interpretation


def test_constant_shift_detected():
    a, b = _shifted_pair()
    r = DifferentialAnalyzer(block_windows=1).compare_window_depth(b, a)
    assert r.n_windows == 20 and r.n_blocks == 20
    assert r.mean_difference == pytest.approx(1.0) and r.test.p_value < 0.01
    assert r.test.effect_size == r.mean_difference
    assert r.fraction_set1_higher == 1.0 and r.ci_low == pytest.approx(1.0) and r.ci_high == pytest.approx(1.0)
    assert r.min_attainable_p == pytest.approx(1 / 10000)


def test_two_blocks_report_min_attainable_p():
    a, b = _shifted_pair()
    r = DifferentialAnalyzer(block_windows=10).compare_window_depth(b, a)
    assert r.n_blocks == 2 and r.min_attainable_p == 0.5 and r.test.p_value == 0.5


def test_short_last_block_is_weighted_by_its_windows():
    # windows of d: 1, 1, 4 in blocks of 2 and 1: the mean over windows is 2
    a = _set("A", {'chr1': np.zeros(3000)})
    b = _set("B", {'chr1': np.repeat([1, 1, 4], 1000)})
    r = DifferentialAnalyzer(block_windows=2).compare_window_depth(b, a)
    assert r.n_blocks == 2 and r.mean_difference == pytest.approx(2.0)
    # block sums 2 and 4: only ++ and -- reach |6|
    assert r.test.p_value == 0.5
    assert np.isnan(r.ci_low) and np.isnan(r.ci_high)          # fewer than 10 blocks


def test_short_last_block_in_the_interval():
    # 19 windows in 10 blocks, the last one short: d = 1 except 4 in the last window
    a = _set("A", {'chr1': np.zeros(19000)})
    b = _set("B", {'chr1': np.repeat([1] * 18 + [4], 1000)})
    r = DifferentialAnalyzer(block_windows=2).compare_window_depth(b, a)
    assert r.n_blocks == 10 and r.mean_difference == pytest.approx(22 / 19)
    assert r.ci_low == pytest.approx(1.0) and r.ci_high >= r.mean_difference


def test_three_blocks_no_interval_and_alpha_out_of_reach():
    a = _set("A", {'chr1': np.full(30000, 9)})
    b = _set("B", {'chr1': np.full(30000, 3)})
    r = DifferentialAnalyzer().compare_window_depth(a, b)
    assert r.n_blocks == 3 and r.min_attainable_p == 0.25 and r.test.applicable
    assert np.isnan(r.ci_low) and np.isnan(r.ci_high)
    assert r.test.interpretation == "Cannot reach alpha 0.05 with 3 blocks (smallest attainable p 0.25)"


@pytest.mark.parametrize("n_blocks, reported", [(9, False), (10, True)])
def test_interval_needs_ten_blocks(n_blocks, reported):
    a = _set("A", {'chr1': np.full(n_blocks * 1000, 2)})
    b = _set("B", {'chr1': np.full(n_blocks * 1000, 1)})
    r = DifferentialAnalyzer(block_windows=1).compare_window_depth(a, b)
    assert np.isfinite(r.ci_low) is np.bool_(reported)


def test_disjoint_references_not_applicable():
    r = DifferentialAnalyzer().compare_window_depth(_set("A", {'chr1': np.ones(3000)}),
                                                    _set("B", {'chr2': np.ones(3000)}))
    assert not r.test.applicable and "the sets share no reference" in r.test.interpretation
    assert r.n_windows == 0 and np.isnan(r.mean_difference)


def test_references_of_different_length_not_applicable():
    r = DifferentialAnalyzer().compare_window_depth(_set("A", {'chr1': np.ones(3000)}),
                                                    _set("B", {'chr1': np.ones(5000)}))
    assert not r.test.applicable and "differ in length" in r.test.interpretation
    assert np.isnan(r.mean_difference)


def _report_tables(a, b):
    analyzer = MagicMock()
    analyzer.oligo_sets = [a, b]
    da = DifferentialAnalyzer()
    generator = ComparativeReportGenerator(analyzer, Path("."), differential_analyzer=da)
    return generator._generate_statistical_analysis()


def test_report_few_blocks_and_undefined_values():
    # B has constant depth 0: the variance ratio is undefined
    a = _set("A", {'chr1': np.repeat([3, 6, 9], 10000)})
    b = _set("B", {'chr1': np.zeros(30000)})
    html = _report_tables(a, b)
    assert "Cannot reach alpha 0.05 with 3 blocks" in html and "No difference in window depth" not in html
    assert ("Interval not reported with fewer than 10 blocks: the block bootstrap interval is too "
            "narrow with few blocks.") in html
    assert "block bootstrap 95 % interval" not in html
    assert "Fraction of windows with A higher" in html
    assert "variance ratio (A / B) \u2013." in html and ">nan<" not in html and " nan" not in html


def test_report_dashes_for_sets_without_shared_reference():
    html = _report_tables(_set("A", {'chr1': np.ones(3000)}), _set("B", {'chr2': np.ones(3000)}))
    assert ">nan<" not in html and " nan" not in html


def test_one_block_not_applicable():
    short1 = _set("A", {'chr1': np.full(3000, 2)})
    short2 = _set("B", {'chr1': np.full(3000, 5)})
    r = DifferentialAnalyzer().compare_window_depth(short1, short2)
    assert r.n_windows == 3 and r.n_blocks == 1
    assert not r.test.applicable and "block" in r.test.interpretation
    assert r.mean_difference == -3 and np.isnan(r.ci_low) and np.isnan(r.ci_high)


def test_descriptive_statistics_in_summary():
    rng = np.random.default_rng(2)
    base = np.repeat(rng.integers(5, 60, size=20), 1000)
    r = DifferentialAnalyzer().compare_window_depth(_set("A", {'chr1': base * 2}), _set("B", {'chr1': base}))
    for name in ("A", "B"):
        assert r.summary_stats[name]['windows'] == 20
        assert r.summary_stats[name]['variance_ratio'] == pytest.approx(4.0)     # set1 / set2
        assert 0 < r.summary_stats[name]['ks_d'] <= 1


def test_seed_gives_identical_result():
    a, b = _shifted_pair()
    noisy = _set("C", {'chr1': a.coverage_arrays['chr1']
                       + np.repeat(np.random.default_rng(5).integers(-3, 5, size=20), 1000)})
    assert (DifferentialAnalyzer(seed=3, block_windows=1).compare_window_depth(noisy, a)
            == DifferentialAnalyzer(seed=3, block_windows=1).compare_window_depth(noisy, a))


def test_paired_by_reference_name():
    rng = np.random.default_rng(1)
    x, y = rng.integers(0, 20, 3000), rng.integers(40, 60, 3000)
    a = _set("A", {'chrX': x, 'chrY': y})
    b = _set("B", {'chrY': y, 'chrX': x})
    r = DifferentialAnalyzer().compare_window_depth(a, b)
    assert not r.test.applicable and r.mean_difference == 0


def test_result_is_computed_once():
    a, b = _shifted_pair()
    da = DifferentialAnalyzer()
    assert da.compare_window_depth(a, b) is da.compare_window_depth(a, b)


def test_many_blocks_memory():
    rng = np.random.default_rng(0)
    a = _set("A", {'chr1': rng.integers(0, 100, 10_000_000, dtype=np.int16)})
    b = _set("B", {'chr1': rng.integers(0, 100, 10_000_000, dtype=np.int16)})
    analyzer = DifferentialAnalyzer(window_size=100, block_windows=10)
    tracemalloc.start()
    try:
        r = analyzer.compare_window_depth(a, b)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert r.n_blocks == 10_000
    assert peak < 200 * 2**20


def test_compare_json_window_depth_key(dataset, tmp_path, run_cli, fake_pblat):
    out = tmp_path / "cmp"
    run_cli(["compare", "-r", dataset["reference"], "-o", out, "--threads", "1", "--plot-dpi", "50",
             "--block-windows", "1", "--seed", "7",
             "--sets", f"Full:{dataset['baits']}", f"Sub:{dataset['baits_subset']}"])
    data = json.loads((out / "comparison.json").read_text())
    window_depth = data["statistics"]["window_depth"]
    assert {"mean_difference", "ci_low", "ci_high", "n_blocks", "test"} <= set(window_depth)
    assert window_depth["n_blocks"] == 5                  # chrA 3 kb and chrB 2 kb, 1 kb windows
    assert window_depth["ci_low"] is None and window_depth["ci_high"] is None
    assert "coverage_distribution" not in data["statistics"]
    assert data["parameters"]["block_windows"] == 1 and data["parameters"]["seed"] == 7
    html = next(out.glob("*.html")).read_text()
    assert "Smallest attainable p" in html
