"""
The depth target of the quality score follows --target-coverage; the score
records the targets it used; unknown keys are rejected; benchmark ratios are
the fraction of the target reached, capped at 1.
"""

import json

import pytest

from baitUtils.quality_scorer import QualityScorer
from baitUtils.report_generator import InteractiveReportGenerator


STATS = {'coverage_breadth': 100.0, 'mean_depth': 20.0, 'coverage_gini': 0.1, 'coverage_cv': 0.2,
         'mapping_efficiency': 100.0}
GAPS = {'gap_percentage': 0.0, 'max_gap_size': 0, 'total_gaps': 0}


def test_default_depth_target_is_ten():
    assert QualityScorer.DEFAULT_BENCHMARKS["mean_depth"] == 10.0


def test_depth_target_follows_target_coverage():
    scorer = QualityScorer({**STATS, "mean_depth": 5.0, "coverage_gini": 0.6}, GAPS,
                           benchmarks={"mean_depth": 5.0})
    # depth half 1.0, uniformity half (1 - 0.6) / 0.8 = 0.5
    assert scorer._score_coverage_depth() == pytest.approx(0.75)
    score = scorer.calculate_quality_score()
    assert score.targets["mean_depth"] == 5.0
    assert score.to_dict()["targets"]["mean_depth"] == 5.0


@pytest.mark.parametrize("target, recommended", [(30.0, True), (5.0, False)])
def test_depth_recommendation_compares_with_the_target(target, recommended):
    scorer = QualityScorer({**STATS, "mean_depth": 12.0, "coverage_gini": 0.9}, GAPS,
                           benchmarks={"mean_depth": target})
    recs = scorer.calculate_quality_score().recommendations
    assert any("Mean coverage depth" in r for r in recs) is recommended


@pytest.mark.parametrize("kwargs, key", [({"weights": {"coverage_bredth": 0.5}}, "coverage_bredth"),
                                         ({"benchmarks": {"mean_dept": 5.0}}, "mean_dept")])
def test_unknown_keys_rejected(kwargs, key):
    with pytest.raises(ValueError, match=key):
        QualityScorer(STATS, GAPS, **kwargs)


def test_benchmark_ratios_capped():
    ratios = QualityScorer(STATS, GAPS).calculate_quality_score().benchmarks
    assert ratios == {'coverage_breadth_ratio': 1.0, 'depth_ratio': 1.0,
                      'efficiency_ratio': 1.0, 'gap_ratio': 1.0}


def test_zero_depth_target_gives_a_ratio_of_one():
    """Only an API call can give 0 (--min-coverage is positive); it must not divide by zero."""
    scorer = QualityScorer(STATS, GAPS, benchmarks={"mean_depth": 0.0})
    assert scorer.calculate_quality_score().benchmarks["depth_ratio"] == 1.0


def test_methodology_reads_the_recorded_target(tmp_path):
    quality = QualityScorer(STATS, GAPS, benchmarks={"mean_depth": 2.5}).calculate_quality_score()
    gen = InteractiveReportGenerator(coverage_stats={}, gap_analysis={}, quality_scores=quality.to_dict(),
                                     reference_analysis={}, output_dir=tmp_path)
    gen._create_methodology()
    assert "mean depth 2.5x" in gen.html_components[-1]


def test_evaluate_passes_target_coverage(dataset, tmp_path, run_cli, fake_pblat):
    out = tmp_path / "eval"
    run_cli(["evaluate", "-i", dataset["baits"], "-r", dataset["reference"], "-o", out,
             "--target-coverage", "5"])
    record = json.loads((out / "evaluation.json").read_text())
    assert record["quality_score"]["targets"]["mean_depth"] == 5.0
    assert "mean depth 5x" in (out / "coverage_evaluation_report.html").read_text()


def test_compare_passes_target_coverage(dataset, tmp_path, run_cli, fake_pblat):
    out = tmp_path / "compare"
    run_cli(["compare", "-r", dataset["reference"], "-o", out, "--target-coverage", "5",
             "--sets", f"full:{dataset['baits']}", f"subset:{dataset['baits_subset']}"])
    record = json.loads((out / "comparison.json").read_text())
    assert [s["quality_score"]["targets"]["mean_depth"] for s in record["sets"]] == [5.0, 5.0]
    html = next(out.glob("*.html")).read_text()
    assert "mean depth 5x" in html
