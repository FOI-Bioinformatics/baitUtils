"""Coverage at several identity levels (evaluate --identity-tiers).

Expected values from the fixture in conftest.py: 39 baits pass >= 90 % and
100 bp (38 tiles and G_00, all at 100 % identity), L_00 is at 83.3 %. Covered
bases are 2640 + 1920 = 4560 of 5000 with or without L_00, which lies inside
tiled sequence; summed depth is 39 * 120 = 4680, or 40 * 120 = 4800 with L_00.
"""

import json

import numpy as np
import pytest

from baitUtils.coverage_engine import breadth_by_identity
from baitUtils.coverage_stats import CoverageAnalyzer
from baitUtils.mapping_utils import parse_alignments
from baitUtils.sequence_features import encode

from .conftest import _psl_row, _write_fasta


def _inputs(dataset):
    hits = [h for h in parse_alignments(dataset["psl"]) if h.aligned_length >= 100]
    lengths = {k: len(v) for k, v in dataset["reference_seqs"].items()}
    n_masks = {k: encode(v) == 4 for k, v in dataset["reference_seqs"].items()}
    return hits, lengths, n_masks


def _evaluate(run_cli, dataset, out, *extra):
    run_cli(["evaluate", "-i", dataset["baits"], "-r", dataset["reference"], "-o", out,
             "--no-interactive-plots", "--no-benchmarking", "--plot-dpi", "50", *extra])
    return json.loads((out / "evaluation.json").read_text())


def test_tiers_on_fixture(dataset):
    hits, lengths, n_masks = _inputs(dataset)
    rows = breadth_by_identity(hits, lengths, n_masks, [80, 95])

    assert [r["min_identity"] for r in rows] == [95, 80]
    assert [r["hits"] for r in rows] == [39, 40]
    assert [r["baits"] for r in rows] == [39, 40]
    for row in rows:
        assert row["coverage_breadth"] == pytest.approx(100 * 4560 / 5000)
        assert row["coverage_breadth_non_n"] == pytest.approx(100 * 4560 / 5000)
    assert rows[0]["mean_depth"] == pytest.approx(4680 / 5000)
    assert rows[1]["mean_depth"] == pytest.approx(4800 / 5000)


def test_tiers_min_coverage_and_n_bases(dataset):
    hits, lengths, n_masks = _inputs(dataset)
    # mask the first 100 (covered) bases of chrA as N
    n_masks["chrA"] = n_masks["chrA"].copy()
    n_masks["chrA"][:100] = True

    row, = breadth_by_identity(hits, lengths, n_masks, [95])
    assert row["coverage_breadth"] == pytest.approx(100 * 4560 / 5000)
    assert row["coverage_breadth_non_n"] == pytest.approx(100 * 4460 / 4900)

    # depth >= 2 only where G_00 overlaps the chrB tiles: two 60 bp blocks
    row, = breadth_by_identity(hits, lengths, n_masks, [95], min_coverage=2)
    assert row["coverage_breadth"] == pytest.approx(100 * 120 / 5000)


def test_max_hits_exclusion_applies_to_every_tier(tmp_path):
    reference = tmp_path / "ref.fa"
    _write_fasta(reference, [("chr", "A" * 1000)])
    rows = [
        _psl_row(120, 0, "+", name, 120, 0, 120, "chr", 1000, start, start + 120, [(120, 0, start)])
        for name, start in (("multi", 0), ("multi", 200), ("single", 400))
    ]
    psl = tmp_path / "hits.psl"
    psl.write_text("\n".join(rows) + "\n")

    stats = CoverageAnalyzer(psl, reference, max_hits=1, identity_tiers=[95, 80]).analyze()

    assert [r["baits"] for r in stats["coverage_by_identity"]] == [1, 1]
    assert [r["hits"] for r in stats["coverage_by_identity"]] == [1, 1]


@pytest.mark.parametrize("min_coverage", [1, 2])
def test_tier_at_min_identity_matches_main_statistics(dataset, min_coverage):
    stats = CoverageAnalyzer(dataset["psl"], dataset["reference"], min_identity=90,
                             min_coverage=min_coverage, identity_tiers=[90]).analyze()
    row, = stats["coverage_by_identity"]
    assert row["min_identity"] == 90
    assert row["coverage_breadth"] == pytest.approx(stats["coverage_breadth"])
    assert row["mean_depth"] == pytest.approx(stats["mean_depth"])


def test_analyzer_without_tiers_gives_empty_list(dataset):
    stats = CoverageAnalyzer(dataset["psl"], dataset["reference"]).analyze()
    assert stats["coverage_by_identity"] == []


def test_main_statistics_unchanged_by_tiers(dataset, tmp_path, run_cli, fake_pblat):
    plain = _evaluate(run_cli, dataset, tmp_path / "plain")
    tiered = _evaluate(run_cli, dataset, tmp_path / "tiered", "--identity-tiers", "95", "80")

    for key in ("coverage_breadth", "mean_depth", "total_mappings"):
        assert tiered["coverage_stats"][key] == plain["coverage_stats"][key]
    assert tiered["quality_score"]["overall_score"] == plain["quality_score"]["overall_score"]
    assert plain["coverage_stats"]["coverage_by_identity"] == []
    assert [r["baits"] for r in tiered["coverage_stats"]["coverage_by_identity"]] == [39, 40]


@pytest.mark.parametrize("extra, expected", [
    ([], 90.0),
    (["--identity-tiers", "95", "80"], 80.0),
    (["--identity-tiers", "95"], 90.0),
])
def test_mapper_identity_lowered_to_lowest_tier(dataset, tmp_path, run_cli, fake_pblat,
                                                monkeypatch, extra, expected):
    import baitUtils.evaluate as evaluate

    seen = []
    original = evaluate.run_mapper

    def capture(*args, **kwargs):
        seen.append(kwargs["min_identity"])
        return original(*args, **kwargs)

    monkeypatch.setattr(evaluate, "run_mapper", capture)
    _evaluate(run_cli, dataset, tmp_path / "out", "--min-identity", "90",
              "--no-html-report", *extra)
    assert seen == [expected]


def test_reports_state_lower_bound(dataset, tmp_path, run_cli, fake_pblat):
    out = tmp_path / "tiered"
    _evaluate(run_cli, dataset, out, "--identity-tiers", "95", "80")

    text = (out / "coverage_statistics.txt").read_text()
    assert "Coverage by minimum identity" in text
    assert "Tiers below the mapper's sensitivity are lower bounds." in text

    html = (out / "coverage_evaluation_report.html").read_text()
    section = html.index('<section class="section" id="identity">')
    assert html.index('<section class="section" id="coverage">') < section
    assert section < html.index('<section class="section" id="references">')
    assert "lower bounds" in html[section:]


def test_reports_without_tiers_have_no_tier_section(dataset, tmp_path, run_cli, fake_pblat):
    out = tmp_path / "plain"
    _evaluate(run_cli, dataset, out)
    assert "minimum identity" not in (out / "coverage_statistics.txt").read_text()
    assert 'id="identity"' not in (out / "coverage_evaluation_report.html").read_text()


def test_tiers_from_config_file(dataset, tmp_path, run_cli, fake_pblat):
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"evaluate": {"identity_tiers": [95, 80]}}))

    result = _evaluate(run_cli, dataset, tmp_path / "out", "--no-html-report",
                       "--config", str(config))
    rows = result["coverage_stats"]["coverage_by_identity"]
    assert [r["min_identity"] for r in rows] == [95, 80]
