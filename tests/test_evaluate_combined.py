"""evaluate with --identity-tiers, --targets, --groups and --background together.

Expected values from the fixture in conftest.py (see test_identity_tiers.py,
test_targets.py, test_groups.py and test_background.py): 39 baits pass 95 %
identity and 40 pass 80 % (L_00 at 83.4 %); the target chrA 980-1380 has 400
bases, 25 % breadth and one gap of 300 bp; chrA (group g1) is covered 88 % and
chrB (ungrouped) 96 %; one of the 43 baits (A_00) has a background hit at the
default 80 % identity and 60 bases.
"""

import json

import pytest


def test_evaluate_with_all_new_options(dataset, tmp_path, run_cli, fake_pblat_background):
    bed = tmp_path / "targets.bed"
    bed.write_text("chrA\t980\t1380\n")
    groups = tmp_path / "groups.tsv"
    groups.write_text("chrA\tg1\n")
    out = tmp_path / "eval"
    run_cli(["evaluate", "-i", dataset["baits"], "-r", dataset["reference"], "-o", out,
             "--no-interactive-plots", "--no-benchmarking", "--plot-dpi", "50",
             "--identity-tiers", "95", "80", "--targets", bed, "--groups", groups,
             "--background", fake_pblat_background])

    data = json.loads((out / "evaluation.json").read_text())
    cs = data["coverage_stats"]

    tiers = cs["coverage_by_identity"]
    assert [r["min_identity"] for r in tiers] == [95, 80]
    assert [r["baits"] for r in tiers] == [39, 40]

    t = cs["targets"]
    assert t["target_bases"] == 400 and t["coverage_breadth"] == pytest.approx(25.0)
    assert t["gap_count"] == 1 and t["gap_bases"] == 300

    g = cs["groups"]
    assert list(g) == ["g1", "ungrouped"]
    assert g["g1"]["coverage_breadth"] == pytest.approx(88.0)
    assert g["ungrouped"]["coverage_breadth"] == pytest.approx(96.0)

    bg = data["background"]
    assert bg["baits_with_hits"] == 1 and bg["fraction_with_hits"] == pytest.approx(1 / 43)

    # the whole-reference statistics are those of a run without the options
    assert cs["covered_bases"] == 2640 + 1920

    html = (out / "coverage_evaluation_report.html").read_text()
    for section in ('id="identity"', 'id="targets"', 'id="groups"', 'id="background"'):
        assert section in html
