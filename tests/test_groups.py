"""Per-group coverage summaries for strain panels (--groups).

Expected values from the fixture in conftest.py: chrA is covered 2640 / 3000
(88 %) and chrB 1920 / 2000 (96 %). The subset covers chrA 2160 / 3000 (72 %)
and chrB 1680 / 2000 (84 %). Both references in one group pool to
4560 / 5000 = 91.2 %; the unweighted mean would be 92 %.
"""

import json
import logging

import pytest

from baitUtils.cli_utils import InputError
from baitUtils.coverage_stats import CoverageAnalyzer, group_summary, read_groups

from .conftest import _psl_row, _write_fasta


def _groups(tmp_path, *rows, name="groups.tsv"):
    path = tmp_path / name
    path.write_text("".join(row + "\n" for row in rows))
    return path


def _per_ref(dataset):
    return CoverageAnalyzer(dataset["psl"], dataset["reference"]).analyze()["per_reference"]


# ------------------------------------------------------------------- reading

def test_read_groups_maps_every_reference(tmp_path):
    path = _groups(tmp_path, "# comment", "", "chrA\tg1\r")
    assert read_groups(path, ["chrA", "chrB"]) == {"chrA": "g1", "chrB": "ungrouped"}


def test_unknown_group_ids_warned_once(tmp_path, caplog):
    path = _groups(tmp_path, "chrA\tg1", "chrZ\tg2")
    with caplog.at_level(logging.WARNING, logger="baitUtils.coverage_stats"):
        groups = read_groups(path, ["chrA", "chrB"])
    assert groups == {"chrA": "g1", "chrB": "ungrouped"}
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]
    assert len(warnings) == 1 and "ignored 1 row" in warnings[0]


@pytest.mark.parametrize("row, words", [
    ("chrB g1", ["line 2", "tab"]),
    ("chrB\t", ["line 2", "empty"]),
    ("\tg1", ["line 2", "empty"]),
    ("chrA\tg2", ["line 2", "chrA"]),
])
def test_malformed_groups_is_input_error(tmp_path, row, words):
    path = _groups(tmp_path, "chrA\tg1", row)
    with pytest.raises(InputError) as exc:
        read_groups(path, ["chrA", "chrB"])
    for word in words + [str(path)]:
        assert word in str(exc.value)


def test_groups_file_with_byte_order_mark(tmp_path):
    path = tmp_path / "bom.tsv"
    path.write_bytes(b"\xef\xbb\xbfchrA\tg1\n")
    assert read_groups(path, ["chrA", "chrB"]) == {"chrA": "g1", "chrB": "ungrouped"}


def test_missing_groups_file_is_input_error(tmp_path):
    with pytest.raises(InputError, match="not.tsv"):
        read_groups(tmp_path / "not.tsv", ["chrA"])


# ------------------------------------------------------------------- summary

def test_group_summary_on_fixture(dataset, tmp_path):
    path = _groups(tmp_path, "chrA\tg1")
    s = group_summary(_per_ref(dataset), read_groups(path, ["chrA", "chrB"]))
    assert set(s) == {"g1", "ungrouped"}
    assert set(s["g1"]) == {"n_references", "total_bases", "coverage_breadth", "coverage_breadth_non_n",
                            "min_breadth", "median_breadth", "max_breadth"}
    assert s["g1"]["n_references"] == 1 and s["g1"]["total_bases"] == 3000
    assert s["g1"]["coverage_breadth"] == pytest.approx(88.0)        # 2640 / 3000
    assert s["ungrouped"]["n_references"] == 1
    assert s["ungrouped"]["coverage_breadth"] == pytest.approx(96.0)  # 1920 / 2000


def test_group_summary_pools_bases(dataset):
    s = group_summary(_per_ref(dataset), {"chrA": "all", "chrB": "all"})["all"]
    assert s["n_references"] == 2 and s["total_bases"] == 5000
    assert s["coverage_breadth"] == pytest.approx(91.2)    # 4560 / 5000, not (88 + 96) / 2
    assert s["min_breadth"] == pytest.approx(88.0)
    assert s["median_breadth"] == pytest.approx(92.0)
    assert s["max_breadth"] == pytest.approx(96.0)


def test_group_summary_pools_non_n_bases(tmp_path):
    # a: 200 bp with 100 N, 50 covered (50 % of 100 non-N); b: 100 bp, all covered
    reference = tmp_path / "ref.fa"
    _write_fasta(reference, [("a", "ACGT" * 25 + "N" * 100), ("b", "ACGT" * 25)])
    psl = tmp_path / "hits.psl"
    psl.write_text(_psl_row(50, 0, "+", "x", 50, 0, 50, "a", 200, 0, 50, [(50, 0, 0)]) + "\n"
                   + _psl_row(100, 0, "+", "y", 100, 0, 100, "b", 100, 0, 100, [(100, 0, 0)]) + "\n")
    stats = CoverageAnalyzer(psl, reference, min_length=50, groups={"a": "g", "b": "g"}).analyze()
    g = stats["groups"]["g"]
    assert g["coverage_breadth"] == pytest.approx(50.0)         # 150 / 300
    assert g["coverage_breadth_non_n"] == pytest.approx(75.0)   # 150 / 200


# ------------------------------------------------------------------ evaluate

def _evaluate(run_cli, dataset, out, *extra):
    run_cli(["evaluate", "-i", dataset["baits"], "-r", dataset["reference"], "-o", out,
             "--no-interactive-plots", "--no-benchmarking", "--plot-dpi", "50", *extra])
    return json.loads((out / "evaluation.json").read_text())


def test_evaluate_groups(dataset, tmp_path, run_cli, fake_pblat, capsys):
    path = _groups(tmp_path, "chrA\tg<1>", "chrZ\tg2")
    out = tmp_path / "eval"
    data = _evaluate(run_cli, dataset, out, "--groups", path)

    groups = data["coverage_stats"]["groups"]
    assert groups["g<1>"]["coverage_breadth"] == pytest.approx(88.0)
    assert groups["ungrouped"]["coverage_breadth"] == pytest.approx(96.0)
    assert capsys.readouterr().err.count("ignored 1 row") == 1

    assert "=== Coverage by reference group ===" in (out / "coverage_statistics.txt").read_text()
    html = (out / "coverage_evaluation_report.html").read_text()
    section = html[html.index('<section class="section" id="groups">'):]
    section = section[:section.index("</section>")]
    assert "g&lt;1&gt;" in section and "88.0" in section and "96.0" in section


def test_evaluate_without_groups(dataset, tmp_path, run_cli, fake_pblat):
    out = tmp_path / "eval"
    data = _evaluate(run_cli, dataset, out)
    assert data["coverage_stats"]["groups"] is None
    assert "reference group" not in (out / "coverage_statistics.txt").read_text()
    assert 'id="groups"' not in (out / "coverage_evaluation_report.html").read_text()


@pytest.mark.parametrize("command", ["evaluate", "compare"])
def test_malformed_groups_exits_before_mapping(command, dataset, tmp_path, run_cli, fake_pblat,
                                               capsys, monkeypatch):
    calls = []
    monkeypatch.setattr("baitUtils.evaluate.run_mapper", lambda *a, **k: calls.append(a))
    monkeypatch.setattr("baitUtils.comparative_analyzer.run_mapper", lambda *a, **k: calls.append(a))
    path = _groups(tmp_path, "chrA")
    argv = [command, "-r", dataset["reference"], "-o", tmp_path / "out", "--groups", path]
    if command == "evaluate":
        argv += ["-i", dataset["baits"]]
    else:
        argv += ["--sets", f"Full:{dataset['baits']}", f"Subset:{dataset['baits_subset']}"]
    with pytest.raises(SystemExit) as exc:
        run_cli(argv)
    assert exc.value.code == 1 and calls == []
    err = capsys.readouterr().err
    assert "line 1" in err and "Traceback" not in err


# ------------------------------------------------------------------- compare

def _compare(run_cli, dataset, out, *extra):
    run_cli(["compare", "-r", dataset["reference"], "-o", out, "--plot-dpi", "50", *extra,
             "--sets", f"Full:{dataset['baits']}", f"Subset:{dataset['baits_subset']}"])
    data = json.loads((out / "comparison.json").read_text())
    return data, (out / "comparative_analysis_report.html").read_text()


def test_compare_group_table(dataset, tmp_path, run_cli, fake_pblat):
    path = _groups(tmp_path, "chrA\tg1")
    data, html = _compare(run_cli, dataset, tmp_path / "cmp", "--groups", path)

    full, subset = [s["coverage_stats"]["groups"] for s in data["sets"]]
    assert full["g1"]["coverage_breadth"] == pytest.approx(88.0)
    assert subset["g1"]["coverage_breadth"] == pytest.approx(72.0)    # 2160 / 3000

    section = html[html.index('<section class="section" id="groups">'):]
    section = section[:section.index("</section>")]
    assert section.count("<table") == 1
    body = section[section.index("<tbody>"):]
    g1, ungrouped = body.split("</tr>")[:2]
    assert "g1" in g1 and g1.index("88.0") < g1.index("72.0")
    assert "ungrouped" in ungrouped and ungrouped.index("96.0") < ungrouped.index("84.0")


def test_compare_without_groups(dataset, tmp_path, run_cli, fake_pblat):
    data, html = _compare(run_cli, dataset, tmp_path / "cmp")
    assert [s["coverage_stats"]["groups"] for s in data["sets"]] == [None, None]
    assert 'id="groups"' not in html
