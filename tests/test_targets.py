"""Target regions from BED (--targets) and N bases in check and fill.

Expected values from the fixture in conftest.py: with the default filters
(identity >= 90 %, length >= 100) chrA is covered at depth 1 on 0-1080 and
1380-2940; L_00 (83.4 %) is filtered out. The target chrA 980-1380 therefore
holds 100 covered bases (980-1080, depth 1) and the 300 bp hole (1080-1380):
breadth 100 / 400 = 25 %, mean depth 100 / 400 = 0.25, one gap of 300 bp. The
subset leaves chrA 1080-1860 uncovered, so the same target has the same
values for it.
"""

import json
import logging

import numpy as np
import pytest

from baitUtils.cli_utils import InputError
from baitUtils.coverage_engine import OligoMapping, n_masks, read_target_mask, uncovered_regions
from baitUtils.coverage_stats import CoverageAnalyzer
from baitUtils.gap_filling_algorithm import select_baits

from .conftest import _psl_row, _write_fasta


def _bed(tmp_path, *rows, name="targets.bed"):
    path = tmp_path / name
    path.write_text("".join(row + "\n" for row in rows))
    return path


def _regions(path):
    rows = [line.split() for line in path.read_text().splitlines()[1:] if line.strip()]
    return {(r[0], int(r[1]), int(r[2])) for r in rows}


def _lengths(dataset):
    return {k: len(v) for k, v in dataset["reference_seqs"].items()}


# ---------------------------------------------------------------- BED reading

def test_mask_clips_and_merges(tmp_path, caplog):
    bed = _bed(tmp_path, "track name=x", "browser position r:1-10", "# comment", "",
               "r\t0\t50", "r\t40\t120", "r\t180\t260", "chrZ\t0\t10")
    with caplog.at_level(logging.WARNING, logger="baitUtils.coverage_engine"):
        m = read_target_mask(bed, {"r": 200, "s": 30})

    # 0-120 (two overlapping rows, merged) and 180-200 (clipped at the end)
    assert int(m["r"].sum()) == 120 + 20
    assert m["r"][:120].all() and not m["r"][120:180].any() and m["r"][180:].all()
    assert m["r"].dtype == bool and m["r"].shape == (200,)
    assert "chrZ" not in m
    assert m["s"].shape == (30,) and not m["s"].any()   # absent from the BED: no target
    warnings = [r for r in caplog.records if r.levelname == "WARNING"]
    assert len(warnings) == 1 and "1 row" in warnings[0].getMessage()


def test_unknown_reference_rows_counted_in_one_warning(tmp_path, caplog):
    bed = _bed(tmp_path, "chrZ\t0\t10", "chrZ\t20\t30", "chrY\t0\t5", "r\t0\t10")
    with caplog.at_level(logging.WARNING, logger="baitUtils.coverage_engine"):
        m = read_target_mask(bed, {"r": 100})
    assert int(m["r"].sum()) == 10
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]
    assert len(warnings) == 1 and "3 rows" in warnings[0] and "2 references" in warnings[0]


def test_reference_named_track_is_read(tmp_path):
    bed = _bed(tmp_path, "track_1\t0\t10", "browser_x 5 15")
    m = read_target_mask(bed, {"track_1": 100, "browser_x": 100})
    assert int(m["track_1"].sum()) == 10
    assert int(m["browser_x"].sum()) == 10    # whitespace-separated fields are accepted


def test_extra_columns_and_empty_interval(tmp_path):
    bed = _bed(tmp_path, "r\t10\t20\tname\t0\t+", "r\t30\t30")
    m = read_target_mask(bed, {"r": 100})
    assert np.flatnonzero(m["r"]).tolist() == list(range(10, 20))


@pytest.mark.parametrize("row, words", [
    ("r\t50\t10", ["line 2", "start"]),
    ("r\t10", ["line 2", "3 fields"]),
    ("r\tten\t20", ["line 2", "integer"]),
    ("r\t1.5\t20", ["line 2", "integer"]),
])
def test_malformed_bed_is_input_error(tmp_path, row, words):
    bed = _bed(tmp_path, "track name=x", row)
    with pytest.raises(InputError) as exc:
        read_target_mask(bed, {"r": 100})
    for word in words:
        assert word in str(exc.value)
    assert str(bed) in str(exc.value)


def test_missing_bed_is_input_error(tmp_path):
    with pytest.raises(InputError, match="not.bed"):
        read_target_mask(tmp_path / "not.bed", {"r": 100})


def test_negative_start_is_input_error(tmp_path):
    bed = _bed(tmp_path, "# header", "r\t-5\t20")
    with pytest.raises(InputError) as exc:
        read_target_mask(bed, {"r": 100})
    assert "line 2" in str(exc.value) and "negative" in str(exc.value) and str(bed) in str(exc.value)


def test_zero_target_bases_is_input_error(tmp_path):
    # reference naming mismatch (1 versus chr1): no row falls on a known reference
    rows = [f"{i}\t0\t100" for i in range(1, 13)]
    bed = _bed(tmp_path, *rows)
    with pytest.raises(InputError) as exc:
        read_target_mask(bed, {"chr1": 1000, "chr2": 1000})
    message = str(exc.value)
    assert str(bed) in message and "no target bases" in message
    named = sorted(str(i) for i in range(1, 13))
    assert ", ".join(named[:10]) in message and named[10] not in message.split(":")[-1].split(", ")


def test_bed_without_rows_is_input_error(tmp_path):
    bed = _bed(tmp_path, "track name=x", "# only headers")
    with pytest.raises(InputError, match="no target bases"):
        read_target_mask(bed, {"r": 100})


def test_bed_with_byte_order_mark(tmp_path):
    bed = tmp_path / "bom.bed"
    bed.write_bytes(b"\xef\xbb\xbftrack name=x\nr\t10\t20\n")
    assert int(read_target_mask(bed, {"r": 100})["r"].sum()) == 10
    bed.write_bytes(b"\xef\xbb\xbfr\t10\t20\n")
    assert int(read_target_mask(bed, {"r": 100})["r"].sum()) == 10


def test_n_masks_case_insensitive():
    masks = n_masks({"a": "ACnNGT", "b": "ACGT"})
    assert masks["a"].tolist() == [False, False, True, True, False, False]
    assert not masks["b"].any()


# ---------------------------------------------------------- uncovered_regions

def test_uncovered_regions_mask():
    depth = {"a": np.array([0, 0, 1, 0, 0, 0], dtype=np.int32),
             "b": np.zeros(4, dtype=np.int32)}
    assert uncovered_regions(depth, 1) == ({"a": [(0, 2), (3, 6)], "b": [(0, 4)]}, 9)

    mask = {"a": np.array([True, True, True, True, False, True])}
    regions, total = uncovered_regions(depth, 1, mask)
    # position 4 is not assessable and splits the second interval; "b" has no mask
    assert regions == {"a": [(0, 2), (3, 4), (5, 6)]} and total == 4


# -------------------------------------------------------------- evaluate stats

def test_targets_block_on_fixture(dataset, tmp_path):
    bed = _bed(tmp_path, "chrA\t980\t1380")
    mask = read_target_mask(bed, _lengths(dataset))
    stats = CoverageAnalyzer(dataset["psl"], dataset["reference"], target_mask=mask).analyze()

    t = stats["targets"]
    assert set(t) == {"target_bases", "coverage_breadth", "coverage_breadth_non_n",
                      "mean_depth", "gap_count", "gap_bases"}
    assert t["target_bases"] == 400
    assert t["coverage_breadth"] == pytest.approx(25.0)
    assert t["coverage_breadth_non_n"] == pytest.approx(25.0)
    assert t["mean_depth"] == pytest.approx(0.25)
    assert t["gap_count"] == 1 and t["gap_bases"] == 300
    # whole-reference statistics are unchanged
    assert stats["covered_bases"] == 2640 + 1920


def test_targets_block_excludes_n_from_non_n_breadth_and_gaps(tmp_path):
    reference = tmp_path / "ref.fa"
    _write_fasta(reference, [("chr", "ACGT" * 25 + "N" * 50 + "ACGT" * 12 + "AC")])   # 200 bp, N at 100-150
    psl = tmp_path / "hits.psl"
    psl.write_text(_psl_row(100, 0, "+", "b", 100, 0, 100, "chr", 200, 0, 100, [(100, 0, 0)]) + "\n")
    mask = {"chr": np.zeros(200, dtype=bool)}
    mask["chr"][50:200] = True    # 50 covered, 50 N, 50 uncovered

    t = CoverageAnalyzer(psl, reference, target_mask=mask).analyze()["targets"]
    assert t["target_bases"] == 150
    assert t["coverage_breadth"] == pytest.approx(100 * 50 / 150)
    assert t["coverage_breadth_non_n"] == pytest.approx(100 * 50 / 100)
    assert t["mean_depth"] == pytest.approx(50 / 150)
    assert t["gap_count"] == 1 and t["gap_bases"] == 50


def test_analyzer_without_targets_gives_none(dataset):
    stats = CoverageAnalyzer(dataset["psl"], dataset["reference"]).analyze()
    assert stats["targets"] is None


def _evaluate(run_cli, dataset, out, *extra):
    run_cli(["evaluate", "-i", dataset["baits"], "-r", dataset["reference"], "-o", out,
             "--no-interactive-plots", "--no-benchmarking", "--plot-dpi", "50", *extra])
    return json.loads((out / "evaluation.json").read_text())


def test_evaluate_targets(dataset, tmp_path, run_cli, fake_pblat):
    bed = _bed(tmp_path, "chrA\t980\t1380")
    out = tmp_path / "eval"
    data = _evaluate(run_cli, dataset, out, "--targets", bed)

    t = data["coverage_stats"]["targets"]
    assert t["target_bases"] == 400 and t["coverage_breadth"] == pytest.approx(25.0)
    assert t["gap_count"] == 1 and t["gap_bases"] == 300
    # gap analysis stays computed over whole references
    assert data["gap_analysis"]["total_gaps"] == 1

    assert "=== Target regions ===" in (out / "coverage_statistics.txt").read_text()
    html = (out / "coverage_evaluation_report.html").read_text()
    section = html.index('<section class="section" id="targets">')
    assert html.index('<section class="section" id="coverage">') < section
    assert section < html.index('<section class="section" id="references">')
    assert "25.0" in html[section:html.index('<section class="section" id="references">')]


def test_evaluate_without_targets_has_no_target_section(dataset, tmp_path, run_cli, fake_pblat):
    out = tmp_path / "eval"
    data = _evaluate(run_cli, dataset, out)
    assert data["coverage_stats"]["targets"] is None
    assert "Target regions" not in (out / "coverage_statistics.txt").read_text()
    assert 'id="targets"' not in (out / "coverage_evaluation_report.html").read_text()


def test_evaluate_malformed_bed_exits_before_mapping(dataset, tmp_path, run_cli, fake_pblat, capsys,
                                                     monkeypatch):
    import baitUtils.evaluate as evaluate

    calls = []
    monkeypatch.setattr(evaluate, "run_mapper", lambda *a, **k: calls.append(a))
    bed = _bed(tmp_path, "chrA\t50\t10")
    with pytest.raises(SystemExit) as exc:
        _evaluate(run_cli, dataset, tmp_path / "eval", "--targets", bed)
    assert exc.value.code == 1 and calls == []
    err = capsys.readouterr().err
    assert "line 1" in err and "Traceback" not in err


# ----------------------------------------------------------------------- compare

def test_compare_targets_column(dataset, tmp_path, run_cli, fake_pblat):
    import pandas as pd

    bed = _bed(tmp_path, "chrA\t980\t1380")
    out = tmp_path / "cmp"
    run_cli(["compare", "-r", dataset["reference"], "-o", out, "--plot-dpi", "50",
             "--targets", bed,
             "--sets", f"Full:{dataset['baits']}", f"Subset:{dataset['baits_subset']}"])

    matrix = pd.read_csv(out / "comparison_matrix.csv")
    assert matrix["Target_Breadth_%"].tolist() == pytest.approx([25.0, 25.0])
    html = (out / "comparative_analysis_report.html").read_text()
    overview = html.split('id="overview"')[1].split("</section>")[0]
    assert "Target breadth (%)" in overview and "25.0" in overview
    data = json.loads((out / "comparison.json").read_text())
    assert [s["coverage_stats"]["targets"]["gap_bases"] for s in data["sets"]] == [300, 300]


def test_compare_without_targets_has_no_column(dataset, tmp_path, run_cli, fake_pblat):
    import pandas as pd

    out = tmp_path / "cmp"
    run_cli(["compare", "-r", dataset["reference"], "-o", out, "--plot-dpi", "50",
             "--sets", f"Full:{dataset['baits']}", f"Subset:{dataset['baits_subset']}"])
    assert "Target_Breadth_%" not in pd.read_csv(out / "comparison_matrix.csv").columns
    assert "Target breadth (%)" not in (out / "comparative_analysis_report.html").read_text()
    data = json.loads((out / "comparison.json").read_text())
    assert [s["coverage_stats"]["targets"] for s in data["sets"]] == [None, None]


# ------------------------------------------------------------------ check, fill

def test_check_with_targets_reports_only_target_gaps(dataset, tmp_path, run_cli, capsys):
    bed = _bed(tmp_path, "chrA\t0\t2000")
    unc = tmp_path / "unc.tsv"
    run_cli(["check", "--alignments", dataset["psl"], "--reference", dataset["reference"],
             "--targets", bed, "--longest-uncovered-out", unc])
    assert _regions(unc) == {("chrA", 1080, 1380)}    # the tails are outside the target
    err = capsys.readouterr().err
    assert "Target bases: 2,000" in err
    assert "Bases under min coverage: 300 (15.0% of 2,000 assessed bases)" in err


def test_check_malformed_bed_is_one_line_error(dataset, tmp_path, run_cli, capsys):
    bed = _bed(tmp_path, "chrA\t0")
    with pytest.raises(SystemExit) as exc:
        run_cli(["check", "--alignments", dataset["psl"], "--reference", dataset["reference"],
                 "--targets", bed, "--longest-uncovered-out", tmp_path / "unc.tsv"])
    assert exc.value.code == 1
    err = capsys.readouterr().err
    assert "line 1" in err and "Traceback" not in err


@pytest.mark.parametrize("command", ["check", "fill"])
def test_check_fill_zero_target_bases_is_one_line_error(dataset, tmp_path, run_cli, capsys, command):
    bed = _bed(tmp_path, "A\t0\t2000", "B\t0\t100")    # the references are chrA and chrB
    out = ["--output", tmp_path / "sel.txt"] if command == "fill" else []
    with pytest.raises(SystemExit) as exc:
        run_cli([command, "--alignments", dataset["psl"], "--reference", dataset["reference"],
                 "--targets", bed, "--longest-uncovered-out", tmp_path / "unc.tsv", *out])
    assert exc.value.code == 1
    err = capsys.readouterr().err
    assert "no target bases" in err and "A, B" in err and "Traceback" not in err
    assert not (tmp_path / "unc.tsv").exists() and not (tmp_path / "sel.txt").exists()


def test_evaluate_zero_target_bases_exits_before_mapping(dataset, tmp_path, run_cli, fake_pblat, capsys,
                                                         monkeypatch):
    import baitUtils.evaluate as evaluate

    calls = []
    monkeypatch.setattr(evaluate, "run_mapper", lambda *a, **k: calls.append(a))
    bed = _bed(tmp_path, "A\t0\t2000")
    with pytest.raises(SystemExit) as exc:
        _evaluate(run_cli, dataset, tmp_path / "eval", "--targets", bed)
    assert exc.value.code == 1 and calls == []
    assert "no target bases" in capsys.readouterr().err


def test_compare_zero_target_bases_exits_before_mapping(dataset, tmp_path, run_cli, fake_pblat, capsys,
                                                        monkeypatch):
    import baitUtils.comparative_analyzer as comparative_analyzer

    calls = []
    monkeypatch.setattr(comparative_analyzer, "run_mapper", lambda *a, **k: calls.append(a))
    bed = _bed(tmp_path, "A\t0\t2000")
    with pytest.raises(SystemExit) as exc:
        run_cli(["compare", "-r", dataset["reference"], "-o", tmp_path / "cmp", "--plot-dpi", "50",
                 "--targets", bed,
                 "--sets", f"Full:{dataset['baits']}", f"Subset:{dataset['baits_subset']}"])
    assert exc.value.code == 1 and calls == []
    err = capsys.readouterr().err
    assert "no target bases" in err and "Traceback" not in err


def test_fill_with_targets_cli(dataset, tmp_path, run_cli):
    bed = _bed(tmp_path, "chrA\t0\t2000")
    unc = tmp_path / "unc.tsv"
    sel = tmp_path / "sel.txt"
    run_cli(["fill", "--alignments", dataset["psl"], "--reference", dataset["reference"],
             "--targets", bed, "--output", sel, "--longest-uncovered-out", unc])
    assert _regions(unc) == {("chrA", 1080, 1380)}
    mappings = [line.split("\t") for line in
                (tmp_path / "sel_mappings.tsv").read_text().splitlines()[1:]]
    # every selected bait adds depth inside chrA 0-2000
    assert mappings and all(r[1] == "chrA" and int(r[2]) < 2000 for r in mappings)


def test_fill_ignores_gaps_outside_targets():
    lengths = {"chr": 1000}
    mappings = {"chr": [OligoMapping(f"o{i:03d}", "chr", s, s + 120)
                        for i, s in enumerate(range(0, 881, 10))]}
    mask = {"chr": np.zeros(1000, dtype=bool)}
    mask["chr"][:500] = True

    r = select_baits(mappings, lengths, mask=mask)
    starts = {m.oligo_id: m.start for m in mappings["chr"]}
    assert r.selected and all(starts[b] < 500 for b in r.selected)
    assert r.uncovered_bases == 0 and r.stop_reason == "complete"
    assert sum(r.gains.values()) == 500
    assert [starts[b] for b in r.selected] == [0, 120, 240, 360, 380]


def test_select_baits_all_true_mask_matches_no_mask():
    lengths = {"chr": 1000, "chr2": 300}
    mappings = {"chr": [OligoMapping(f"o{i:03d}", "chr", s, s + 120)
                        for i, s in enumerate(range(0, 881, 30))],
                "chr2": [OligoMapping("o000", "chr2", 0, 120), OligoMapping("p", "chr2", 100, 220)]}
    plain = select_baits(mappings, lengths, min_coverage=2, min_contribution=1)
    masked = select_baits(mappings, lengths, min_coverage=2, min_contribution=1,
                          mask={ref: np.ones(n, dtype=bool) for ref, n in lengths.items()})
    assert masked.selected == plain.selected and masked.gains == plain.gains
    assert masked.uncovered_bases == plain.uncovered_bases
    assert masked.stop_reason == plain.stop_reason


# A 400 bp reference with N at 150-250; 50 bp baits tile 0-150 and 250-400.
N_REF = "ACGT" * 37 + "AC" + "N" * 100 + "TG" + "ACGT" * 37
TILE_STARTS = [0, 50, 100, 250, 300, 350]


def _n_reference(tmp_path, starts=TILE_STARTS):
    assert len(N_REF) == 400 and N_REF[150:250] == "N" * 100 and "N" not in N_REF[:150] + N_REF[250:]
    reference = tmp_path / "nref.fa"
    _write_fasta(reference, [("chr", N_REF)])
    psl = tmp_path / "nhits.psl"
    psl.write_text("".join(
        _psl_row(50, 0, "+", f"t{s:03d}", 50, 0, 50, "chr", 400, s, s + 50, [(50, 0, s)]) + "\n"
        for s in starts))
    return reference, psl


def test_n_run_not_uncovered_in_check(tmp_path, run_cli, capsys):
    reference, psl = _n_reference(tmp_path)
    unc = tmp_path / "unc.tsv"
    run_cli(["check", "--alignments", psl, "--reference", reference, "--min-length", "50",
             "--longest-uncovered-out", unc])
    assert unc.read_text().splitlines() == ["Reference\tStart\tEnd\tLength"]
    err = capsys.readouterr().err
    assert "N and other ambiguity bases (not counted as uncovered): 100" in err
    assert "Bases under min coverage: 0 (0.0% of 300 assessed bases)" in err


def test_n_run_splits_uncovered_region_in_check(tmp_path, run_cli):
    reference, psl = _n_reference(tmp_path, starts=[0, 50])
    unc = tmp_path / "unc.tsv"
    fa = tmp_path / "unc.fa"
    run_cli(["check", "--alignments", psl, "--reference", reference, "--min-length", "50",
             "--longest-uncovered-out", unc, "--uncovered-fasta", fa])
    assert _regions(unc) == {("chr", 100, 150), ("chr", 250, 400)}
    assert "N" not in "".join(line for line in fa.read_text().splitlines()
                              if not line.startswith(">"))


def test_fill_completes_on_reference_with_n_run():
    lengths = {"chr": 400}
    mappings = {"chr": [OligoMapping(f"t{s:03d}", "chr", s, s + 50) for s in TILE_STARTS]}
    non_n = {ref: ~m for ref, m in n_masks({"chr": N_REF}).items()}

    r = select_baits(mappings, lengths, mask=non_n)
    assert r.stop_reason == "complete" and r.uncovered_bases == 0
    assert len(r.selected) == 6

    # without the mask (0.7.0) the N run is counted as uncovered
    old = select_baits(mappings, lengths)
    assert old.stop_reason == "no_gain" and old.uncovered_bases == 100


def test_fill_cli_completes_on_reference_with_n_run(tmp_path, run_cli, capsys):
    reference, psl = _n_reference(tmp_path)
    sel = tmp_path / "sel.txt"
    unc = tmp_path / "unc.tsv"
    run_cli(["fill", "--alignments", psl, "--reference", reference, "--min-length", "50",
             "--output", sel, "--longest-uncovered-out", unc])
    assert len(sel.read_text().split()) == 6
    assert unc.read_text().splitlines() == ["Reference\tStart\tEnd\tLength"]
    err = capsys.readouterr().err
    assert "stop reason: complete" in err
    assert "uncovered bases before selection (forced only): 300, after: 0" in err

