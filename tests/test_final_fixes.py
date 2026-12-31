"""
Tests for the final review fixes of the coverage engine and fill work:
output path safety, alignments on no reference, the CLI options and the API.
"""

import argparse
from pathlib import Path

import numpy as np
import pytest

from baitUtils.coverage_engine import OligoMapping, depth_arrays, mappings_from_hits


def _fill_argv(dataset, *extra):
    return ["fill", "--alignments", dataset["psl"], "--reference", dataset["reference"], *extra]


def _check_argv(dataset, *extra):
    return ["check", "--alignments", dataset["psl"], "--reference", dataset["reference"], *extra]


@pytest.fixture
def renamed_reference(dataset, tmp_path):
    ref = tmp_path / "renamed.fa"
    ref.write_text(">A\nACGT\n>B\nACGT\n")
    return ref


class TestFillPathSafety:
    def test_output_txt_with_baits_same_stem_exits(self, dataset, tmp_path, run_cli, capsys):
        d1 = tmp_path / "d1.fasta"
        d1.write_bytes(dataset["baits"].read_bytes())
        before = d1.read_bytes()
        with pytest.raises(SystemExit) as exc:
            run_cli(_fill_argv(dataset, "--baits", d1, "--output", tmp_path / "d1.txt"))
        assert exc.value.code == 1
        assert d1.read_bytes() == before
        assert not (tmp_path / "d1.txt").exists()
        err = capsys.readouterr().err
        assert str(d1.resolve()) in err and "Traceback" not in err

    def test_output_fasta_with_baits_exits(self, dataset, tmp_path, run_cli):
        with pytest.raises(SystemExit) as exc:
            run_cli(_fill_argv(dataset, "--baits", dataset["baits"],
                               "--output", tmp_path / "x.fasta"))
        assert exc.value.code == 1
        assert not (tmp_path / "x.fasta").exists()

    def test_two_outputs_equal_exits(self, dataset, tmp_path, run_cli):
        same = tmp_path / "same.txt"
        with pytest.raises(SystemExit) as exc:
            run_cli(_fill_argv(dataset, "--output", same, "--coverage-out", same))
        assert exc.value.code == 1
        assert not same.exists()

    def test_output_equal_to_alignments_exits(self, dataset, tmp_path, run_cli):
        before = dataset["psl"].read_bytes()
        with pytest.raises(SystemExit) as exc:
            run_cli(_fill_argv(dataset, "--output", dataset["psl"]))
        assert exc.value.code == 1
        assert dataset["psl"].read_bytes() == before

    def test_missing_baits_file_exits_before_output(self, dataset, tmp_path, run_cli, capsys):
        out = tmp_path / "sel.txt"
        with pytest.raises(SystemExit) as exc:
            run_cli(_fill_argv(dataset, "--baits", tmp_path / "nope.fa", "--output", out))
        assert exc.value.code == 1
        assert "Bait FASTA not found" in capsys.readouterr().err
        assert list(tmp_path.glob("sel*")) == []

    def test_missing_baits_file_is_checked_first(self, dataset, tmp_path, run_cli, capsys):
        """The missing bait FASTA is reported before an output path collision."""
        with pytest.raises(SystemExit) as exc:
            run_cli(_fill_argv(dataset, "--baits", tmp_path / "nope.fa",
                               "--output", dataset["psl"]))
        assert exc.value.code == 1
        err = capsys.readouterr().err
        assert "Bait FASTA not found" in err and "would overwrite" not in err


class TestNoAlignmentOnReference:
    def test_fill_exits(self, dataset, tmp_path, run_cli, renamed_reference, capsys):
        with pytest.raises(SystemExit) as exc:
            run_cli(["fill", "--alignments", dataset["psl"], "--reference", renamed_reference,
                     "--output", tmp_path / "sel.txt"])
        assert exc.value.code == 1
        err = capsys.readouterr().err
        assert "None of the 39 alignments lie on a reference in" in err
        assert "check that reference names match" in err
        assert not (tmp_path / "sel.txt").exists()

    def test_check_exits(self, dataset, tmp_path, run_cli, renamed_reference, capsys,
                         monkeypatch):
        monkeypatch.chdir(tmp_path)
        with pytest.raises(SystemExit) as exc:
            run_cli(["check", "--alignments", dataset["psl"], "--reference", renamed_reference])
        assert exc.value.code == 1
        err = capsys.readouterr().err
        assert "None of the 39 alignments lie on a reference in" in err
        assert "check that reference names match" in err
        assert "Traceback" not in err


class _Hit:
    def __init__(self, t_name, blocks, q_name="q"):
        self.t_name, self.target_blocks, self.q_name = t_name, blocks, q_name


def test_mappings_warning_counts_and_plural(caplog):
    hits = [_Hit("x", [(0, 10)]), _Hit("chr", [(500, 600)]), _Hit("chr", [(1, 5)])]
    with caplog.at_level("WARNING"):
        mappings_from_hits(hits, {"chr": 100})
    assert "1 hit on 1 reference not in" in caplog.text
    assert "1 hit with no block inside" in caplog.text
    caplog.clear()
    with caplog.at_level("WARNING"):
        mappings_from_hits([_Hit("x", [(0, 1)]), _Hit("y", [(0, 1)])], {"chr": 100})
    assert "2 hits on 2 references not in" in caplog.text


def test_depth_arrays_unchanged_values():
    m = [OligoMapping("a", "r", 2, 6), OligoMapping("b", "r", 4, 8)]
    d = depth_arrays(m, {"r": 10, "s": 3})
    assert d["r"].tolist() == [0, 0, 1, 1, 2, 2, 1, 1, 0, 0]
    assert d["s"].tolist() == [0, 0, 0]
    assert d["r"].dtype == np.int32


class TestCliOptions:
    def test_max_baits_has_no_snake_case_alias(self, dataset, tmp_path, run_cli):
        with pytest.raises(SystemExit) as exc:
            run_cli(_fill_argv(dataset, "--output", tmp_path / "s.txt", "--max_baits", "3"))
        assert exc.value.code == 2

    @pytest.mark.parametrize("value", ["0", "-2"])
    def test_max_baits_positive(self, dataset, tmp_path, run_cli, value):
        with pytest.raises(SystemExit) as exc:
            run_cli(_fill_argv(dataset, "--output", tmp_path / "s.txt", "--max-baits", value))
        assert exc.value.code == 2

    @pytest.mark.parametrize("opt,canonical,val", [
        ("--max_passes", "--max-passes", "3"), ("--max-passes", "--max-passes", "3"),
        ("--stall_rounds", "--stall-rounds", "2"), ("--stall-rounds", "--stall-rounds", "2"),
        ("--max_oligos_per_pass", "--max-oligos-per-pass", "5"),
        ("--max-oligos-per-pass", "--max-oligos-per-pass", "5"),
        ("--temp_dir", "--temp-dir", "tmpx"), ("--temp-dir", "--temp-dir", "tmpx")])
    def test_fill_deprecated_warn(self, dataset, tmp_path, run_cli, capsys, opt, canonical, val):
        run_cli(_fill_argv(dataset, "--output", tmp_path / "s.txt", opt, val))
        err = capsys.readouterr().err
        assert err.count(f"{canonical} has no effect since 0.7.0 and will be removed in 1.0") == 1
        assert err.count("has no effect since") == 1

    def test_fill_abbreviation_refused(self, dataset, tmp_path, run_cli, capsys):
        with pytest.raises(SystemExit) as error:
            run_cli(_fill_argv(dataset, "--output", tmp_path / "s.txt", "--max-pa", "3"))
        assert error.value.code == 2
        assert "unrecognized arguments: --max-pa" in capsys.readouterr().err

    def test_spacing_default_is_zero(self):
        from baitUtils.gap_filling import add_arguments
        p = argparse.ArgumentParser()
        add_arguments(p)
        assert p.parse_args(["--alignments", "a", "--reference", "r"]).spacing_distance == 0

    def test_min_contribution_help(self):
        from baitUtils.gap_filling import add_arguments
        p = argparse.ArgumentParser()
        add_arguments(p)
        text = " ".join(p.format_help().split())
        assert "uncovered depth units (bases) a bait must close" in text

    @pytest.mark.parametrize("opt", ["--temp-dir", "--temp_dir"])
    def test_check_temp_dir_warns(self, dataset, tmp_path, run_cli, capsys, monkeypatch, opt):
        monkeypatch.chdir(tmp_path)
        run_cli(_check_argv(dataset, opt, "tmpx"))
        assert capsys.readouterr().err.count(
            "--temp-dir has no effect since 0.7.0 and will be removed in 1.0") == 1
        assert not (tmp_path / "tmpx").exists()


def test_check_reference_named_track(tmp_path, run_cli, monkeypatch):
    """A reference named track_1 is an ordinary reference (bedtools read it as a header line)."""
    monkeypatch.chdir(tmp_path)
    ref = tmp_path / "ref.fa"
    ref.write_text(">track_1\n" + "ACGT" * 125 + "\n>ctg\n" + "ACGT" * 125 + "\n")
    psl = tmp_path / "hits.psl"
    rows = []
    for name in ("track_1", "ctg"):
        rows.append("\t".join(str(c) for c in [
            120, 0, 0, 0, 0, 0, 0, 0, "+", f"b_{name}", 120, 0, 120, name, 500, 0, 120,
            1, "120,", "0,", "0,"]))
    psl.write_text("\n".join(rows) + "\n")
    cov = tmp_path / "cov.tsv"
    run_cli(["check", "--alignments", psl, "--reference", ref, "--coverage-out", cov,
             "--longest-uncovered-out", tmp_path / "u.tsv"])
    lines = (tmp_path / "u.tsv").read_text().splitlines()[1:]
    assert sum(int(line.split()[3]) for line in lines) == 760
    assert any(line.startswith("track_1\t") for line in cov.read_text().splitlines())


def test_oligomapping_reexport():
    from baitUtils.gap_filling_algorithm import OligoMapping as OM
    assert OM is OligoMapping


def test_forced_bare_string():
    from baitUtils.gap_filling_algorithm import select_baits
    m = {"chr": [OligoMapping("abc", "chr", 0, 120), OligoMapping("x", "chr", 120, 240)]}
    r = select_baits(m, {"chr": 240}, spacing=0, forced="abc")
    assert r.forced == {"abc"}


def test_gap_filling_ends_with_newline():
    import baitUtils.gap_filling as g
    assert Path(g.__file__).read_bytes().endswith(b"\n")
