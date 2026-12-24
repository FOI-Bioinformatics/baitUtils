"""
Tests for the final review fixes of the coverage engine and fill work:
output path safety, alignments on no reference, the CLI options and the API.
"""

import pytest


def _check_argv(dataset, *extra):
    return ["check", "--alignments", dataset["psl"], "--reference", dataset["reference"], *extra]


@pytest.fixture
def renamed_reference(dataset, tmp_path):
    ref = tmp_path / "renamed.fa"
    ref.write_text(">A\nACGT\n>B\nACGT\n")
    return ref


class TestNoAlignmentOnReference:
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


class TestCliOptions:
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
