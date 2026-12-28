"""Background (off-target) screen in map and evaluate."""

import json
import os
import stat

import pandas as pd
import pytest

from baitUtils.background import screen_background

PSL_HEADER = ("psLayout version 3\n\n"
              "match\tmis- \trep. \tN's\n"
              "     \tmatch\tmatch\t   \n"
              "---------------------------------------------------------------\n")


def _script(directory, name, body):
    directory.mkdir(exist_ok=True)
    script = directory / name
    script.write_text("#!/usr/bin/env bash\n" + body)
    script.chmod(script.stat().st_mode | stat.S_IEXEC)


def _ids(path):
    return path.read_text().split()


def test_screen_counts_hits_per_bait(dataset, tmp_path, fake_pblat_background):
    df = screen_background(dataset["baits"], fake_pblat_background, "pblat", tmp_path)

    assert list(df.columns) == ["oligo_id", "background_hits", "background_best_identity",
                                "background_best_target"]
    assert len(df) == 43 and list(df["oligo_id"])[:2] == ["A_00", "A_01"]
    assert list(df["oligo_id"]) == list(dataset["bait_seqs"])
    table = df.set_index("oligo_id")
    assert table.loc["A_00", "background_hits"] == 2
    assert table.loc["A_00", "background_best_identity"] == pytest.approx(99.17)
    assert table.loc["A_00", "background_best_target"] == "bg1"
    assert table.loc["B_00", "background_hits"] == 0   # 70 % < 80 %
    assert pd.isna(table.loc["B_00", "background_best_identity"])
    assert pd.isna(table.loc["B_00", "background_best_target"])
    assert df["background_hits"].sum() == 2


@pytest.mark.parametrize("min_identity,min_length,expected", [
    (70.0, 60, {"A_00": 2, "B_00": 1}),
    (90.0, 60, {"A_00": 1}),
    (80.0, 121, {}),
])
def test_screen_thresholds(dataset, tmp_path, fake_pblat_background, min_identity, min_length, expected):
    df = screen_background(dataset["baits"], fake_pblat_background, "pblat", tmp_path,
                           min_identity=min_identity, min_length=min_length)
    hits = df[df["background_hits"] > 0]
    assert dict(zip(hits["oligo_id"], hits["background_hits"])) == expected


@pytest.mark.parametrize("mapper,body", [
    ("pblat", "printf '%b' " + repr(PSL_HEADER.replace("'", "")) + " > \"${@: -1}\"\n"),
    ("minimap2", "exit 0\n"),
], ids=["pblat-header-only", "minimap2-empty"])
def test_empty_background_output_is_not_an_error(dataset, tmp_path, monkeypatch, mapper, body):
    _script(tmp_path / "bin", mapper, body)
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}{os.pathsep}{os.environ.get('PATH', '')}")

    df = screen_background(dataset["baits"], dataset["reference"], mapper, tmp_path)

    assert len(df) == 43
    assert (df["background_hits"] == 0).all()
    assert df["background_best_identity"].isna().all()


def _map_argv(dataset, out, *extra):
    return ["map", "-i", dataset["baits"], "-r", dataset["reference"], "-o", out,
            "--prefix", "run", *extra]


def test_map_exclude_offtarget(dataset, tmp_path, run_cli, fake_pblat_background):
    out = tmp_path / "out"
    run_cli(_map_argv(dataset, out, "--background", fake_pblat_background, "--exclude-offtarget"))

    assert _ids(out / "run-offtarget-ids.txt") == ["A_00"]
    mapped = _ids(out / "run-mapped-sequence-ids.txt")
    unmapped = _ids(out / "run-unmapped-sequence-ids.txt")
    assert "A_00" not in mapped and "A_00" in unmapped
    assert "B_00" in mapped
    assert len(mapped) + len(unmapped) == 43
    assert ">A_00\n" not in (out / "run-mapped-sequences.fa").read_text()
    table = pd.read_csv(out / "run-background.tsv", sep="\t")
    assert len(table) == 43 and table["background_hits"].sum() == 2


def test_map_background_without_exclusion_keeps_mapped(dataset, tmp_path, run_cli,
                                                       fake_pblat_background):
    plain, screened = tmp_path / "plain", tmp_path / "screened"
    run_cli(_map_argv(dataset, plain))
    run_cli(_map_argv(dataset, screened, "--background", fake_pblat_background))

    for name in ("run-mapped-sequence-ids.txt", "run-unmapped-sequence-ids.txt",
                 "run-mapped-sequences.fa", "run-hits.tsv"):
        assert (screened / name).read_text() == (plain / name).read_text()
    assert _ids(screened / "run-offtarget-ids.txt") == ["A_00"]
    added = {p.name for p in screened.iterdir()} - {p.name for p in plain.iterdir()}
    assert added == {"run-background.tsv", "run-offtarget-ids.txt"}


@pytest.mark.parametrize("extra,named", [
    (["--exclude-offtarget"], "--background"),
    (["--background", "no_such_file.fa"], "no_such_file.fa"),
])
def test_map_background_input_errors(dataset, tmp_path, run_cli, fake_pblat, capsys, extra, named):
    out = tmp_path / "out"
    with pytest.raises(SystemExit) as exit_info:
        run_cli(_map_argv(dataset, out, *extra))

    assert exit_info.value.code == 1
    errors = [line for line in capsys.readouterr().err.splitlines() if "ERROR" in line]
    assert len(errors) == 1 and named in errors[0]
    assert not out.exists()


def _evaluate_argv(dataset, out, *extra):
    return ["evaluate", "-i", dataset["baits"], "-r", dataset["reference"], "-o", out,
            "--no-interactive-plots", "--plot-dpi", "50", *extra]


def test_evaluate_background_block(dataset, tmp_path, run_cli, fake_pblat_background):
    out = tmp_path / "out"
    run_cli(_evaluate_argv(dataset, out, "--background", fake_pblat_background,
                           "--keep-intermediates"))

    data = json.loads((out / "evaluation.json").read_text())
    assert data["background"] == {
        "baits_with_hits": 1, "fraction_with_hits": pytest.approx(1 / 43),
        "min_identity": 80.0, "min_length": 60, "mapper": "pblat",
    }
    assert len(pd.read_csv(out / "background.tsv", sep="\t")) == 43
    assert (out / "intermediates" / "background.psl").exists()
    report = (out / "coverage_evaluation_report.html").read_text()
    section = report.split('id="background"')[1].split("</section>")[0]
    assert "A_00" in section and "99.17" in section and "B_00" not in section
    assert "not proof of off-target capture" in section


def test_evaluate_without_background(dataset, tmp_path, run_cli, fake_pblat):
    out = tmp_path / "out"
    run_cli(_evaluate_argv(dataset, out))

    data = json.loads((out / "evaluation.json").read_text())
    assert "background" in data and data["background"] is None    # stable schema
    assert not (out / "background.tsv").exists()
    assert 'id="background"' not in (out / "coverage_evaluation_report.html").read_text()


def test_evaluate_background_missing_file(dataset, tmp_path, run_cli, fake_pblat, capsys):
    with pytest.raises(SystemExit) as exit_info:
        run_cli(_evaluate_argv(dataset, tmp_path / "out", "--background", "no_such_file.fa"))

    assert exit_info.value.code == 1
    errors = [line for line in capsys.readouterr().err.splitlines() if "ERROR" in line]
    assert len(errors) == 1 and "no_such_file.fa" in errors[0]


def test_report_lists_twenty_highest_identities(tmp_path):
    from baitUtils.background import top_background_baits

    df = pd.DataFrame({
        "oligo_id": [f"b{i:02d}" for i in range(30)],
        "background_hits": [0] * 5 + [1] * 25,
        "background_best_identity": [float("nan")] * 5 + [80.0 + i * 0.5 for i in range(25)],
        "background_best_target": [None] * 5 + ["t"] * 25,
    })
    top = top_background_baits(df)

    assert [r["oligo_id"] for r in top] == [f"b{i:02d}" for i in range(29, 9, -1)]
