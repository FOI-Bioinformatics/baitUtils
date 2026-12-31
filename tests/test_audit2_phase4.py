"""
Regression tests for phase 4 of the second audit (docs/code_audit_2026-11.md):
command line, packaging and housekeeping. Each test failed before its fix.
"""

import gzip
import json
import logging
import os
import shutil

import pytest
from Bio import SeqIO

from baitUtils.cli_utils import InputError
from baitUtils.coverage_analysis import check_output_paths
from baitUtils.coverage_engine import OligoMapping
from baitUtils.gap_filling_algorithm import select_baits


def _check_argv(dataset, *extra, alignments=None, reference=None):
    return ["check", "--alignments", alignments or dataset["psl"],
            "--reference", reference or dataset["reference"], *extra]


# ------------------------------------------------------------ check outputs

@pytest.mark.parametrize("option", ["--coverage-out", "--longest-uncovered-out",
                                    "--uncovered-fasta", "--n-split-fasta"])
def test_check_refuses_to_overwrite_reference(dataset, tmp_path, run_cli, capsys, option):
    ref = tmp_path / "reference.fa"
    shutil.copy(dataset["reference"], ref)
    with pytest.raises(SystemExit) as exc:
        run_cli(_check_argv(dataset, option, ref, reference=ref))
    assert exc.value.code == 1
    assert "would overwrite" in capsys.readouterr().err
    assert ref.read_text() == dataset["reference"].read_text()


def test_check_refuses_to_overwrite_hard_link_to_input(dataset, tmp_path, run_cli, capsys):
    # The same file under another name, as with a case variant on a case-insensitive file system
    ref = tmp_path / "reference.fa"
    shutil.copy(dataset["reference"], ref)
    link = tmp_path / "other_name.fa"
    os.link(ref, link)
    with pytest.raises(SystemExit) as exc:
        run_cli(_check_argv(dataset, "--coverage-out", link, reference=ref))
    assert exc.value.code == 1
    assert "would overwrite" in capsys.readouterr().err
    assert ref.read_text() == dataset["reference"].read_text()


def test_output_paths_that_are_one_file_are_refused(tmp_path):
    first = tmp_path / "first.tsv"
    first.write_text("x")
    second = tmp_path / "second.tsv"
    os.link(first, second)
    with pytest.raises(InputError, match="would overwrite"):
        check_output_paths([], [first, second])


@pytest.mark.parametrize("option", ["--alignments", "--forced-oligos", "--targets"])
def test_check_refuses_to_overwrite_other_inputs(dataset, tmp_path, run_cli, capsys, option):
    contents = {"--alignments": dataset["psl"].read_text(), "--forced-oligos": "A_00\n",
                "--targets": "chrA\t0\t100\n"}
    path = tmp_path / "input.psl"
    path.write_text(contents[option])
    argv = _check_argv(dataset, "--coverage-out", path)
    if option == "--alignments":
        argv = _check_argv(dataset, "--coverage-out", path, alignments=path)
    else:
        argv += [option, path]
    with pytest.raises(SystemExit) as exc:
        run_cli(argv)
    assert exc.value.code == 1
    assert "would overwrite" in capsys.readouterr().err
    assert path.read_text() == contents[option]


def test_check_two_outputs_equal(dataset, tmp_path, run_cli):
    out = tmp_path / "x.tsv"
    with pytest.raises(SystemExit) as exc:
        run_cli(_check_argv(dataset, "--coverage-out", out, "--longest-uncovered-out", out))
    assert exc.value.code == 1
    assert not out.exists()


def test_n_split_fasta_alone_is_written(dataset, tmp_path, run_cli):
    """N-18: --n-split-fasta without --uncovered-fasta wrote nothing."""
    out = tmp_path / "s.fa"
    run_cli(_check_argv(dataset, "--n-split-fasta", out))
    assert [r.id for r in SeqIO.parse(str(out), "fasta")] == ["chrA_uncovered_1_split_1"]


# ------------------------------------------------------------ forced oligos

def _forced_dataset(tmp_path):
    """chrA of 1 kb tiled by b0..b7; fz has its only hit on chrZ."""
    ref = tmp_path / "ref.fa"
    ref.write_text(">chrA\n" + "ACGT" * 250 + "\n")
    rows = []
    hits = [(f"b{i}", "chrA", i * 125) for i in range(8)] + [("fz", "chrZ", 0)]
    for name, target, start in hits:
        cols = [125, 0, 0, 0, 0, 0, 0, 0, "+", name, 125, 0, 125, target, 1000,
                start, start + 125, 1, "125,", "0,", f"{start},"]
        rows.append("\t".join(str(c) for c in cols))
    psl = tmp_path / "hits.psl"
    psl.write_text("\n".join(rows) + "\n")
    forced = tmp_path / "forced.txt"
    forced.write_text("b0\nfz\nmissing\n")
    return ["--alignments", psl, "--reference", ref, "--forced-oligos", forced]


def test_forced_warning_once_and_same_in_check_and_fill(tmp_path, run_cli, capsys):
    common = _forced_dataset(tmp_path)
    for command, extra in (("fill", ["--output", tmp_path / "sel.txt"]),
                           ("check", ["--longest-uncovered-out", tmp_path / "u.tsv"])):
        run_cli([command, *common, *extra])
        lines = [line for line in capsys.readouterr().err.splitlines() if "forced oligo" in line]
        assert len(lines) == 1, (command, lines)
        assert "2 forced oligo(s)" in lines[0] and "fz, missing" in lines[0], command


def test_select_baits_reports_missing_forced_without_logging(caplog):
    m = {"chr": [OligoMapping("o000", "chr", 0, 120)]}
    with caplog.at_level(logging.DEBUG):
        r = select_baits(m, {"chr": 120}, forced={"o000", "absent"})
    assert r.forced_missing == ["absent"]
    assert "forced oligo" not in caplog.text


# ------------------------------------------------------- config, gz inputs

@pytest.mark.parametrize("section, warnings", [("common", 0), ("check", 1)])
def test_common_temp_dir_does_not_warn_in_check(dataset, tmp_path, run_cli, capsys,
                                                section, warnings):
    """A common temp_dir is meant for evaluate and compare, where it has an effect."""
    config = tmp_path / "config.json"
    config.write_text(json.dumps({section: {"temp_dir": str(tmp_path / "tmp")}}))
    run_cli(["--config", config, *_check_argv(dataset)])
    assert capsys.readouterr().err.count("--temp-dir has no effect") == warnings


@pytest.mark.parametrize("fmt", ["psl", "paf"])
def test_gzipped_alignments(dataset, tmp_path, run_cli, fmt):
    """N-3: a .psl.gz or .paf.gz name was recognised, but the file was read as text."""
    gz = tmp_path / f"hits.{fmt}.gz"
    gz.write_bytes(gzip.compress(dataset[fmt].read_bytes()))
    plain_out, gz_out = tmp_path / "plain.tsv", tmp_path / "gz.tsv"
    run_cli(_check_argv(dataset, "--longest-uncovered-out", plain_out, alignments=dataset[fmt]))
    run_cli(_check_argv(dataset, "--longest-uncovered-out", gz_out, alignments=gz))
    assert gz_out.read_text() == plain_out.read_text()
    assert len(gz_out.read_text().splitlines()) > 1
