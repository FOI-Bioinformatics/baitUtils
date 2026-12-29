"""Duplicate baits (identical or reverse complement) in stats."""

import pandas as pd
import pytest

from baitUtils.plotting_utils import validate_columns
from baitUtils.sequence_statistics import SequenceStatsCalculator, find_duplicates

X = "ACGTTGCAGGATCCGATTACAGGCATCGAT"
Y = "TTGACCGGTAACCTGAGGCTTAAGCGCATA"
X_RC = "ATCGATGCCTGTAATCGGATCCTGCAACGT"
SUMMARY_LINE = "Duplicate baits (identical or reverse complement): "


def _write_fasta(path, records):
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
    return path


def _fasta_records(path):
    lines = path.read_text().split()
    return [(name[1:], seq) for name, seq in zip(lines[::2], lines[1::2])]


def _stats(run_cli, fasta, out, *extra, threads=1):
    run_cli(["stats", "-i", fasta, "-o", out, "-p", threads, *extra])
    return pd.read_csv(out / "sequence_statistics.tsv", sep="\t", keep_default_na=False)


def test_identical_and_revcomp_and_case():
    d = find_duplicates([("a", "ACGTTG"), ("b", "acgttg"), ("c", "CAACGT"), ("d", "GGGGGG")])
    assert d == {"b": "a", "c": "a"}


def test_duplicate_points_to_first_occurrence():
    d = find_duplicates(iter([("a", "CAACGT"), ("b", "ACGTTG"), ("c", "CAACGT")]))
    assert d == {"b": "a", "c": "a"}


def test_iupac_codes_are_complemented():
    # R (A/G) complements to Y (C/T): YACGTT is the reverse complement of AACGTR,
    # RACGTT is not
    d = find_duplicates([("a", "AACGTR"), ("b", "RACGTT"), ("c", "YACGTT")])
    assert d == {"c": "a"}


@pytest.mark.parametrize("threads", [1, 2])
def test_stats_column_and_filter(tmp_path, run_cli, threads):
    fasta = _write_fasta(tmp_path / "baits.fasta", [("x", X), ("x_copy", X), ("y", Y)])
    out = tmp_path / "out"
    df = _stats(run_cli, fasta, out, "-f", "--remove-duplicates", threads=threads)

    assert list(df["sequence_id"]) == ["x", "x_copy", "y"]
    assert list(df["duplicate_of"]) == ["", "x", ""]
    assert list(df["kept"]) == [True, False, True]
    assert [n for n, _ in _fasta_records(out / "filtered_sequences.fasta")] == ["x", "y"]
    summary = (out / "summary.txt").read_text()
    assert SUMMARY_LINE + "1\n" in summary
    assert "Sequences kept: 2\n" in summary


def test_without_option_duplicates_are_only_reported(tmp_path, run_cli):
    fasta = _write_fasta(tmp_path / "baits.fasta", [("x", X), ("x_copy", X), ("y", Y)])
    out = tmp_path / "out"
    df = _stats(run_cli, fasta, out, "-f")

    assert list(df["duplicate_of"]) == ["", "x", ""]
    assert list(df["kept"]) == [True, True, True]
    assert [n for n, _ in _fasta_records(out / "filtered_sequences.fasta")] == ["x", "x_copy", "y"]
    assert SUMMARY_LINE + "1\n" in (out / "summary.txt").read_text()


def test_remove_duplicates_does_not_imply_filter(tmp_path, run_cli):
    fasta = _write_fasta(tmp_path / "baits.fasta", [("x", X), ("x_copy", X)])
    out = tmp_path / "out"
    _stats(run_cli, fasta, out, "--remove-duplicates")

    assert not (out / "filtered_sequences.fasta").exists()


def test_soft_masked_input_keeps_its_case(tmp_path, run_cli):
    masked = X[:10].lower() + X[10:]
    fasta = _write_fasta(tmp_path / "baits.fasta",
                         [("x", masked), ("x_rc", X_RC.lower()), ("y", Y.lower())])
    out = tmp_path / "out"
    df = _stats(run_cli, fasta, out, "-f", "--remove-duplicates")

    assert list(df["duplicate_of"]) == ["", "x", ""]
    assert _fasta_records(out / "filtered_sequences.fasta") == [("x", masked), ("y", Y.lower())]


def test_repeated_record_id_keeps_the_first_record(tmp_path, run_cli):
    fasta = _write_fasta(tmp_path / "baits.fasta", [("x", X), ("x", X)])
    out = tmp_path / "out"
    df = _stats(run_cli, fasta, out, "-f", "--remove-duplicates")

    assert list(df["duplicate_of"]) == ["", "x"]
    assert list(df["kept"]) == [True, False]
    assert _fasta_records(out / "filtered_sequences.fasta") == [("x", X)]


@pytest.mark.parametrize("threads", [1, 2])
def test_remove_duplicates_keeps_first_copy_passing_filters(tmp_path, run_cli, threads):
    # the first copy is soft-masked and fails --max-mask; the second copy passes
    # and is kept; the third copy passes too but is a duplicate of a kept copy
    fasta = _write_fasta(tmp_path / "baits.fasta",
                         [("x_masked", X.lower()), ("x", X), ("x_rc", X_RC), ("y", Y)])
    out = tmp_path / "out"
    df = _stats(run_cli, fasta, out, "-f", "--max-mask", "10", "--remove-duplicates", threads=threads)

    assert list(df["duplicate_of"]) == ["", "x_masked", "x_masked", ""]
    assert list(df["kept"]) == [False, True, False, True]
    assert [n for n, _ in _fasta_records(out / "filtered_sequences.fasta")] == ["x", "y"]


def test_remove_duplicates_when_no_copy_passes(tmp_path, run_cli):
    fasta = _write_fasta(tmp_path / "baits.fasta", [("x1", X.lower()), ("x2", X.lower()), ("y", Y)])
    out = tmp_path / "out"
    df = _stats(run_cli, fasta, out, "-f", "--max-mask", "10", "--remove-duplicates")

    assert list(df["duplicate_of"]) == ["", "x1", ""]
    assert list(df["kept"]) == [False, False, True]
    assert [n for n, _ in _fasta_records(out / "filtered_sequences.fasta")] == ["y"]


def test_summary_duplicate_count_has_thousands_separator(tmp_path):
    results = [{"kept": False, "duplicate_of": "" if i == 0 else "a"} for i in range(1235)]
    path = tmp_path / "summary.txt"
    SequenceStatsCalculator()._export_summary(results, path)
    assert SUMMARY_LINE + "1,234\n" in path.read_text()


def test_plot_default_columns_skip_duplicate_of():
    # Numeric bait IDs make pandas read duplicate_of as a numeric column
    df = pd.DataFrame({"duplicate_of": [None, 1.0], "gc_content": [40.0, 50.0]})
    assert validate_columns(df, None, ["histogram"]) == ["gc_content"]
