"""Tests for the tile command (candidate baits from FASTA sequences)."""

import gzip

import pytest

from baitUtils.cli_utils import InputError
from baitUtils.tiling import tile_fasta, tile_positions


def write_fasta(path, records):
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
    return path


def read_records(path):
    lines = path.read_text().splitlines()
    return [(name[1:], seq) for name, seq in zip(lines[::2], lines[1::2])]


def test_positions_end_anchored():
    p = tile_positions(1000, 120, 60)
    assert p[0] == (0, 120) and p[-1] == (880, 1000) and len(p) == 16


def test_positions_exact_fit():
    assert tile_positions(240, 120, 120) == [(0, 120), (120, 240)]


def test_positions_extra_tile_reaches_end():
    assert tile_positions(250, 120, 120) == [(0, 120), (120, 240), (130, 250)]


def test_positions_bait_length_and_shorter():
    assert tile_positions(120, 120, 60) == [(0, 120)]
    assert tile_positions(119, 120, 60) == []


def test_short_sequence_skipped(tmp_path):
    fa = write_fasta(tmp_path / "in.fa", [("short", "A" * 100)])
    out = tmp_path / "out.fa"
    assert tile_fasta(fa, out) == {"sequences": 1, "tiles": 0, "skipped_short": 1, "skipped_n": 0}
    assert out.read_text() == ""


@pytest.mark.parametrize("n", ["n", "N"])
def test_n_tiles_skipped_case_insensitive(tmp_path, n):
    fa = write_fasta(tmp_path / "in.fa", [("seq1", "A" * 10 + n + "A" * 229)])
    out = tmp_path / "out.fa"
    stats = tile_fasta(fa, out, step=60)
    assert stats["skipped_n"] == 1 and stats["tiles"] == 2
    assert [name for name, _ in read_records(out)] == ["seq1_60_180", "seq1_120_240"]


def test_allow_n_keeps_tiles(tmp_path):
    fa = write_fasta(tmp_path / "in.fa", [("seq1", "A" * 10 + "n" + "A" * 229)])
    stats = tile_fasta(fa, tmp_path / "out.fa", allow_n=True)
    assert stats["skipped_n"] == 0 and stats["tiles"] == 3


def test_ids_and_case_kept(tmp_path):
    seq = "acgtACGTgg" * 24
    fa = write_fasta(tmp_path / "in.fa", [("seq1 some description", seq)])
    out = tmp_path / "out.fa"
    tile_fasta(fa, out)
    assert read_records(out) == [("seq1_0_120", seq[0:120]),
                                 ("seq1_60_180", seq[60:180]),
                                 ("seq1_120_240", seq[120:240])]


def test_gzipped_input(tmp_path):
    fa = tmp_path / "in.fa.gz"
    with gzip.open(fa, "wt") as handle:
        handle.write(">seq1\n" + "A" * 240 + "\n")
    assert tile_fasta(fa, tmp_path / "out.fa")["tiles"] == 3


def test_missing_input(tmp_path):
    out = tmp_path / "out.fa"
    with pytest.raises(InputError):
        tile_fasta(tmp_path / "absent.fa", out)
    assert not out.exists()


def test_cli_tile(tmp_path, run_cli):
    fa = write_fasta(tmp_path / "in.fa", [("seq1", "ACGT" * 60)])
    out = tmp_path / "out.fa"
    run_cli(["tile", "-i", fa, "-o", out, "--length", "120", "--step", "60"])
    assert out.read_text().count(">") == 3


def test_cli_tile_non_default_length_and_step(tmp_path, run_cli):
    seq = "ACGTTGCA" * 31 + "AC"    # 250 bp
    fa = write_fasta(tmp_path / "in.fa", [("seq1", seq)])
    out = tmp_path / "out.fa"
    run_cli(["tile", "-i", fa, "-o", out, "--length", "100", "--step", "100"])
    # tiles at 0 and 100, and one ending at the sequence end
    assert read_records(out) == [("seq1_0_100", seq[0:100]), ("seq1_100_200", seq[100:200]),
                                 ("seq1_150_250", seq[150:250])]


def test_cli_tile_allow_n(tmp_path, run_cli):
    seq = "A" * 10 + "N" + "A" * 229
    fa = write_fasta(tmp_path / "in.fa", [("seq1", seq)])
    out = tmp_path / "out.fa"
    run_cli(["tile", "-i", fa, "-o", out])
    assert [name for name, _ in read_records(out)] == ["seq1_60_180", "seq1_120_240"]
    run_cli(["tile", "-i", fa, "-o", out, "--allow-n"])
    assert [name for name, _ in read_records(out)] == ["seq1_0_120", "seq1_60_180", "seq1_120_240"]


@pytest.mark.parametrize("link", [False, True])
def test_cli_tile_output_equals_input(tmp_path, run_cli, capsys, link):
    fa = write_fasta(tmp_path / "in.fa", [("seq1", "ACGT" * 60)])
    before = fa.read_text()
    out = fa
    if link:
        out = tmp_path / "link.fa"
        out.symlink_to(fa)
    with pytest.raises(SystemExit) as exc:
        run_cli(["tile", "-i", fa, "-o", out])
    assert exc.value.code == 1
    assert fa.read_text() == before
    assert "same file" in capsys.readouterr().err


@pytest.mark.parametrize("option", ["--length", "--step"])
def test_cli_tile_rejects_zero(tmp_path, run_cli, option):
    with pytest.raises(SystemExit) as exc:
        run_cli(["tile", "-i", tmp_path / "in.fa", "-o", tmp_path / "out.fa", option, "0"])
    assert exc.value.code == 2
