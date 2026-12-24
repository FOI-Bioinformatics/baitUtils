"""Tests for the numpy coverage engine."""

import logging
import shutil
import subprocess
from itertools import chain
from types import SimpleNamespace

import numpy as np
import pytest

from baitUtils.coverage_engine import (
    depth_arrays,
    depth_runs,
    mappings_from_hits,
    read_reference,
    uncovered_regions,
)
from baitUtils.mapping_utils import filter_hits, parse_alignments


def _hit(t_name, blocks, q_name="q"):
    return SimpleNamespace(t_name=t_name, q_name=q_name, target_blocks=blocks)


def _depth(hits, lengths):
    maps = mappings_from_hits(hits, lengths)
    return maps, depth_arrays(chain.from_iterable(maps.values()), lengths)


def test_fixture_depth_matches_hand_counts(dataset):
    lengths = {k: len(v) for k, v in read_reference(dataset["reference"]).items()}
    hits = filter_hits(parse_alignments(dataset["psl"]), min_identity=90, min_length=100)
    depth = depth_arrays(chain.from_iterable(mappings_from_hits(hits, lengths).values()), lengths)
    assert {k: int((v > 0).sum()) for k, v in depth.items()} == dataset["expected"]["covered"]
    unc, total = uncovered_regions(depth, 1)
    assert dataset["expected"]["hole"][1:] in unc["chrA"]
    assert (2940, 3000) in unc["chrA"] and (1920, 2000) in unc["chrB"]
    assert total == 3000 + 2000 - 2640 - 1920


def test_gapped_hit_leaves_target_insert_uncovered():
    _, depth = _depth([_hit("r", [(0, 60), (70, 130)])], {"r": 200})
    d = depth["r"]
    assert d.dtype == np.int32
    assert d[60:70].sum() == 0 and d[0:60].min() == 1 and d[70:130].min() == 1


def test_unknown_target_skipped_with_one_warning(caplog):
    hits = [_hit("chrZ", [(0, 50)]), _hit("chrZ", [(10, 60)])]
    with caplog.at_level(logging.WARNING):
        mappings = mappings_from_hits(hits, {"r": 200})
    assert mappings == {} and "2 hits" in caplog.text
    assert len([r for r in caplog.records if r.levelname == "WARNING"]) == 1


def test_blocks_clipped_to_reference_length():
    maps, depth = _depth([_hit("r", [(150, 260)])], {"r": 200})
    m = maps["r"][0]
    assert m.end == 200 and depth["r"][150:200].min() == 1


def test_mappings_sorted_with_running_hit_ids():
    maps = mappings_from_hits([_hit("r", [(50, 80)]), _hit("r", [(0, 30)])], {"r": 100})
    assert [m.start for m in maps["r"]] == [0, 50]
    assert [m.hit_id for m in maps["r"]] == ["1", "0"]


def test_depth_runs_round_trip():
    arr = np.array([0, 0, 2, 2, 1, 0], dtype=np.int32)
    assert depth_runs(arr) == [(0, 2, 0), (2, 4, 2), (4, 5, 1), (5, 6, 0)]


def test_reference_with_no_hits_is_fully_uncovered():
    _, depth = _depth([_hit("r", [(0, 100)])], {"r": 100, "empty": 500})
    unc, total = uncovered_regions(depth, 1)
    assert unc["empty"] == [(0, 500)] and "r" not in unc and total == 500


@pytest.mark.skipif(shutil.which("bedtools") is None, reason="requires bedtools")
def test_depth_runs_equal_bedtools_genomecov(dataset, tmp_path):
    lengths = {k: len(v) for k, v in read_reference(dataset["reference"]).items()}
    hits = filter_hits(parse_alignments(dataset["psl"]), min_identity=90, min_length=100)
    maps = mappings_from_hits(hits, lengths)
    depth = depth_arrays(chain.from_iterable(maps.values()), lengths)
    bed = tmp_path / "blocks.bed"
    with open(bed, "w") as fh:
        for ref in sorted(maps):
            for m in maps[ref]:
                for s, e in m.blocks:
                    fh.write(f"{ref}\t{s}\t{e}\n")
    genome = tmp_path / "genome.txt"
    genome.write_text("".join(f"{k}\t{v}\n" for k, v in lengths.items()))
    out = subprocess.run(
        ["bedtools", "genomecov", "-bga", "-i", str(bed), "-g", str(genome)],
        capture_output=True, text=True, check=True,
    ).stdout
    expected = {}
    for line in out.splitlines():
        ref, s, e, d = line.split("\t")
        expected.setdefault(ref, []).append((int(s), int(e), int(d)))
    for ref in ("chrA", "chrB"):
        assert depth_runs(depth[ref]) == expected[ref]


def test_read_reference_is_the_one_loader(tmp_path):
    """One loader for every command: duplicates are an error, empty records are skipped."""
    from baitUtils.cli_utils import InputError
    ref = tmp_path / "ref.fa"
    ref.write_text(">a desc\nacgtN\n>empty\n>b\nGG\n")
    assert read_reference(ref) == {"a": "acgtN", "b": "GG"}  # case and N kept
    ref.write_text(">a\nACGT\n>a\nCC\n")
    with pytest.raises(InputError, match="Duplicate sequence id"):
        read_reference(ref)


def test_find_gap_intervals_n_mask():
    from baitUtils.coverage_engine import find_gap_intervals
    depth = np.array([0, 0, 0, 0, 1, 0], dtype=np.int32)
    n_mask = np.array([False, True, True, False, False, False])
    assert find_gap_intervals(depth, 1) == [(0, 4), (5, 6)]
    assert find_gap_intervals(depth, 1, n_mask) == [(0, 1), (3, 4), (5, 6)]
