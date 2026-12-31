"""Tests for the lazy marginal-gain bait selection used by the fill command."""

import random
import time

import numpy as np
import pytest

from baitUtils.coverage_engine import OligoMapping, depth_arrays
from baitUtils.gap_filling_algorithm import (
    SelectionResult, _group_by_bait, _own_overlaps, select_baits)

L = {"chr": 1000}


def tiles(start, stop, step, length=120, ref="chr", prefix="o"):
    """One mapping per start; IDs o000, o001, ... so ID order equals start order."""
    return [
        OligoMapping(f"{prefix}{i:03d}", ref, s, s + length)
        for i, s in enumerate(range(start, stop, step))
    ]


def start_of(result, bait_id, mappings):
    return next(m.start for maps in mappings.values() for m in maps if m.oligo_id == bait_id)


def shuffled(mappings, seed=7):
    rng = random.Random(seed)
    out = {}
    for ref in sorted(mappings, reverse=True):
        maps = list(mappings[ref])
        rng.shuffle(maps)
        out[ref] = maps
    return out


@pytest.fixture
def m():
    return {"chr": tiles(0, 881, 10)}  # 89 candidates, starts 0 .. 880


@pytest.fixture
def m_double():
    # Two independent tilings, so that every position can reach depth 2.
    return {"chr": tiles(0, 881, 10) + tiles(0, 881, 10, prefix="p")}


def test_single_gap_needs_nine_baits(m):
    r = select_baits(m, L, spacing=0)
    assert isinstance(r, SelectionResult)
    assert len(r.selected) == 9 and r.uncovered_bases == 0 and r.stop_reason == "complete"
    starts = [start_of(r, b, m) for b in r.selected]
    assert starts == [0, 120, 240, 360, 480, 600, 720, 840, 880]
    assert [r.gains[b] for b in r.selected] == [120] * 8 + [40]
    assert r.depth["chr"].dtype == np.int32 and r.depth["chr"].min() >= 1


def test_depth_two_reaches_two_everywhere(m_double):
    r = select_baits(m_double, L, min_coverage=2, spacing=0)
    assert r.depth["chr"].min() >= 2 and len(r.selected) == 19
    assert r.uncovered_bases == 0 and r.stop_reason == "complete"


def test_fractional_min_coverage_counts_depth_one_as_uncovered(m_double):
    r = select_baits(m_double, L, min_coverage=1.5, spacing=0)
    assert r.depth["chr"].min() >= 2


def test_spacing_respected(m):
    r = select_baits(m, L, spacing=200)
    starts = sorted(start_of(r, b, m) for b in r.selected)
    assert starts == [0, 200, 400, 600, 800]
    assert r.uncovered_bases == 400


def test_budget_stops_selection(m):
    r = select_baits(m, L, spacing=0, max_baits=3)
    assert len(r.selected) == 3 and r.stop_reason == "budget"
    assert all(g == 120 for g in r.gains.values())
    assert r.uncovered_bases == 1000 - 360


def test_forced_baits_first_and_not_duplicated(m):
    r = select_baits(m, L, spacing=0, forced=["o000"])
    assert r.selected[0] == "o000" and "o000" in r.forced
    assert r.selected.count("o000") == 1
    assert r.gains[r.selected[1]] == 120  # next pick is not redundant with o000


def test_forced_baits_not_counted_in_budget(m):
    r = select_baits(m, L, spacing=0, forced=["o001", "o000"], max_baits=2)
    assert r.selected[:2] == ["o000", "o001"]
    assert len(r.selected) == 4 and r.stop_reason == "budget"
    assert r.gains["o000"] == 120 and r.gains["o001"] == 10


def test_forced_ids_missing_are_reported(m):
    r = select_baits(m, L, forced=["o000", "absent"])
    assert r.forced_missing == ["absent"]
    assert "absent" not in r.selected and r.forced == {"o000"}


def test_multi_locus_bait_preferred():
    # X maps to chrA 0-120 and chrB 0-120, Y maps to chrA 0-120 only
    m2 = {
        "chrA": [OligoMapping("Y", "chrA", 0, 120), OligoMapping("X", "chrA", 0, 120)],
        "chrB": [OligoMapping("X", "chrB", 0, 120)],
    }
    r = select_baits(m2, {"chrA": 120, "chrB": 120})
    assert r.selected[0] == "X" and r.gains["X"] == 240
    assert r.selected == ["X"] and r.stop_reason == "complete"


def test_overlapping_own_hits_are_not_counted_twice():
    # Z has two hits on chr 0-120 and W has one; at min_coverage 1 each closes
    # the same 120 positions, so they tie on gain and the bait ID decides.
    m4 = {"chr": [OligoMapping("Z", "chr", 0, 120, hit_id="1"),
                  OligoMapping("Z", "chr", 0, 120, hit_id="2"),
                  OligoMapping("W", "chr", 0, 120)]}
    r = select_baits(m4, {"chr": 120})
    assert r.selected == ["W"] and r.gains["W"] == 120
    z_alone = select_baits({"chr": m4["chr"][:2]}, {"chr": 120})
    assert z_alone.gains["Z"] == 120 and z_alone.depth["chr"].max() == 2


def test_overlapping_own_hits_close_a_depth_two_deficit():
    m5 = {"chr": [OligoMapping("Z", "chr", 0, 120, hit_id="1"),
                  OligoMapping("Z", "chr", 0, 120, hit_id="2")]}
    r = select_baits(m5, {"chr": 120}, min_coverage=2)
    assert r.selected == ["Z"] and r.gains["Z"] == 240
    assert r.depth["chr"].min() == 2 and r.stop_reason == "complete"


def test_partially_overlapping_own_hits():
    # Hits 0-100 and 50-150 overlap on 50-100; depth there is already 1.
    m6 = {"chr": [OligoMapping("f", "chr", 50, 100),
                  OligoMapping("Z", "chr", 0, 100, hit_id="1"),
                  OligoMapping("Z", "chr", 50, 150, hit_id="2")]}
    r = select_baits(m6, {"chr": 150}, min_coverage=2, forced=["f"])
    # deficits: 0-50 -> 2 (mult 1), 50-100 -> 1 (mult 2), 100-150 -> 2 (mult 1)
    assert r.gains["Z"] == 50 + 50 + 50


def bait_on(ref, intervals, bait="Z"):
    """Grouped mappings of one bait, one hit per interval, as _own_overlaps takes them."""
    hits = [OligoMapping(bait, ref, s, e, hit_id=str(i)) for i, (s, e) in enumerate(intervals)]
    return _group_by_bait({ref: hits}, {ref: max(e for _s, e in intervals)})[bait]


def test_own_overlap_clusters_not_whole_span():
    maps = bait_on("chr", [(0, 120), (60, 180), (9_000_000, 9_000_120)])
    assert _own_overlaps(maps)["chr"] == [(0, 180, [(0, 120), (60, 180)])]


def test_own_overlap_clusters_are_chained_and_sorted():
    # 0-100, 90-200 and 190-300 form one cluster by chaining; 300-400 only
    # touches it and stays single; 500-600 occurs twice.
    maps = bait_on("chr", [(500, 600), (190, 300), (300, 400), (0, 100), (500, 600), (90, 200)])
    assert _own_overlaps(maps)["chr"] == [
        (0, 300, [(0, 100), (90, 200), (190, 300)]),
        (500, 600, [(500, 600), (500, 600)]),
    ]
    assert _own_overlaps(bait_on("chr", [(0, 100), (100, 200)])) == {}


def test_gain_with_distant_own_locus():
    hits = [(0, 120), (60, 180), (9_000_000, 9_000_120)]
    m7 = {"chr": [OligoMapping("Z", "chr", s, e, hit_id=str(i)) for i, (s, e) in enumerate(hits)]}
    r = select_baits(m7, {"chr": 10_000_000})
    assert r.gains["Z"] == 180 + 120


def test_own_overlap_gain_matches_per_position_definition():
    # Random baits with several own hits, random prior depth and mask: the gain
    # equals sum(min(mult, deficit)) over an array of the whole reference.
    rng = random.Random(3)
    n = 200

    def random_hits(bait):
        hits = []
        for i in range(rng.randint(1, 6)):
            s = rng.randrange(n - 1)
            hits.append(OligoMapping(bait, "chr", s, min(n, s + rng.randint(1, 50)), hit_id=str(i)))
        return hits

    for _ in range(200):
        prior, z = random_hits("f"), random_hits("Z")
        mask = np.array([rng.random() < 0.8 for _ in range(n)])
        depth, mult = np.zeros(n, dtype=int), np.zeros(n, dtype=int)
        for h in prior:
            depth[h.start:h.end] += 1
        for h in z:
            mult[h.start:h.end] += 1
        for threshold in (1, 3):
            r = select_baits({"chr": prior + z}, {"chr": n}, min_coverage=threshold,
                             forced=["f"], mask={"chr": mask})
            expected = int(np.minimum(mult, np.maximum(threshold - depth, 0))[mask].sum())
            assert r.gains.get("Z", 0) == expected


def test_min_contribution_threshold():
    # only candidate overlaps the 4 uncovered bases left
    m3 = {"chr": [OligoMapping("c", "chr", 0, 4)]}
    lengths = {"chr": 4}
    r = select_baits(m3, lengths, min_contribution=5)
    assert r.selected == [] and r.stop_reason == "no_gain" and r.uncovered_bases == 4
    assert select_baits(m3, lengths, min_contribution=4).selected == ["c"]


def test_gain_counts_blocks_only():
    # A spliced alignment: only the two blocks add depth and count as gain.
    mp = OligoMapping("s", "chr", 0, 100, blocks=[(0, 30), (70, 100)])
    r = select_baits({"chr": [mp]}, {"chr": 100})
    assert r.gains["s"] == 60 and r.uncovered_bases == 40
    assert r.depth["chr"][30:70].sum() == 0


def test_gc_tie_break_prefers_balanced_reference_slice():
    seq = "G" * 120 + "GA" * 60  # GC 1.0, then 0.5
    maps = {"chr": [OligoMapping("a", "chr", 0, 120), OligoMapping("b", "chr", 120, 240)]}
    r = select_baits(maps, {"chr": 240}, sequences={"chr": seq})
    assert r.selected == ["b", "a"]
    assert select_baits(maps, {"chr": 240}).selected == ["a", "b"]


def test_input_order_does_not_change_result(m):
    assert select_baits(m, L).selected == select_baits(shuffled(m), L).selected
    assert (select_baits(m, L, spacing=200).selected
            == select_baits(shuffled(m), L, spacing=200).selected)


def scaling_case():
    """2 Mb reference, 20k random 120 bp candidates (seed 1)."""
    rng = np.random.default_rng(1)
    starts = rng.integers(0, 2_000_000 - 120, size=20_000)
    return {"chr": [OligoMapping(f"r{i:05d}", "chr", int(s), int(s) + 120)
                    for i, s in enumerate(starts)]}


def test_scaling_audit_case_under_five_seconds():
    m_big = scaling_case()
    t = time.perf_counter()
    r = select_baits(m_big, {"chr": 2_000_000}, spacing=30)
    elapsed = time.perf_counter() - t
    print(f"select_baits audit case: {elapsed:.2f} s, {len(r.selected)} baits, "
          f"{r.uncovered_bases} uncovered bases")
    assert elapsed < 5.0
    assert r.stop_reason == "no_gain" and len(r.selected) > 0


def test_scaling_case_closes_every_coverable_base():
    m_big = scaling_case()
    r = select_baits(m_big, {"chr": 2_000_000}, spacing=0)
    all_candidates = depth_arrays(m_big["chr"], {"chr": 2_000_000})["chr"]
    assert r.uncovered_bases == int((all_candidates == 0).sum())
    assert r.stop_reason == "no_gain"


def test_gc_tie_break_counts_acgt_only():
    # same GC over A, C, G and T; lower case and N do not change the order
    seq = "gc" * 30 + "N" * 60 + "GCAT" * 30
    maps = {"chr": [OligoMapping("b", "chr", 120, 240), OligoMapping("a", "chr", 0, 120)]}
    r = select_baits(maps, {"chr": 240}, sequences={"chr": seq})
    # a: GC 1.0 over its 60 ACGT bases; b: GC 0.5
    assert r.selected == ["b", "a"]


def test_min_contribution_zero_selects_no_zero_gain_bait():
    """N-16 on the new selection: --min-contribution 0 neither crashes nor picks useless baits."""
    maps = {"chr": [OligoMapping("a", "chr", 0, 120), OligoMapping("b", "chr", 10, 100)]}
    r = select_baits(maps, {"chr": 200}, min_contribution=0)
    assert r.selected == ["a"] and r.stop_reason == "no_gain"
