#!/usr/bin/env python3

"""
gap_filling_algorithm.py

Bait selection for fill: lazy greedy marginal gain on numpy depth arrays
(select_baits). OligoMapping is defined in coverage_engine and re-exported
here.
"""

import logging
import math
import bisect
import heapq
from dataclasses import dataclass
from typing import Dict, Iterable, List, Tuple, Set, Optional
from collections import defaultdict

import numpy as np

from baitUtils.coverage_engine import Mappings, OligoMapping  # noqa: F401

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Lazy marginal-gain selection
# ---------------------------------------------------------------------------

# One mapping of a bait: (reference, start, end, blocks clipped to the reference).
_BaitMapping = Tuple[str, int, int, List[Tuple[int, int]]]


@dataclass
class SelectionResult:
    """Outcome of select_baits."""
    selected: List[str]             # bait IDs, forced first (sorted), then in selection order
    gains: Dict[str, int]           # bait ID -> depth deficit it closed when chosen
    forced: Set[str]                # forced IDs found among the candidate mappings
    depth: Dict[str, np.ndarray]    # final depth with all selected baits
    uncovered_bases: int            # bases (inside mask, if given) with final depth < min_coverage
    stop_reason: str                # "complete" | "budget" | "no_gain"
    forced_missing: List[str]       # forced IDs not among the candidate mappings, sorted


def _group_by_bait(mappings: Mappings, lengths: Dict[str, int]) -> Dict[str, List[_BaitMapping]]:
    """
    Group mappings by bait ID, clip blocks to the reference, and sort each
    bait's mappings so that the result does not depend on input order.
    Mappings on references absent from lengths are ignored.
    """
    rows: Dict[str, List[Tuple[str, int, int, str, List[Tuple[int, int]]]]] = {}
    for maps in mappings.values():
        for m in maps:
            n = lengths.get(m.ref_id)
            if n is None:
                continue
            blocks = [(max(0, int(s)), min(n, int(e))) for s, e in m.blocks]
            blocks = [(s, e) for s, e in blocks if e > s]
            if blocks:
                rows.setdefault(m.oligo_id, []).append(
                    (m.ref_id, int(m.start), int(m.end), str(m.hit_id), blocks))
    return {
        bait: [(ref, start, end, blocks) for ref, start, end, _hit, blocks in sorted(maps)]
        for bait, maps in rows.items()
    }


def _own_overlaps(bait_maps: List[_BaitMapping]) -> Dict[str, List[Tuple[int, int, List[Tuple[int, int]]]]]:
    """
    Clusters of the bait's own overlapping blocks, per reference. A cluster
    is a set of two or more blocks chained by overlap (touching blocks do
    not overlap), given as (lo, hi, blocks) with its merged span; clusters
    and blocks are sorted by start. Blocks that overlap no other block of
    the bait are in no cluster, and references without a cluster are absent.
    """
    per_ref: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    for ref, _start, _end, blocks in bait_maps:
        per_ref[ref].extend(blocks)
    out = {}
    for ref, blocks in per_ref.items():
        blocks.sort()
        groups: List[Tuple[int, int, List[Tuple[int, int]]]] = []
        for s, e in blocks:
            if groups and s < groups[-1][1]:
                lo, hi, members = groups[-1]
                members.append((s, e))
                groups[-1] = (lo, max(hi, e), members)
            else:
                groups.append((s, e, [(s, e)]))
        clusters = [g for g in groups if len(g[2]) > 1]
        if clusters:
            out[ref] = clusters
    return out


def _gc_distance(first: _BaitMapping, sequences: Optional[Dict[str, str]]) -> float:
    """
    |GC - 0.5| of the reference slice under one mapping, with GC over A, C,
    G and T (case-insensitive). 0 without sequences; 0.5 (last among ties)
    for a slice without A, C, G or T, whose GC is undefined.
    """
    ref, start, end, _blocks = first
    seq = sequences.get(ref) if sequences else None
    if not seq:
        return 0.0
    piece = seq[start:end].upper()
    gc = piece.count("G") + piece.count("C")
    acgt = gc + piece.count("A") + piece.count("T")
    if acgt == 0:
        return 0.5
    return abs(gc / acgt - 0.5)


def select_baits(
    mappings: Mappings,
    lengths: Dict[str, int],
    min_coverage: float = 1.0,
    spacing: int = 0,
    min_contribution: int = 1,
    max_baits: Optional[int] = None,
    forced: Iterable[str] = (),
    sequences: Optional[Dict[str, str]] = None,
    mask: Optional[Dict[str, np.ndarray]] = None,
) -> SelectionResult:
    """
    Select baits by lazy greedy marginal gain until coverage is complete,
    no candidate contributes enough, or the budget is used.

    Definitions:

    - Unit of selection: a bait (oligo ID). Choosing a bait adds depth 1 on
      every block of every one of its mappings, so a bait that aligns to
      several loci is credited on all of them.
    - Gain of a bait: the sum over reference positions p of
      min(mult(p), deficit(p)), where mult(p) is the number of the bait's own
      blocks that contain p and deficit(p) = max(0, ceil(min_coverage -
      depth[p])). Where the bait's own blocks do not overlap this is the
      number of block positions with depth below min_coverage; where they
      overlap, a position is credited only for the depth it still lacks.
      Depth is an integer, so a fractional min_coverage of 1.5 treats
      depth 1 as uncovered.
    - Mask: with mask (one boolean array per reference, True at assessable
      positions, for example bases that are not N and lie in a target) only
      positions inside it count, both in the gain and in uncovered_bases; a
      reference absent from mask has no assessable position. A bait whose
      blocks lie only outside the mask has gain 0 and is not selected.
      Without mask every position counts.
    - Spacing: for each mapping of the bait with positive gain, the nearest
      start of an already selected mapping on the same reference (forced
      baits included) must be at least spacing bp away. A bait that fails
      this check is discarded for the rest of the run.
    - Tie-break: larger gain, then smaller |GC - 0.5| of the reference
      sequence under the bait's first mapping (ordered by reference, start,
      end, hit ID; GC over A, C, G and T; the distance is 0 when sequences
      is None), then bait ID.
    - Forced baits: IDs in forced that occur among the mappings are applied
      first, in sorted ID order, without the spacing or min_contribution
      checks. Their gain is the value computed when each is inserted. IDs
      not found are returned in forced_missing.
    - Budget: max_baits counts non-forced baits only.
    - Stop rules: selection stops when no bait has gain >= min_contribution
      (stop_reason "complete" if no assessable base is below min_coverage,
      otherwise "no_gain") or when max_baits non-forced baits are selected
      ("budget", unless coverage is complete).

    A bait's gain cannot increase as depth grows (the mask does not change
    during the run), so gains are evaluated lazily: a heap holds the last
    computed gain of each bait as an upper bound, and a bait is accepted
    only when its recomputed key still ranks first. Coordinates are
    0-based, half-open.
    """
    if isinstance(forced, str):
        forced = [forced]
    baits = _group_by_bait(mappings, lengths)
    overlaps = {bait: ov for bait, maps in baits.items() if (ov := _own_overlaps(maps))}
    depth = {ref: np.zeros(n, dtype=np.int32) for ref, n in lengths.items()}
    starts: Dict[str, List[int]] = defaultdict(list)
    # Depth is an integer, so depth < min_coverage equals depth < ceil(min_coverage).
    threshold = math.ceil(min_coverage)
    assess: Optional[Dict[str, np.ndarray]] = None
    if mask is not None:
        assess = {}
        for ref, n in lengths.items():
            arr = mask.get(ref)
            arr = np.zeros(n, dtype=bool) if arr is None else np.asarray(arr, dtype=bool)
            if arr.shape != (n,):
                raise ValueError(f"mask for {ref} has length {arr.size}, reference length {n}")
            assess[ref] = arr

    def block_gain(ref: str, s: int, e: int) -> int:
        below = depth[ref][s:e] < threshold
        if assess is not None:
            below &= assess[ref][s:e]
        return int(np.count_nonzero(below))

    def mapping_gains(bait: str) -> List[int]:
        return [sum(block_gain(ref, s, e) for s, e in blocks)
                for ref, _start, _end, blocks in baits[bait]]

    def bait_gain(bait: str, per_mapping: List[int]) -> int:
        total = sum(per_mapping)
        # per_mapping counts every block once; recount each cluster of the
        # bait's overlapping blocks with multiplicity.
        for ref, clusters in overlaps.get(bait, {}).items():
            for lo, hi, blocks in clusters:
                mult = np.zeros(hi - lo, dtype=np.int32)
                for s, e in blocks:
                    mult[s - lo:e - lo] += 1
                    total -= block_gain(ref, s, e)
                deficit = np.maximum(threshold - depth[ref][lo:hi], 0)
                if assess is not None:
                    deficit = np.where(assess[ref][lo:hi], deficit, 0)
                total += int(np.minimum(mult, deficit).sum())
        return total

    def spacing_ok(bait: str, per_mapping: List[int]) -> bool:
        if spacing <= 0:
            return True
        for (ref, start, _end, _blocks), g in zip(baits[bait], per_mapping):
            if g <= 0:
                continue
            placed = starts.get(ref)
            if not placed:
                continue
            i = bisect.bisect_left(placed, start)
            if i < len(placed) and placed[i] - start < spacing:
                return False
            if i > 0 and start - placed[i - 1] < spacing:
                return False
        return True

    def add(bait: str) -> None:
        for ref, start, _end, blocks in baits[bait]:
            arr = depth[ref]
            for s, e in blocks:
                arr[s:e] += 1
            bisect.insort(starts[ref], start)

    selected: List[str] = []
    gains: Dict[str, int] = {}

    forced_ids = set(forced)
    forced_found = sorted(b for b in forced_ids if b in baits)
    for bait in forced_found:
        gains[bait] = bait_gain(bait, mapping_gains(bait))
        add(bait)
        selected.append(bait)

    heap = []
    for bait, maps in baits.items():
        if bait in gains:
            continue
        g = bait_gain(bait, mapping_gains(bait))
        if g >= min_contribution and g > 0:
            heap.append((-g, _gc_distance(maps[0], sequences), bait))
    heapq.heapify(heap)

    n_new = 0
    while heap and (max_baits is None or n_new < max_baits):
        _neg, gcd, bait = heapq.heappop(heap)
        per_mapping = mapping_gains(bait)
        g = bait_gain(bait, per_mapping)
        if g < min_contribution or g <= 0:
            continue
        key = (-g, gcd, bait)
        if heap and key > heap[0]:
            heapq.heappush(heap, key)
            continue
        if not spacing_ok(bait, per_mapping):
            continue
        add(bait)
        selected.append(bait)
        gains[bait] = g
        n_new += 1

    if assess is None:
        uncovered = sum(int(np.count_nonzero(arr < threshold)) for arr in depth.values())
    else:
        uncovered = sum(int(np.count_nonzero((arr < threshold) & assess[ref]))
                        for ref, arr in depth.items())
    if uncovered == 0:
        stop_reason = "complete"
    elif max_baits is not None and n_new >= max_baits:
        stop_reason = "budget"
    else:
        stop_reason = "no_gain"
    logger.info(
        "Selected %d bait(s) (%d forced, %d new); %d uncovered bases; stop: %s",
        len(selected), len(forced_found), n_new, uncovered, stop_reason,
    )
    return SelectionResult(
        selected=selected,
        gains=gains,
        forced=set(forced_found),
        depth=depth,
        uncovered_bases=uncovered,
        stop_reason=stop_reason,
        forced_missing=sorted(forced_ids - set(forced_found)),
    )
