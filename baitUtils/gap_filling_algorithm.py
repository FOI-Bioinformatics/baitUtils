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
    uncovered_bases: int            # bases with final depth < min_coverage
    stop_reason: str                # "complete" | "budget" | "no_gain"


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


def _own_overlaps(bait_maps: List[_BaitMapping]) -> Dict[str, Tuple[int, int, List[Tuple[int, int]]]]:
    """
    References on which the bait's own blocks overlap, with the span (lo, hi)
    and all of the bait's blocks on that reference.
    """
    per_ref: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    for ref, _start, _end, blocks in bait_maps:
        per_ref[ref].extend(blocks)
    out = {}
    for ref, blocks in per_ref.items():
        if len(blocks) < 2:
            continue
        blocks.sort()
        reach = blocks[0][1]
        for s, e in blocks[1:]:
            if s < reach:
                out[ref] = (blocks[0][0], max(e for _s, e in blocks), blocks)
                break
            reach = max(reach, e)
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
      not found are reported in one warning.
    - Budget: max_baits counts non-forced baits only.
    - Stop rules: selection stops when no bait has gain >= min_contribution
      (stop_reason "complete" if no uncovered base is left, otherwise
      "no_gain") or when max_baits non-forced baits are selected ("budget",
      unless coverage is complete).

    A bait's gain cannot increase as depth grows, so gains are evaluated
    lazily: a heap holds the last computed gain of each bait as an upper
    bound, and a bait is accepted only when its recomputed key still ranks
    first. Coordinates are 0-based, half-open.
    """
    if isinstance(forced, str):
        forced = [forced]
    baits = _group_by_bait(mappings, lengths)
    overlaps = {bait: ov for bait, maps in baits.items() if (ov := _own_overlaps(maps))}
    depth = {ref: np.zeros(n, dtype=np.int32) for ref, n in lengths.items()}
    starts: Dict[str, List[int]] = defaultdict(list)
    # Depth is an integer, so depth < min_coverage equals depth < ceil(min_coverage).
    threshold = math.ceil(min_coverage)

    def mapping_gains(bait: str) -> List[int]:
        return [
            sum(int(np.count_nonzero(depth[ref][s:e] < threshold)) for s, e in blocks)
            for ref, _start, _end, blocks in baits[bait]
        ]

    def bait_gain(bait: str, per_mapping: List[int]) -> int:
        ov = overlaps.get(bait)
        if ov is None:
            return sum(per_mapping)
        total = sum(g for (ref, _s, _e, _b), g in zip(baits[bait], per_mapping)
                    if ref not in ov)
        for ref, (lo, hi, blocks) in ov.items():
            mult = np.zeros(hi - lo, dtype=np.int32)
            for s, e in blocks:
                mult[s - lo:e - lo] += 1
            deficit = np.maximum(threshold - depth[ref][lo:hi], 0)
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
    n_missing = len(forced_ids) - len(forced_found)
    if n_missing:
        logger.warning("%d forced oligo(s) not found among the candidate mappings", n_missing)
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

    uncovered = sum(int(np.count_nonzero(arr < threshold)) for arr in depth.values())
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
    )


# ---------------------------------------------------------------------------
# Multi-pass selection still used by fill; removed when fill moves to select_baits.
# ---------------------------------------------------------------------------

class CoveragePatternAnalyzer:
    """Analyzes coverage patterns to identify difficult regions."""
    
    @staticmethod
    def analyze_coverage_patterns(
        uncovered: Dict[str, List[Tuple[int, int]]],
        all_mappings: Dict[str, List[OligoMapping]]
    ) -> Dict[str, float]:
        """Analyze coverage patterns to identify difficult or under-covered regions."""
        difficulty_scores = {}
        coverage_options = defaultdict(int)
        
        for ref_id, mappings in all_mappings.items():
            for mapping in mappings:
                for ustart, uend in uncovered.get(ref_id, []):
                    if min(mapping.end, uend) - max(mapping.start, ustart) > 0:
                        key = (ref_id, ustart, uend)
                        coverage_options[key] += 1
        
        for (ref_id, ustart, uend), options in coverage_options.items():
            difficulty = 1.0 / (1.0 + math.log(1 + options))
            region_key = f"{ref_id}:{ustart}-{uend}"
            difficulty_scores[region_key] = difficulty
        
        return difficulty_scores


class OligoScorer:
    """Scores oligos for selection based on multiple criteria."""
    
    @staticmethod
    def calculate_gc_content(sequence: str) -> float:
        """Calculate GC content of a sequence."""
        if not sequence:
            return 0.0
        gc_count = sequence.count('G') + sequence.count('C')
        return gc_count / len(sequence)
    
    @staticmethod
    def score_oligo(
        m: OligoMapping,
        uncovered: Dict[str, List[Tuple[int, int]]],
        min_contribution: int,
        unique_region_bonus: float = 2.0,
        coverage_threshold: float = 0.8,
        difficulty_scores: Optional[Dict[str, float]] = None,
        sequence: Optional[str] = None,
        gc_weight: float = 0.2,
        optimal_gc: float = 0.5,
        length_weight: float = 1.5
    ) -> float:
        """
        Enhanced oligo scoring that considers uncovered region lengths, coverage efficiency,
        region difficulty, sequence-based GC content, and unique coverage bonuses.
        """
        overlap_regions = []
        total_overlap = 0
        difficulty_bonus = 0
        max_region_length = 0
        length_weighted_overlap = 0
        
        # Calculate overlaps
        for (ustart, uend) in uncovered.get(m.ref_id, []):
            region_length = uend - ustart
            overlap = min(m.end, uend) - max(m.start, ustart)
            
            if overlap > 0:
                length_weighted_overlap += overlap * math.log2(region_length)
                max_region_length = max(max_region_length, region_length)
                overlap_regions.append((overlap, region_length))
                total_overlap += overlap
                
                if difficulty_scores:
                    region_key = f"{m.ref_id}:{ustart}-{uend}"
                    difficulty_bonus += overlap * difficulty_scores.get(region_key, 0)
        
        # A candidate that adds nothing scores 0 (also with --min-contribution 0,
        # where max_region_length would be 0 below).
        if total_overlap == 0 or total_overlap < min_contribution:
            return 0.0
        
        oligo_length = m.end - m.start
        coverage_efficiency = total_overlap / oligo_length
        length_bonus = math.log2(max_region_length) * length_weight
        
        base_score = (total_overlap + length_weighted_overlap) * \
                    (1.0 + coverage_efficiency + length_bonus)

        if difficulty_bonus > 0:
            base_score *= (1.0 + difficulty_bonus)
        
        # Sequence-based GC scoring
        if sequence:
            gc_content = OligoScorer.calculate_gc_content(sequence)
            gc_penalty = abs(gc_content - optimal_gc)
            sequence_score = 1.0 - (gc_weight * gc_penalty)
            base_score *= sequence_score
        
        # Unique coverage bonus
        unique_coverage_bonus = 0
        for overlap, region_length in overlap_regions:
            if region_length < 2 * oligo_length:
                coverage_ratio = overlap / region_length
                if coverage_ratio > coverage_threshold:
                    bonus_scale = coverage_ratio * unique_region_bonus * \
                                 math.log2(region_length)
                    unique_coverage_bonus += overlap * bonus_scale

        return base_score + unique_coverage_bonus


class SpacingConstraintChecker:
    """Checks spacing constraints for oligo selection."""
    
    @staticmethod
    def can_select_oligo(
        selected_positions: Dict[str, List[Tuple[int, int]]],
        candidate: OligoMapping,
        spacing: int
    ) -> bool:
        """Check if candidate oligo respects the required spacing from previously selected oligos."""
        positions = selected_positions.get(candidate.ref_id, [])
        if not positions:
            return True

        idx = bisect.bisect_left(positions, (candidate.start, candidate.end))

        if idx > 0:
            prev_start, _ = positions[idx - 1]
            if abs(candidate.start - prev_start) < spacing:
                return False

        if idx < len(positions):
            next_start, _ = positions[idx]
            if abs(next_start - candidate.start) < spacing:
                return False

        return True


class GreedySelector:
    """Implements greedy selection algorithm for gap filling."""
    
    def __init__(self):
        """Initialize greedy selector."""
        self.pattern_analyzer = CoveragePatternAnalyzer()
        self.oligo_scorer = OligoScorer()
        self.spacing_checker = SpacingConstraintChecker()
    
    def single_pass_greedy(
        self,
        all_mappings: Dict[str, List[OligoMapping]],
        uncovered: Dict[str, List[Tuple[int, int]]],
        selected: Set[Tuple[str, str, str]],
        spacing_distance: int,
        min_contribution: int,
        sequences: Optional[Dict[str, str]] = None,
        max_oligos_per_pass: Optional[int] = None
    ) -> Set[Tuple[str, str, str]]:
        """Perform a single pass of greedy selection; returns selected mapping keys."""
        selected_positions = defaultdict(list)
        for ref_id, mlist in all_mappings.items():
            for m in mlist:
                if m.key in selected:
                    bisect.insort(selected_positions[ref_id], (m.start, m.end))

        difficulty_scores = self.pattern_analyzer.analyze_coverage_patterns(
            uncovered, all_mappings
        )

        candidate_list = []
        for ref_id, mlist in all_mappings.items():
            for m in mlist:
                if m.key in selected:
                    continue

                seq_slice = None
                if sequences and ref_id in sequences:
                    seq_slice = sequences[ref_id][m.start:m.end]

                sc = self.oligo_scorer.score_oligo(
                    m,
                    uncovered,
                    min_contribution,
                    difficulty_scores=difficulty_scores,
                    sequence=seq_slice
                )

                if sc > 0:
                    candidate_list.append((sc, m))

        candidate_list.sort(key=lambda x: x[0], reverse=True)

        new_selected = set()
        changes = False

        for sc, cand_oligo in candidate_list:
            if max_oligos_per_pass and len(new_selected) >= max_oligos_per_pass:
                break

            if self.spacing_checker.can_select_oligo(
                selected_positions, cand_oligo, spacing_distance
            ):
                new_selected.add(cand_oligo.key)
                bisect.insort(
                    selected_positions[cand_oligo.ref_id],
                    (cand_oligo.start, cand_oligo.end)
                )
                changes = True

        if changes:
            logging.debug(f"Selected {len(new_selected)} new oligos in this pass")
        else:
            logging.debug("No new oligos selected in this pass")

        return new_selected


class MultiPassSelector:
    """Implements multi-pass selection algorithm for gap filling."""
    
    def __init__(self):
        """Initialize multi-pass selector."""
        self.greedy_selector = GreedySelector()
    
    def multi_pass_selection(
        self,
        all_mappings: Dict[str, List[OligoMapping]],
        forced_oligos: Set[str],
        coverage_calculator,  # Function to calculate coverage
        min_coverage: float,
        spacing_distance: int,
        min_contribution: int,
        max_passes: int,
        max_oligos_per_pass: Optional[int] = None,
        sequences: Optional[Dict[str, str]] = None,
        uncovered_length_cutoff: int = 0,
        stall_rounds: int = 3
    ) -> Set[Tuple[str, str, str]]:
        """
        Perform multi-pass selection until coverage stops improving or
        max_passes is reached. Returns the keys of the selected mappings;
        every mapping of a forced oligo is selected up front.
        """
        selected_oligos = {m.key for mlist in all_mappings.values() for m in mlist
                           if m.oligo_id in forced_oligos}
        prev_uncovered = float('inf')
        stall_count = 0

        pass_num = 1
        while pass_num <= max_passes:
            logging.info(f"Multi-pass iteration {pass_num}/{max_passes}")

            uncovered_regions, total_uncovered = coverage_calculator(
                selected_oligos, all_mappings, min_coverage
            )
            
            uncovered_count = sum(
                1 for regions in uncovered_regions.values()
                for start, end in regions
                if end - start >= uncovered_length_cutoff
            )
            
            logging.info(f"Uncovered bases: {total_uncovered:,}")
            logging.info(f"Uncovered regions >= {uncovered_length_cutoff}bp: {uncovered_count}")

            # Progress is measured in uncovered bases. The region count is not a
            # measure of progress: filling the middle of a gap splits it in two.
            # A pass can add depth without clearing a base when --min-coverage is
            # above 1, so several passes without fewer uncovered bases are allowed.
            if total_uncovered >= prev_uncovered:
                stall_count += 1
                logging.info(f"No fewer uncovered bases. Stall count: {stall_count}/{stall_rounds}")
                if stall_count >= stall_rounds:
                    logging.info(f"Stopping after {stall_rounds} pass(es) without fewer uncovered bases.")
                    break
            else:
                stall_count = 0
                prev_uncovered = total_uncovered

            if total_uncovered == 0:
                logging.info("Every base reaches the minimum coverage.")
                break

            newly_selected = self.greedy_selector.single_pass_greedy(
                all_mappings,
                uncovered_regions,
                selected_oligos,
                spacing_distance,
                min_contribution,
                sequences,
                max_oligos_per_pass
            )

            if not newly_selected:
                logging.info("No new oligos selected; coverage can't be improved further.")
                break

            old_count = len(selected_oligos)
            selected_oligos.update(newly_selected)
            new_count = len(selected_oligos)
            logging.info(f"Pass {pass_num}: selected {new_count - old_count} new oligos. "
                        f"Total now: {new_count}")

            pass_num += 1

        return selected_oligos