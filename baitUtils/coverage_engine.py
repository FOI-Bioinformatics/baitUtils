#!/usr/bin/env python3

"""
coverage_engine.py

Shared numpy coverage engine: reference loading, hit-to-mapping conversion,
per-reference depth arrays, uncovered intervals and run-length depth. Used
by check, fill, evaluate and compare, so that every command computes depth
the same way. Coordinates are 0-based, half-open (BED convention).
"""

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple, Union

import numpy as np
from Bio import SeqIO

from baitUtils.cli_utils import InputError

logger = logging.getLogger(__name__)


@dataclass
class OligoMapping:
    """One alignment of an oligo to a reference, spanning its aligned blocks."""
    oligo_id: str
    ref_id: str
    start: int
    end: int
    score: float = 1.0
    hit_id: str = "0"
    blocks: Optional[List[Tuple[int, int]]] = None

    def __post_init__(self):
        if self.blocks is None:
            self.blocks = [(self.start, self.end)]

    @property
    def key(self) -> Tuple[str, str, str]:
        """Identifies this mapping (oligo, reference, hit) rather than the oligo alone."""
        return (self.oligo_id, self.ref_id, self.hit_id)


Mappings = Dict[str, List[OligoMapping]]


def read_reference(fasta_path: Union[str, Path]) -> Dict[str, str]:
    """
    Reference sequences by id, in file order, for every command.

    The file is parsed once. Duplicate ids are an error: the records would
    otherwise be merged and one of them silently lost. Empty records are
    skipped with a warning, since a reference of length 0 can hold no hits
    and gives empty depth arrays. Sequence case is preserved.
    """
    sequences: Dict[str, str] = {}
    empty: List[str] = []
    duplicates: List[str] = []
    for record in SeqIO.parse(str(fasta_path), "fasta"):
        if record.id in sequences or record.id in empty:
            duplicates.append(record.id)
            continue
        sequence = str(record.seq)
        if not sequence:
            empty.append(record.id)
            continue
        sequences[record.id] = sequence
    if duplicates:
        shown = ", ".join(sorted(set(duplicates))[:10])
        raise InputError(f"Duplicate sequence id(s) in {fasta_path}: {shown}. "
                         "Reference ids must be unique.")
    if empty:
        logger.warning(f"Skipped {len(empty)} empty record(s) in {fasta_path}: {', '.join(empty[:10])}")
    return sequences


def _plural(n: int, noun: str) -> str:
    return noun if n == 1 else noun + "s"


def mappings_from_hits(hits: Iterable, lengths: Dict[str, int]) -> Mappings:
    """
    Build one OligoMapping per hit, grouped by reference and sorted by start.

    hits are objects with t_name, q_name and target_blocks (PSLHit). The
    hit_id of a mapping is the running index of its hit. Blocks are clipped
    to [0, reference length). Hits on references that are absent from
    lengths, or with no block left after clipping, are skipped; one warning
    reports both numbers.
    """
    out: Mappings = {}
    skipped = 0
    clipped_away = 0
    unknown_refs = set()
    for idx, hit in enumerate(hits):
        length = lengths.get(hit.t_name)
        if length is None:
            skipped += 1
            unknown_refs.add(hit.t_name)
            continue
        blocks = []
        for s, e in hit.target_blocks:
            s, e = max(0, int(s)), min(length, int(e))
            if e > s:
                blocks.append((s, e))
        if not blocks:
            clipped_away += 1
            continue
        out.setdefault(hit.t_name, []).append(OligoMapping(
            oligo_id=hit.q_name,
            ref_id=hit.t_name,
            start=min(b[0] for b in blocks),
            end=max(b[1] for b in blocks),
            hit_id=str(idx),
            blocks=blocks,
        ))
    if skipped or clipped_away:
        parts = []
        if skipped:
            parts.append(f"{skipped} {_plural(skipped, 'hit')} on {len(unknown_refs)} "
                         f"{_plural(len(unknown_refs), 'reference')} not in the reference FASTA")
        if clipped_away:
            parts.append(f"{clipped_away} {_plural(clipped_away, 'hit')} with no block "
                         f"inside the reference after clipping")
        logger.warning("Skipped %s", "; ".join(parts))
    for maps in out.values():
        maps.sort(key=lambda m: (m.start, m.end))
    return out


def depth_arrays(
    mappings: Iterable[OligoMapping], lengths: Dict[str, int]
) -> Dict[str, np.ndarray]:
    """
    Per-reference int32 depth arrays from mapping blocks.

    Uses a difference array and a cumulative sum computed in place, so each
    reference needs one array of its length plus one. References without
    hits get an all-zero array.
    """
    diffs = {ref: np.zeros(n + 1, dtype=np.int32) for ref, n in lengths.items()}
    for m in mappings:
        diff = diffs.get(m.ref_id)
        if diff is None:
            continue
        n = len(diff) - 1
        for s, e in m.blocks:
            s, e = max(0, s), min(n, e)
            if e > s:
                diff[s] += 1
                diff[e] -= 1
    out = {}
    for ref in list(diffs):
        diff = diffs.pop(ref)
        np.cumsum(diff, out=diff)  # in place; no second full-size array
        out[ref] = diff[:-1]
    return out


def find_gap_intervals(coverage_array: np.ndarray, min_coverage: float = 1.0,
                       n_mask: Optional[np.ndarray] = None) -> List[Tuple[int, int]]:
    """
    Return half-open (start, end) intervals where depth is below min_coverage.

    Coordinates are 0-based and follow BED conventions, so an interval
    (start, end) covers positions start .. end - 1. With n_mask (True at N
    positions) N bases are not part of any gap: a gap is an uncovered stretch
    of real sequence, and a run of N splits it.
    """
    below = np.asarray(coverage_array) < min_coverage
    if n_mask is not None:
        below = below & ~np.asarray(n_mask, dtype=bool)
    if below.size == 0 or not below.any():
        return []
    padded = np.concatenate(([False], below, [False])).astype(np.int8)
    edges = np.diff(padded)
    starts = np.flatnonzero(edges == 1)
    ends = np.flatnonzero(edges == -1)
    return [(int(s), int(e)) for s, e in zip(starts, ends)]


def uncovered_regions(
    depth: Dict[str, np.ndarray], min_coverage: float
) -> Tuple[Dict[str, List[Tuple[int, int]]], int]:
    """Intervals with depth below min_coverage per reference, and the total base count."""
    regions: Dict[str, List[Tuple[int, int]]] = {}
    total = 0
    for ref, arr in depth.items():
        intervals = find_gap_intervals(arr, min_coverage)
        if intervals:
            regions[ref] = intervals
            total += sum(e - s for s, e in intervals)
    return regions, total


def breadth_by_identity(
    hits: Sequence, lengths: Dict[str, int], n_masks: Dict[str, np.ndarray],
    tiers: Sequence[float], min_coverage: float = 1.0,
) -> List[Dict[str, float]]:
    """
    Coverage breadth and mean depth at several minimum percent identities.

    hits are PSLHit objects already filtered for strand, aligned length and
    --max-hits. One row per distinct tier, highest first, with the number of
    hits and baits at or above the tier. Depth is computed as for the main
    statistics. The identity is that of the in-silico alignment; it does not
    measure capture efficiency. Tiers below what the mapper reports are lower
    bounds.
    """
    # Hits on unknown references are reported once here, not once per tier.
    mappings = mappings_from_hits(hits, lengths)
    placed = [(hits[int(m.hit_id)].identity, m) for maps in mappings.values() for m in maps]
    total = sum(lengths.values())
    assessable = total - sum(int(n_masks[ref].sum()) for ref in lengths)

    rows = []
    for tier in sorted(set(tiers), reverse=True):
        kept = [m for identity, m in placed if identity >= tier]
        covered = covered_non_n = depth_sum = 0
        for ref, depth in depth_arrays(kept, lengths).items():
            above = depth >= min_coverage
            covered += int(above.sum())
            covered_non_n += int((above & ~n_masks[ref]).sum())
            depth_sum += int(depth.sum(dtype=np.int64))
        rows.append({
            'min_identity': tier,
            'hits': len(kept),
            'baits': len({m.oligo_id for m in kept}),
            'coverage_breadth': covered / total * 100.0 if total else 0.0,
            'coverage_breadth_non_n': covered_non_n / assessable * 100.0 if assessable else 0.0,
            'mean_depth': depth_sum / total if total else 0.0,
        })
    return rows


def depth_runs(depth: np.ndarray) -> List[Tuple[int, int, int]]:
    """Run-length encode a depth array as (start, end, depth), as bedtools genomecov -bga."""
    arr = np.asarray(depth)
    if arr.size == 0:
        return []
    change = np.flatnonzero(np.diff(arr)) + 1
    starts = np.concatenate(([0], change))
    ends = np.concatenate((change, [arr.size]))
    return [(int(s), int(e), int(arr[s])) for s, e in zip(starts, ends)]
