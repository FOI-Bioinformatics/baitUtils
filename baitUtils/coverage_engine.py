#!/usr/bin/env python3

"""
coverage_engine.py

Shared numpy coverage engine: reference loading, hit-to-mapping conversion,
per-reference depth arrays, uncovered intervals and run-length depth. Used
by check, fill, evaluate and compare, so that every command computes depth
the same way. Also the masks of N bases and of target regions read from BED.
Coordinates are 0-based, half-open (BED convention).
"""

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple, Union

import numpy as np
from Bio import SeqIO

from baitUtils.cli_utils import InputError
from baitUtils.sequence_features import encode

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


def n_masks(reference: Dict[str, str]) -> Dict[str, np.ndarray]:
    """
    Boolean array per reference, True at N (either case). As in evaluate,
    every code other than A, C, G and T counts as N, so IUPAC ambiguity
    codes are treated like N.
    """
    return {ref: encode(seq) == 4 for ref, seq in reference.items()}


_BED_HEADERS = ("track", "browser")


def read_target_mask(bed: Union[str, Path], lengths: Dict[str, int]) -> Dict[str, np.ndarray]:
    """
    Target regions from a BED file as one boolean array per reference in
    lengths, True inside a target.

    Fields are separated by tabs or spaces; only the first three (reference,
    start, end) are used, 0-based and half-open. Empty lines, lines starting
    with '#' and lines whose first field is 'track' or 'browser' are headers.
    Overlapping and adjacent rows are merged, since a base is either in a
    target or not, and intervals are clipped to [0, length). References
    absent from the BED have no target bases. Rows on references not in
    lengths are ignored with one warning. A row with fewer than three
    fields, a non-integer coordinate, a negative start or start > end is an
    input error, and so is a BED that gives no target base on any reference
    in lengths (for example 1 versus chr1 naming). A leading byte order
    mark is skipped.
    """
    masks = {ref: np.zeros(n, dtype=bool) for ref, n in lengths.items()}
    ignored = 0
    unknown_refs = set()
    try:
        with open(bed, encoding="utf-8-sig") as handle:
            for lineno, line in enumerate(handle, start=1):
                fields = line.split()
                if not fields or fields[0].startswith("#") or fields[0] in _BED_HEADERS:
                    continue
                if len(fields) < 3:
                    raise InputError(f"{bed} line {lineno}: expected at least 3 fields "
                                     f"(reference, start, end), found {len(fields)}")
                ref, start, end = fields[0], fields[1], fields[2]
                try:
                    start, end = int(start), int(end)
                except ValueError:
                    raise InputError(f"{bed} line {lineno}: start and end must be integer "
                                     f"coordinates, found '{fields[1]}' and '{fields[2]}'") from None
                if start < 0:
                    raise InputError(f"{bed} line {lineno}: start {start} is negative")
                if start > end:
                    raise InputError(f"{bed} line {lineno}: start {start} is greater than end {end}")
                mask = masks.get(ref)
                if mask is None:
                    ignored += 1
                    unknown_refs.add(ref)
                    continue
                start, end = max(0, start), min(mask.size, end)
                if end > start:
                    mask[start:end] = True
    except OSError as e:
        raise InputError(f"Cannot read target BED {bed}: {e.strerror or e}") from None
    except UnicodeDecodeError:
        raise InputError(f"Cannot read target BED {bed}: not a text file") from None
    if not any(mask.any() for mask in masks.values()):
        detail = (f"; its references are not in the reference FASTA: {', '.join(sorted(unknown_refs)[:10])}"
                  + (f" and {len(unknown_refs) - 10} more" if len(unknown_refs) > 10 else "")
                  if unknown_refs else "")
        raise InputError(f"Target BED {bed} gives no target bases on the reference sequences{detail}")
    if ignored:
        logger.warning(f"Ignored {ignored} {_plural(ignored, 'row')} of {bed} on {len(unknown_refs)} "
                       f"{_plural(len(unknown_refs), 'reference')} not in the reference FASTA: "
                       f"{', '.join(sorted(unknown_refs)[:10])}")
    return masks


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
    depth: Dict[str, np.ndarray], min_coverage: float,
    mask: Optional[Dict[str, np.ndarray]] = None,
) -> Tuple[Dict[str, List[Tuple[int, int]]], int]:
    """
    Intervals with depth below min_coverage per reference, and the total base count.

    With mask (True at assessable positions, for example bases that are not
    N and lie in a target) positions outside it are neither reported nor
    counted and split the intervals; a reference absent from mask has no
    assessable position.
    """
    regions: Dict[str, List[Tuple[int, int]]] = {}
    total = 0
    for ref, arr in depth.items():
        if mask is None:
            excluded = None
        elif ref in mask:
            excluded = ~np.asarray(mask[ref], dtype=bool)
        else:
            continue
        intervals = find_gap_intervals(arr, min_coverage, excluded)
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


def depth_at_least(arrays: Iterable[np.ndarray], max_depth: int) -> np.ndarray:
    """Percentage of all bases with depth >= d, for d = 0..max_depth."""
    counts = np.zeros(max_depth + 1, dtype=np.int64)
    for array in arrays:
        clipped = np.minimum(np.asarray(array), max_depth).astype(np.int64)
        counts += np.bincount(clipped, minlength=max_depth + 1)
    at_least = np.cumsum(counts[::-1])[::-1]
    return 100.0 * at_least / max(int(at_least[0]), 1)


def depth_runs(depth: np.ndarray) -> List[Tuple[int, int, int]]:
    """Run-length encode a depth array as (start, end, depth), as bedtools genomecov -bga."""
    arr = np.asarray(depth)
    if arr.size == 0:
        return []
    change = np.flatnonzero(np.diff(arr)) + 1
    starts = np.concatenate(([0], change))
    ends = np.concatenate((change, [arr.size]))
    return [(int(s), int(e), int(arr[s])) for s, e in zip(starts, ends)]
