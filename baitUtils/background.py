"""
background.py

Background (off-target) screen used by the map and evaluate commands: baits
are aligned against a second genome, and alignments passing the background
identity and length thresholds are counted per bait.

A background hit is an in-silico alignment. It does not show that the bait
captures DNA from that genome, and a bait without hits can still do so.
"""

import argparse
import logging
from pathlib import Path
from typing import Any, Dict, List

import pandas as pd
from Bio import SeqIO

from baitUtils.cli_utils import InputError, non_negative_int, percent
from baitUtils.mapping_utils import build_hit_table, filter_hits, parse_alignments, run_mapper

DEFAULT_MIN_IDENTITY = 80.0
DEFAULT_MIN_LENGTH = 60


def add_background_arguments(parser: argparse.ArgumentParser) -> None:
    """The background screen options shared by map and evaluate."""
    parser.add_argument(
        '--background', type=Path, default=None, metavar='FASTA',
        help='Genome that should not be captured (for example the host); it should not contain the '
             'target sequences. Baits are also aligned to it and in-silico hits are counted per bait; '
             'a hit is not proof of off-target capture. minimap2 reports a limited number of '
             'secondary hits, so its counts are lower bounds. pblat needs much memory for large '
             'backgrounds; prefer --mapper minimap2 for them (default: none)')
    parser.add_argument(
        '--background-min-identity', type=percent, default=DEFAULT_MIN_IDENTITY,
        help='Minimum BLAT percent identity of a background hit; also passed to pblat '
             f'(default: {DEFAULT_MIN_IDENTITY:g})')
    parser.add_argument(
        '--background-min-length', type=non_negative_int, default=DEFAULT_MIN_LENGTH,
        help=f'Minimum aligned length in bases of a background hit (default: {DEFAULT_MIN_LENGTH})')


def check_background(path: Path) -> None:
    """Raise InputError when the background FASTA is not a file."""
    if not Path(path).is_file():
        raise InputError(f"Background FASTA not found: {path}")


def screen_background(baits: Path, background: Path, mapper: str, out_dir: Path, threads: int = 1,
                      min_identity: float = DEFAULT_MIN_IDENTITY,
                      min_length: int = DEFAULT_MIN_LENGTH,
                      minimap2_preset: str = "sr") -> pd.DataFrame:
    """
    Align the baits to the background and summarise the passing hits.

    Returns one row per bait of the FASTA, in FASTA order, with columns
    oligo_id, background_hits, background_best_identity and
    background_best_target; baits without hits have 0 and NaN. The alignment
    file is written to out_dir. Raises RuntimeError when the mapper fails.
    """
    alignments = Path(run_mapper(mapper, str(background), str(baits), str(out_dir), "background",
                                 threads=threads, min_identity=min_identity,
                                 minimap2_preset=minimap2_preset))
    if not alignments.exists():
        raise RuntimeError(f"{mapper} produced no output for the background")

    # An empty file or a header without rows means that no bait aligned.
    hits = build_hit_table(filter_hits(parse_alignments(alignments), min_identity, min_length))
    hits = hits.set_index('oligo_id')
    ids = [record.id for record in SeqIO.parse(str(baits), 'fasta')]
    per_bait = hits.reindex(ids)
    return pd.DataFrame({
        'oligo_id': ids,
        'background_hits': per_bait['n_hits'].fillna(0).astype(int).to_numpy(),
        'background_best_identity': per_bait['best_identity'].astype(float).to_numpy(),
        'background_best_target': per_bait['best_target'].to_numpy(),
    })


def offtarget_ids(table: pd.DataFrame) -> List[str]:
    """Baits with at least one passing background hit."""
    return table.loc[table['background_hits'] > 0, 'oligo_id'].tolist()


def background_summary(table: pd.DataFrame, min_identity: float, min_length: int,
                       mapper: str) -> Dict[str, Any]:
    """The background block of evaluation.json."""
    with_hits = len(offtarget_ids(table))
    logging.info(f"{with_hits} of {len(table)} baits have at least one background hit")
    return {
        'baits_with_hits': with_hits,
        'fraction_with_hits': with_hits / len(table) if len(table) else 0.0,
        'min_identity': min_identity,
        'min_length': min_length,
        'mapper': mapper,
    }


def top_background_baits(table: pd.DataFrame, n: int = 20) -> List[Dict[str, Any]]:
    """The n baits with hits that have the highest background identity."""
    hits = table[table['background_hits'] > 0]
    ranked = hits.sort_values('background_best_identity', ascending=False, kind='stable')
    return ranked.head(n).to_dict('records')
