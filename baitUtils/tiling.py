#!/usr/bin/env python3

"""
tiling.py

The tile command: cut FASTA sequences into candidate baits of a fixed length,
for example the uncovered regions written by check. Tile IDs are
<record id>_<start>_<end>, with 0-based half-open coordinates relative to the
input record. The sequence case of the input is kept.
"""

import argparse
import gzip
import logging
import sys
from pathlib import Path
from typing import Dict, List, Tuple

from Bio.SeqIO.FastaIO import SimpleFastaParser

from baitUtils._version import __version__
from baitUtils.cli_utils import InputError, add_logging_arguments, logging_kwargs, positive_int
from baitUtils.logging_utils import ensure_logging


def tile_positions(length: int, bait_length: int, step: int) -> List[Tuple[int, int]]:
    """
    (start, end) of the tiles on a sequence of the given length: starts 0,
    step, 2 * step, ... and, when these do not reach the end, one more tile
    that ends at the end. Empty when the sequence is shorter than a bait.
    """
    if length < bait_length:
        return []
    positions = [(start, start + bait_length) for start in range(0, length - bait_length + 1, step)]
    if positions[-1][1] < length:
        positions.append((length - bait_length, length))
    return positions


def tile_fasta(input_fasta: Path, output_fasta: Path, bait_length: int = 120, step: int = 60,
               allow_n: bool = False) -> Dict[str, int]:
    """
    Write the tiles of every record of input_fasta (plain or .gz) to
    output_fasta. Tiles containing N or n are left out unless allow_n.

    Returns the number of input sequences, tiles written, sequences shorter
    than bait_length and tiles left out because of N.
    """
    input_fasta, output_fasta = Path(input_fasta), Path(output_fasta)
    if not input_fasta.is_file():
        raise InputError(f"Input FASTA not found: {input_fasta}")
    if output_fasta.exists() and output_fasta.samefile(input_fasta):
        raise InputError(f"Output and input are the same file: {output_fasta}")

    stats = {"sequences": 0, "tiles": 0, "skipped_short": 0, "skipped_n": 0}
    opener = gzip.open if input_fasta.name.endswith(".gz") else open
    with opener(input_fasta, "rt") as source, open(output_fasta, "w") as out:
        for title, sequence in SimpleFastaParser(source):
            record_id = title.split(None, 1)[0] if title.strip() else ""
            stats["sequences"] += 1
            positions = tile_positions(len(sequence), bait_length, step)
            if not positions:
                stats["skipped_short"] += 1
            for start, end in positions:
                tile = sequence[start:end]
                if not allow_n and ("N" in tile or "n" in tile):
                    stats["skipped_n"] += 1
                    continue
                out.write(f">{record_id}_{start}_{end}\n{tile}\n")
                stats["tiles"] += 1
    return stats


def add_arguments(parser: argparse.ArgumentParser) -> None:
    """Add command-line arguments for tiling."""
    parser.add_argument("--version", action="version", version=f"baitUtils tile {__version__}")
    parser.add_argument("-i", "--input", type=Path, required=True,
                        help="FASTA file of sequences to tile (plain or .gz)")
    parser.add_argument("-o", "--output", type=Path, required=True,
                        help="Output FASTA file of candidate baits, IDs <record>_<start>_<end> "
                             "(0-based, half-open)")
    parser.add_argument("--length", type=positive_int, default=120,
                        help="Bait length in bases (default: 120)")
    parser.add_argument("--step", type=positive_int, default=60,
                        help="Distance between tile starts; a last tile is added at the sequence "
                             "end when needed (default: 60)")
    parser.add_argument("--allow-n", action="store_true",
                        help="Keep tiles that contain N (default: leave them out)")
    add_logging_arguments(parser)


def main(args) -> None:
    """Main function for the tile command."""
    ensure_logging(**logging_kwargs(args))
    try:
        stats = tile_fasta(args.input, args.output, args.length, args.step, args.allow_n)
    except InputError:
        raise  # reported as one line by the dispatcher
    except Exception as e:
        logging.error(f"Tiling failed: {e}")
        sys.exit(1)
    logging.info(f"Read {stats['sequences']:,} sequences; wrote {stats['tiles']:,} tiles to {args.output}")
    logging.info(f"Sequences shorter than {args.length} bp: {stats['skipped_short']:,}; "
                 f"tiles with N left out: {stats['skipped_n']:,}")
    if not stats["tiles"]:
        logging.warning("No tiles were written")
