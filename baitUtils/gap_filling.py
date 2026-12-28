#!/usr/bin/env python3

"""
gap_filling.py

The fill command: select a bait subset that covers the reference. Depth is
computed with the numpy coverage engine (coverage_engine.py) and baits are
chosen by lazy marginal gain (gap_filling_algorithm.select_baits). Only
bases that are not N, and with --targets lie in a target region, count as
uncovered.
"""

import argparse
import logging
import sys
from pathlib import Path
from typing import List

from Bio import SeqIO

from baitUtils._version import __version__
from baitUtils.cli_utils import (InputError, add_argument, add_logging_arguments, logging_kwargs,
                                 non_negative_int, positive_int)
from baitUtils.coverage_analysis import (
    DEPRECATED_HELP,
    ForcedOligoHandler,
    build_mappings,
    load_filtered_hits,
    shown_ids,
    warn_deprecated_options,
    write_coverage_outputs,
)
from baitUtils.coverage_engine import depth_arrays, read_reference, uncovered_regions
from baitUtils.coverage_evaluation import add_coverage_arguments, assessed_mask, uncovered_summary
from baitUtils.gap_filling_algorithm import SelectionResult, select_baits
from baitUtils.logging_utils import ensure_logging


def _output_paths(args) -> List[Path]:
    """All files fill writes for these arguments."""
    stem = args.output.stem
    paths = [args.output,
             args.output.with_name(stem + "_mappings.tsv"),
             args.output.with_name(stem + "_selection.tsv")]
    if args.baits:
        paths.append(args.output.with_name(stem + ".fasta"))
    for extra in (args.coverage_out, args.longest_uncovered_out,
                  args.uncovered_fasta, args.n_split_fasta):
        if extra:
            paths.append(extra)
    return paths


def check_paths(args) -> None:
    """
    Input error if --baits does not exist, or if an output would overwrite
    an input or another output. Runs before any file is read or written.
    """
    if args.baits and not Path(args.baits).is_file():
        raise InputError(f"Bait FASTA not found: {args.baits}")
    inputs = [p for p in (args.alignments, args.reference, args.baits, args.forced_oligos,
                          args.targets) if p]
    seen = {Path(p).resolve(): p for p in inputs}
    for out in _output_paths(args):
        key = Path(out).resolve()
        if key in seen:
            raise InputError(f"Output {out} would overwrite {seen[key]}; choose a different "
                             f"--output or other output path")
        seen[key] = out


def selection_order(result: SelectionResult, forced) -> List[str]:
    """
    Bait IDs in the order of the selection table: every forced ID (sorted),
    also those that add no coverage, then the other baits as they were chosen.
    """
    forced = set(forced)
    return sorted(forced) + [b for b in result.selected if b not in forced]


def write_selection_outputs(args, result: SelectionResult, mappings, forced) -> List[str]:
    """
    Write the selected IDs, their loci, the selection table and the optional
    FASTA. Returns the IDs written to --output.
    """
    order = selection_order(result, forced)
    selected_ids = sorted(order)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w") as f:
        for bait_id in selected_ids:
            f.write(f"{bait_id}\n")
    logging.info(f"Selected oligos written to {args.output}")

    chosen = set(selected_ids)
    mappings_out = args.output.with_name(args.output.stem + "_mappings.tsv")
    with open(mappings_out, "w") as f:
        f.write("oligo_id\treference\tstart\tend\n")
        for ref_id, mlist in sorted(mappings.items()):
            for m in sorted(mlist, key=lambda x: (x.start, x.end, x.oligo_id)):
                if m.oligo_id in chosen:
                    f.write(f"{m.oligo_id}\t{ref_id}\t{m.start}\t{m.end}\n")
    logging.info(f"Selected mappings written to {mappings_out}")

    selection_out = args.output.with_name(args.output.stem + "_selection.tsv")
    with open(selection_out, "w") as f:
        f.write("rank\toligo_id\tgain\tforced\n")
        for rank, bait_id in enumerate(order, start=1):
            f.write(f"{rank}\t{bait_id}\t{result.gains.get(bait_id, 0)}\t"
                    f"{bait_id in forced}\n")
    logging.info(f"Selection table written to {selection_out}")

    if args.baits:
        fasta_out = args.output.with_name(args.output.stem + ".fasta")
        records = {rec.id: rec for rec in SeqIO.parse(str(args.baits), "fasta")}
        found = [records[b] for b in selected_ids if b in records]
        SeqIO.write(found, str(fasta_out), "fasta")
        missing = len(selected_ids) - len(found)
        if missing:
            logging.warning(f"{missing} selected oligo(s) not found in {args.baits}")
        logging.info(f"Selected sequences written to {fasta_out}")
    return selected_ids


def run_fill(args) -> None:
    """Select baits with the numpy engine and write the outputs."""
    ensure_logging(**logging_kwargs(args))
    check_paths(args)
    warn_deprecated_options(args)

    reference = read_reference(args.reference)
    lengths = {ref: len(seq) for ref, seq in reference.items()}
    logging.info(f"Loaded {len(reference)} reference sequences")
    mask = assessed_mask(args, reference)

    hits = load_filtered_hits(args)
    mappings = build_mappings(hits, lengths, args.reference)
    candidates = {m.oligo_id for ms in mappings.values() for m in ms}
    logging.info(f"Candidate baits: {len(candidates)}")

    # Forced baits are always part of the output (N-15), also those without
    # a passing hit; those cannot add coverage, so the user is told.
    forced = ForcedOligoHandler.read_forced_oligos(args.forced_oligos)
    unplaced = sorted(forced - candidates)
    if unplaced:
        logging.warning(f"{len(unplaced)} forced oligo(s) have no hit passing the filters on a "
                        f"reference in the FASTA and add no coverage; they are kept in the "
                        f"output: {shown_ids(unplaced)}")

    if args.min_coverage > 1 and args.spacing_distance > 0:
        logging.warning(
            f"--min-coverage {args.min_coverage:g} with --spacing-distance {args.spacing_distance}: "
            "depth above 1 at a position can only come from baits whose starts are at least "
            "that far apart")

    _, before = uncovered_regions(
        depth_arrays((m for ms in mappings.values() for m in ms if m.oligo_id in forced),
                     lengths),
        args.min_coverage, mask)
    result = select_baits(
        mappings, lengths,
        min_coverage=args.min_coverage,
        spacing=args.spacing_distance,
        min_contribution=args.min_contribution,
        max_baits=args.max_baits,
        forced=forced & candidates,
        sequences=reference,
        mask=mask,
    )
    regions, after = uncovered_regions(result.depth, args.min_coverage, mask)

    selected_ids = write_selection_outputs(args, result, mappings, forced)
    write_coverage_outputs(args, result.depth, regions, reference)

    logging.info(f"Selected {len(selected_ids)} oligos ({len(forced)} forced); "
                 f"uncovered bases before selection (forced only): {before:,}, "
                 f"after: {uncovered_summary(after, mask)}; stop reason: {result.stop_reason}")


def add_arguments(parser: argparse.ArgumentParser) -> None:
    """Add command-line arguments for gap filling."""
    parser.add_argument('--version', action='version', version=f"baitUtils fill {__version__}")
    add_coverage_arguments(parser, "Minimum depth the selection aims for at every base (default: 1)")

    # Selection parameters
    parser.add_argument("--baits", type=Path,
                        help="Bait FASTA; the selected sequences are written to <output>.fasta")
    parser.add_argument("--max-baits", dest="max_baits", type=positive_int,
                        help="Maximum number of baits to select, not counting forced baits "
                             "(default: no limit)")
    add_argument(parser, "--spacing-distance", dest="spacing_distance", type=non_negative_int, default=0,
                 aliases=("--spacing_distance",),
                 help="Minimum distance between start positions of selected baits on a reference; "
                      "a bait that violates it is skipped for the rest of the run "
                      "(default: 0, no constraint)")
    add_argument(parser, "--min-contribution", dest="min_contribution", type=non_negative_int, default=5,
                 aliases=("--min_contribution",),
                 help="Minimum number of uncovered depth units (bases) a bait must close to be "
                      "selected (default: 5)")

    # Deprecated: no effect since 0.7.0
    add_argument(parser, "--max-passes", dest="max_passes", type=positive_int,
                 aliases=("--max_passes",), help=DEPRECATED_HELP)
    add_argument(parser, "--max-oligos-per-pass", dest="max_oligos_per_pass", type=positive_int,
                 aliases=("--max_oligos_per_pass",), help=DEPRECATED_HELP)
    add_argument(parser, "--stall-rounds", dest="stall_rounds", type=positive_int,
                 aliases=("--stall_rounds",), help=DEPRECATED_HELP)

    # Output
    parser.add_argument("--output", type=Path, default=Path("selected_oligos.txt"),
                        help="Output file for the selected oligo IDs (default: selected_oligos.txt); "
                             "also writes <output>_mappings.tsv (every locus of the selected baits) "
                             "and <output>_selection.tsv (rank, oligo_id, gain, forced)")
    add_logging_arguments(parser)


def main(args) -> None:
    """Main function for gap filling command."""
    try:
        run_fill(args)
    except InputError:
        raise  # reported as one line by the dispatcher
    except Exception as e:
        logging.error(f"Gap filling failed: {e}")
        sys.exit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description='Select baits that cover the reference by marginal gain.'
    )
    add_arguments(parser)
    args = parser.parse_args()
    main(args)
