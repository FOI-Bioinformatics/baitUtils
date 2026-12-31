#!/usr/bin/env python3

"""
coverage_evaluation.py

The check command: depth of an oligo set from its alignments with the numpy
coverage engine, and the uncovered regions. N bases are not counted as
uncovered; with --targets only bases inside the target regions are assessed.
"""

import argparse
import logging
import sys
from pathlib import Path
from typing import Dict

import numpy as np

from baitUtils._version import __version__
from baitUtils.cli_utils import (InputError, add_argument, add_logging_arguments, logging_kwargs, percent,
                                 positive_float, positive_int, non_negative_int)
from baitUtils.logging_utils import ensure_logging
from baitUtils.coverage_analysis import (
    DEPRECATED_HELP,
    ForcedOligoHandler,
    build_mappings,
    check_output_paths,
    load_filtered_hits,
    shown_ids,
    warn_deprecated_options,
    write_coverage_outputs,
)
from baitUtils.coverage_engine import (depth_arrays, n_masks, read_reference, read_target_mask,
                                       uncovered_regions)


def assessed_mask(args, reference: Dict[str, str]) -> Dict[str, np.ndarray]:
    """
    Positions check and fill assess, per reference: bases that are not N
    and, with --targets, lie in a target region. Logs the N and target base
    counts.
    """
    lengths = {ref: len(seq) for ref, seq in reference.items()}
    mask = {ref: ~n for ref, n in n_masks(reference).items()}
    n_bases = sum(len(m) - int(m.sum()) for m in mask.values())
    logging.info(f"Total bases: {sum(lengths.values()):,}")
    logging.info(f"N and other ambiguity bases (not counted as uncovered): {n_bases:,}")
    if args.targets:
        targets = read_target_mask(args.targets, lengths)
        logging.info(f"Target bases: {sum(int(t.sum()) for t in targets.values()):,}")
        mask = {ref: m & targets[ref] for ref, m in mask.items()}
    return mask


def uncovered_summary(uncovered: int, mask: Dict[str, np.ndarray]) -> str:
    """'<n> (<pct>% of <m> assessed bases)' for the log."""
    assessed = sum(int(m.sum()) for m in mask.values())
    pct = f"{uncovered / assessed * 100:.1f}%" if assessed else "n/a"
    return f"{uncovered:,} ({pct} of {assessed:,} assessed bases)"


def run_check(args) -> None:
    """Evaluate coverage with the numpy engine and write the requested outputs."""
    ensure_logging(**logging_kwargs(args))
    check_output_paths(
        [p for p in (args.alignments, args.reference, args.forced_oligos, args.targets) if p],
        [p for p in (args.coverage_out, args.longest_uncovered_out,
                     args.uncovered_fasta, args.n_split_fasta) if p])
    warn_deprecated_options(args)

    reference = read_reference(args.reference)
    lengths = {ref: len(seq) for ref, seq in reference.items()}
    logging.info(f"Loaded {len(reference)} reference sequences")
    mask = assessed_mask(args, reference)

    hits = load_filtered_hits(args)

    mappings = build_mappings(hits, lengths, args.reference)
    forced = ForcedOligoHandler.read_forced_oligos(args.forced_oligos)
    if forced:
        missing = ForcedOligoHandler.without_mappings(forced, mappings)
        if len(missing) == len(forced):
            raise InputError("No forced oligos matched the mapped oligos: none of the "
                             f"{len(forced)} forced oligo(s) has a hit passing the filters "
                             f"on a reference in {args.reference}")
        if missing:
            logging.warning(f"{len(missing)} forced oligo(s) have no hit passing the filters: "
                            f"{shown_ids(missing)} (hits on references absent from the FASTA "
                            "do not count)")
        mappings = {ref: [m for m in maps if m.oligo_id in forced]
                    for ref, maps in mappings.items()}

    depth = depth_arrays((m for maps in mappings.values() for m in maps), lengths)
    regions, total_uncovered = uncovered_regions(depth, args.min_coverage, mask)
    logging.info(f"Bases under min coverage: {uncovered_summary(total_uncovered, mask)}")

    write_coverage_outputs(args, depth, regions, reference)


def add_coverage_arguments(parser: argparse.ArgumentParser, min_coverage_help: str) -> None:
    """Options shared by check and fill: alignment input, filters, uncovered-region outputs."""
    # Input files
    add_argument(parser, "--alignments", dest="alignments", type=Path, required=True, aliases=("--psl",),
                 help="Alignment file: PSL from pblat or PAF from minimap2 -c (by extension)")
    add_argument(parser, "--forced-oligos", dest="forced_oligos", type=Path, aliases=("--forced_oligos",),
                 help="File with oligo IDs that must be included")
    parser.add_argument("--reference", type=Path, required=True,
                        help="Reference FASTA; used for reference sizes, sequence-based scoring "
                             "and export of uncovered regions")
    parser.add_argument("--targets", type=Path, metavar="BED",
                        help="BED file of target regions (0-based, half-open); only bases inside "
                             "them are assessed and reported as uncovered. N bases are never "
                             "counted as uncovered (default: whole references)")
    
    # Coverage and filtering parameters
    add_argument(parser, "--min-coverage", dest="min_coverage", type=positive_float, default=1.0,
                 aliases=("--min_coverage",), help=min_coverage_help)
    add_argument(parser, "--min-length", dest="min_length", type=non_negative_int, default=100,
                 aliases=("--min_length",),
                 help="Minimum aligned length in bases for a hit to count (default: 100)")
    add_argument(parser, "--min-identity", dest="min_identity", type=percent, default=90.0,
                 aliases=("--min_similarity", "--min-similarity"),
                 help="Minimum BLAT percent identity for a hit to count (default: 90)")
    parser.add_argument("--strand", choices=["both", "plus", "minus"], default="both",
                        help="Count hits on both strands, or only plus or minus strand hits (default: both)")
    add_argument(parser, "--uncovered-length-cutoff", dest="uncovered_length_cutoff", type=non_negative_int,
                 default=0, aliases=("--uncovered_length_cutoff",),
                 help="Report uncovered stretches of at least this length (default: 0)")
    
    # Output files
    add_argument(parser, "--coverage-out", dest="coverage_out", type=Path, aliases=("--coverage_out",),
                 help="Output file for coverage data")
    add_argument(parser, "--longest-uncovered-out", dest="longest_uncovered_out", type=Path,
                 aliases=("--longest_uncovered_out",),
                 help="Output file for uncovered regions, longest first")
    add_argument(parser, "--uncovered-fasta", dest="uncovered_fasta", type=Path, aliases=("--uncovered_fasta",),
                 help="Output FASTA file for uncovered regions")
    add_argument(parser, "--n-split-fasta", dest="n_split_fasta", type=Path, aliases=("--n_split_fasta",),
                 help="Output FASTA file for uncovered regions split at N runs")
    
    # FASTA export parameters
    add_argument(parser, "--extend-region", dest="extend_region", type=non_negative_int, default=0,
                 aliases=("--extend_region",),
                 help="Number of bases to extend uncovered regions by on each side (default: 0)")
    add_argument(parser, "--min-oligo-length", dest="min_oligo_length", type=positive_int, default=120,
                 aliases=("--min_oligo_length",),
                 help="Minimum piece length after N-splitting (default: 120)")
    
    # Deprecated
    add_argument(parser, "--temp-dir", dest="temp_dir", type=Path, aliases=("--temp_dir",),
                 deprecated=True, help=DEPRECATED_HELP)


def add_arguments(parser: argparse.ArgumentParser) -> None:
    """Add command-line arguments for coverage evaluation."""
    parser.add_argument('--version', action='version', version=f"baitUtils check {__version__}")
    add_coverage_arguments(parser, "Minimum depth for a base to count as covered (default: 1)")
    add_logging_arguments(parser)

def main(args) -> None:
    """Main function for coverage evaluation command."""
    try:
        run_check(args)
    except InputError:
        raise  # reported as one line by the dispatcher
    except Exception as e:
        logging.error(f"Coverage evaluation failed: {e}")
        sys.exit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description='Evaluate coverage of oligo sets and report uncovered regions.'
    )
    add_arguments(parser)
    args = parser.parse_args()
    main(args)