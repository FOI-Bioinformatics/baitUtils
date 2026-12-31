#!/usr/bin/env python3

"""
coverage_analysis.py

Steps shared by check and fill around the numpy coverage engine
(coverage_engine.py): reading and filtering alignments, forced-oligo lists,
writing uncovered regions, FASTA export of uncovered regions with N-splitting,
and the deprecated no-op options.
"""

import logging
import os
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from baitUtils.cli_utils import InputError
from baitUtils.coverage_engine import Mappings, depth_runs, mappings_from_hits, read_reference
from baitUtils.mapping_utils import PSLHit, filter_hits, parse_alignments


def shown_ids(ids: List[str], limit: int = 10) -> str:
    """The first ids of a list for a log message, with ' ...' when there are more."""
    return ", ".join(ids[:limit]) + (" ..." if len(ids) > limit else "")


def check_output_paths(inputs: Iterable[Path], outputs: Iterable[Path]) -> None:
    """
    Input error if an output would overwrite an input or another output.
    Paths are compared after resolving, and existing files also with
    os.path.samefile (hard links, case variants on a case-insensitive file
    system). Call before reading or writing.
    """
    seen = {Path(p).resolve(): p for p in inputs}
    for out in outputs:
        key = Path(out).resolve()
        clash = seen.get(key)
        if clash is None and os.path.exists(out):
            clash = next((p for p in seen.values()
                          if os.path.exists(p) and os.path.samefile(out, p)), None)
        if clash is not None:
            raise InputError(f"Output {out} would overwrite {clash}; choose a different "
                             f"output path")
        seen[key] = out


def load_filtered_hits(args) -> List[PSLHit]:
    """
    Hits of --alignments that pass the identity, length and strand filters.
    No hit left is an input error (exit status 1).
    """
    hits = list(filter_hits(parse_alignments(args.alignments), args.min_identity,
                            args.min_length, strand=args.strand))
    if not hits:
        raise InputError(
            f"No alignments left after filtering (min identity {args.min_identity:g}, "
            f"min length {args.min_length}, strand {args.strand})")
    logging.info(f"Kept {len(hits)} alignments after filtering")
    return hits


def build_mappings(hits: List[PSLHit], lengths: Dict[str, int], reference: Path) -> Mappings:
    """
    Mappings of the hits on the references in lengths. No hit on any of
    them (usually a reference name mismatch) is an input error.
    """
    mappings = mappings_from_hits(hits, lengths)
    if not mappings:
        raise InputError(f"None of the {len(hits)} alignments lie on a reference in "
                         f"{reference}; check that reference names match")
    return mappings


def write_uncovered_regions(
    uncovered_regions: Dict[str, List[Tuple[int, int]]],
    output_path: Path,
    length_cutoff: int = 0
) -> int:
    """Write uncovered runs of at least length_cutoff bases, longest first."""
    rows = [(ref, s, e, e - s) for ref, intervals in uncovered_regions.items()
            for (s, e) in intervals if e - s >= length_cutoff]
    rows.sort(key=lambda x: x[3], reverse=True)
    with open(output_path, "w") as f:
        f.write("Reference\tStart\tEnd\tLength\n")
        for ref, s, e, length in rows:
            f.write(f"{ref}\t{s}\t{e}\t{length}\n")
    return len(rows)


class SequenceProcessor:
    """Processes sequences for FASTA export of uncovered regions."""

    @staticmethod
    def split_sequence_at_n(sequence: str) -> List[Tuple[int, str]]:
        """Split a sequence at 'N' bases. Return list of (start_offset, subsequence)."""
        parts = []
        current_start = 0
        current_seq = []

        for i, base in enumerate(sequence):
            if base.upper() == 'N':
                if current_seq:
                    parts.append((current_start, ''.join(current_seq)))
                    current_seq = []
                current_start = i + 1
            else:
                current_seq.append(base)

        if current_seq:
            parts.append((current_start, ''.join(current_seq)))

        return parts

    @staticmethod
    def export_uncovered_fasta(
        uncovered_regions: Dict[str, List[Tuple[int, int]]],
        fasta_path: Path,
        output_path: Optional[Path],
        n_split_path: Optional[Path] = None,
        extend_bp: int = 0,
        length_cutoff: int = 0,
        oligo_length: int = 120,
        reference_seqs: Optional[Dict[str, str]] = None
    ) -> None:
        """
        Export uncovered regions (optionally extended on both sides) as FASTA
        to output_path and, split at 'N' runs into pieces of at least
        oligo_length bases, to n_split_path; either path may be None. Pass
        reference_seqs to reuse sequences that are already loaded instead of
        reading fasta_path.
        """
        if reference_seqs is None:
            reference_seqs = read_reference(fasta_path)

        uncovered_records = []
        n_split_records = []
        total_regions = 0
        n_split_regions = 0

        for ref_id, regions in uncovered_regions.items():
            if ref_id not in reference_seqs:
                logging.warning(f"Reference {ref_id} not found in FASTA.")
                continue

            ref_seq = reference_seqs[ref_id]
            for i, (start, end) in enumerate(regions):
                if end - start < length_cutoff:
                    continue

                ext_start = max(0, start - extend_bp)
                ext_end = min(len(ref_seq), end + extend_bp)

                seq = str(ref_seq[ext_start:ext_end])
                total_regions += 1

                base_record = SeqRecord(
                    Seq(seq),
                    id=f"{ref_id}_uncovered_{i+1}",
                    description=f"pos={ext_start}-{ext_end} original={start}-{end}"
                )
                uncovered_records.append(base_record)

                split_parts = SequenceProcessor.split_sequence_at_n(seq)
                for j, (offset, subseq) in enumerate(split_parts):
                    if len(subseq) >= oligo_length:
                        n_split_regions += 1
                        split_record = SeqRecord(
                            Seq(subseq),
                            id=f"{ref_id}_uncovered_{i+1}_split_{j+1}",
                            description=f"pos={ext_start+offset}-{ext_start+offset+len(subseq)} original={start}-{end}"
                        )
                        n_split_records.append(split_record)

        if output_path:
            SeqIO.write(uncovered_records, output_path, "fasta")
            logging.info(f"Wrote {total_regions} uncovered regions to {output_path}")
        if n_split_path:
            SeqIO.write(n_split_records, n_split_path, "fasta")
            logging.info(f"Wrote {n_split_regions} N-split regions to {n_split_path}")


class ForcedOligoHandler:
    """Handles forced oligo lists."""

    @staticmethod
    def read_forced_oligos(path: Optional[Path]) -> Set[str]:
        """Read forced oligo IDs (one per line, case-sensitive)."""
        if not path:
            return set()
        with open(path) as f:
            return {line.strip() for line in f if line.strip()}

    @staticmethod
    def without_mappings(forced: Set[str], mappings: Mappings) -> List[str]:
        """
        Forced IDs, sorted, with no mapping: no hit passing the filters on a
        reference in the FASTA.
        """
        present = {m.oligo_id for maps in mappings.values() for m in maps}
        return sorted(set(forced) - present)


def write_coverage_outputs(args, depth, regions, reference_seqs) -> None:
    """
    Write the optional outputs shared by check and fill: the depth runs
    (--coverage-out), the uncovered regions (--longest-uncovered-out) and the
    uncovered-region FASTA (--uncovered-fasta, and --n-split-fasta for the
    pieces split at N runs).
    """
    if args.coverage_out:
        with open(args.coverage_out, "w") as f:
            f.write("Reference\tStart\tEnd\tCoverage\n")
            for ref, arr in depth.items():
                for start, end, d in depth_runs(arr):
                    f.write(f"{ref}\t{start}\t{end}\t{d}\n")
        logging.info(f"Coverage data written to {args.coverage_out}")

    if args.longest_uncovered_out:
        count = write_uncovered_regions(regions, args.longest_uncovered_out,
                                        args.uncovered_length_cutoff)
        logging.info(f"Wrote {count} uncovered stretches >= "
                     f"{args.uncovered_length_cutoff}bp to {args.longest_uncovered_out}")

    if args.uncovered_fasta or args.n_split_fasta:
        if not args.n_split_fasta:
            logging.info("--n-split-fasta not given; writing the uncovered FASTA only")
        SequenceProcessor.export_uncovered_fasta(
            regions, args.reference, args.uncovered_fasta, args.n_split_fasta,
            args.extend_region, args.uncovered_length_cutoff, args.min_oligo_length,
            reference_seqs=reference_seqs)


# Options kept for compatibility (with their pre-0.6 spellings); they have
# no effect since 0.7.0. dest -> canonical spelling.
DEPRECATED_OPTIONS = {
    "max_passes": "--max-passes",
    "stall_rounds": "--stall-rounds",
    "max_oligos_per_pass": "--max-oligos-per-pass",
    "temp_dir": "--temp-dir",
}

DEPRECATED_HELP = "No effect since 0.7.0; removed in 1.0"


def warn_deprecated_options(args) -> None:
    """Warn once for each deprecated option that was given (shared by check and fill)."""
    for dest, option in DEPRECATED_OPTIONS.items():
        if getattr(args, dest, None) is not None:
            logging.warning(f"{option} has no effect since 0.7.0 and will be removed in 1.0")

