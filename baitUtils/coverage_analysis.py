#!/usr/bin/env python3

"""
coverage_analysis.py

Steps shared by check and fill around the numpy coverage engine
(coverage_engine.py): reading and filtering alignments, forced-oligo lists,
writing uncovered regions, FASTA export of uncovered regions with N-splitting,
and the deprecated no-op options.
"""

import logging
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
        output_path: Path,
        n_split_path: Optional[Path] = None,
        extend_bp: int = 0,
        length_cutoff: int = 0,
        oligo_length: int = 120,
        reference_seqs: Optional[Dict[str, str]] = None
    ) -> None:
        """
        Export uncovered regions as FASTA (optionally extended on both sides)
        and, when n_split_path is given, the regions split at 'N' runs into
        pieces of at least oligo_length bases. Pass reference_seqs to reuse
        sequences that are already loaded instead of reading fasta_path.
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
    def without_hits(forced: Set[str], hits: Iterable[PSLHit]) -> List[str]:
        """Forced IDs, sorted, that have no hit among hits (the hits passing the filters)."""
        present = {hit.q_name for hit in hits}
        return sorted(set(forced) - present)


def write_coverage_outputs(args, depth, regions, reference_seqs) -> None:
    """
    Write the optional outputs shared by check and fill: the depth runs
    (--coverage-out), the uncovered regions (--longest-uncovered-out) and the
    uncovered-region FASTA (--uncovered-fasta, with --n-split-fasta for the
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

    if args.uncovered_fasta:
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


# ---------------------------------------------------------------------------
# bedtools path still used by fill; removed when fill moves to the engine.
# ---------------------------------------------------------------------------

from collections import defaultdict  # noqa: E402
from typing import Any  # noqa: E402

try:
    from pybedtools import BedTool
except ImportError:
    BedTool = None

from baitUtils.coverage_engine import OligoMapping  # noqa: E402


def merge_uncovered_intervals(
    intervals: Any, min_coverage: float
) -> Tuple[Dict[str, List[Tuple[int, int]]], int]:
    """
    Merge adjacent genomecov (bga) intervals whose depth is below min_coverage.

    intervals yields (chrom, start, end, depth) tuples sorted by chromosome and
    position, as bedtools genomecov -bga produces. Returns a dict of merged
    (start, end) runs per chromosome and the total number of uncovered bases.
    """
    uncovered_regions: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    total_uncovered = 0
    run_chrom = None
    run_start = None
    run_end = None

    def flush():
        if run_chrom is not None:
            uncovered_regions[run_chrom].append((run_start, run_end))

    for interval in intervals:
        chrom, start, end, cov = interval[0], int(interval[1]), int(interval[2]), float(interval[3])
        if chrom == "genome":
            continue
        if cov < min_coverage:
            total_uncovered += end - start
            if run_chrom == chrom and run_end == start:
                run_end = end
            else:
                flush()
                run_chrom, run_start, run_end = chrom, start, end
        else:
            flush()
            run_chrom = run_start = run_end = None

    flush()
    return dict(uncovered_regions), total_uncovered


class PSLParser:
    """Converts PSL hits into a sorted BedTool of aligned blocks."""
    
    @staticmethod
    def parse_psl_to_bed(
        psl_path: Path,
        min_length: int,
        min_similarity: float,
        temp_dir: Optional[Path] = None,
        basename: str = "temp_fill.bed",
        strand: str = "both"
    ) -> Any:
        """
        Write one BED row per aligned block for hits with aligned length >= min_length
        and BLAT identity >= min_similarity, and return the sorted BedTool.
        """
        temp_bed = basename if temp_dir is None else str(temp_dir / basename)
        kept = 0
        with open(temp_bed, "w") as f:
            for hit in filter_hits(parse_alignments(psl_path), min_similarity, min_length, strand=strand):
                kept += 1
                for start, end in hit.target_blocks:
                    f.write(f"{hit.t_name}\t{start}\t{end}\t{hit.q_name}\t{kept}\n")
        logging.info(f"Kept {kept} PSL hits after filtering")
        return BedTool(temp_bed).sort()


class GenomeFileHandler:
    """Handles genome file creation and management."""
    
    @staticmethod
    def create_genome_file(bed: Any, temp_dir: Optional[Path] = None,
                           reference_fasta: Optional[Path] = None) -> str:
        """
        Build a genome file (chromosome sizes) for bedtools genomecov.

        Sizes are read from the reference FASTA when given. Without it the
        size of each reference is the end of its last mapped interval, which
        hides unmapped tails and references with no hits.
        """
        chrom_sizes = defaultdict(int)
        if reference_fasta is not None:
            for ref_id, sequence in read_reference(reference_fasta).items():
                chrom_sizes[ref_id] = len(sequence)
        else:
            logging.warning("No reference FASTA given; reference sizes are taken from the last mapped base")
            for interval in bed:
                chrom_sizes[interval.chrom] = max(chrom_sizes[interval.chrom], interval.end)

        genome_path = "genome_fill.txt" if temp_dir is None else str(temp_dir / "genome_fill.txt")
        with open(genome_path, "w") as gf:
            for chrom, size in chrom_sizes.items():
                gf.write(f"{chrom}\t{size}\n")
        return genome_path


class MappingBuilder:
    """Builds oligo mappings from BED files."""
    
    @staticmethod
    def build_mappings(bed: Any) -> Dict[str, List[OligoMapping]]:
        """
        Build one OligoMapping per hit from a sorted BedTool whose rows are
        aligned blocks. Rows of the same hit share name and score (hit index)
        and are grouped back into one mapping spanning all its blocks.
        """
        grouped: Dict[Tuple[str, str, str], List[Tuple[int, int]]] = defaultdict(list)
        for interval in bed:
            grouped[(interval.chrom, interval.name, str(interval.score))].append((interval.start, interval.end))
        ref_dict = defaultdict(list)
        for (ref_id, oligo_id, hit_id), blocks in grouped.items():
            blocks.sort()
            ref_dict[ref_id].append(OligoMapping(
                oligo_id, ref_id, blocks[0][0], blocks[-1][1], 1.0, hit_id=hit_id, blocks=blocks))
        for ref_id in ref_dict:
            ref_dict[ref_id].sort(key=lambda x: x.start)
        return ref_dict


class CoverageCalculator:
    """Calculates coverage statistics and identifies uncovered regions."""
    
    @staticmethod
    def coverage_from_selected(
        selected: Set,
        all_mappings: Dict[str, List[OligoMapping]],
        genome_file: str,
        temp_dir: Optional[Path] = None
    ) -> Any:
        """
        Build a BedTool from the selected mappings. selected may hold mapping
        keys (see OligoMapping.key) or plain oligo IDs; an ID selects every
        mapping of that oligo.
        """
        temp_bed = "selected_temp_fill.bed" if temp_dir is None else str(temp_dir / "selected_temp_fill.bed")
        with open(temp_bed, "w") as outbed:
            for ref_id, mapping_list in all_mappings.items():
                for m in mapping_list:
                    if m.key in selected or m.oligo_id in selected:
                        for start, end in m.blocks:
                            outbed.write(f"{ref_id}\t{start}\t{end}\t{m.oligo_id}\t{m.hit_id}\n")
        return BedTool(temp_bed).sort()

    @staticmethod
    def compute_uncovered_regions(
        coverage_bed: Any,
        min_coverage: float,
        genome_file: str
    ) -> Tuple[Dict[str, List[Tuple[int, int]]], int, Any]:
        """
        Compute uncovered regions below min_coverage using bedtools genomecov output.
        Returns dictionary of uncovered intervals, total uncovered bases, and the coverage tool.
        """
        coverage = coverage_bed.genomecov(bga=True, g=genome_file)
        uncovered_regions, total_uncovered = merge_uncovered_intervals(coverage, min_coverage)
        return uncovered_regions, total_uncovered, coverage

    @staticmethod
    def calculate_coverage(
        bed: Any,
        min_coverage: float,
        genome_file: str,
        max_coverage: Optional[float] = None
    ) -> Tuple[Dict[str, List[Tuple[int, int]]], int, int, int, List[Tuple[str, int, int, float]], Dict[str, int]]:
        """
        Compute coverage with bedtools genomecov. Returns uncovered regions,
        bases under min_coverage, bases over max_coverage, total bases, the raw
        (chrom, start, end, depth) intervals and the chromosome sizes.
        """
        chrom_sizes: Dict[str, int] = {}
        with open(genome_file) as gf:
            for line in gf:
                chrom, size = line.strip().split()
                chrom_sizes[chrom] = int(size)
        total_bases = sum(chrom_sizes.values())

        coverage = bed.genomecov(bga=True, g=genome_file)
        coverage_data = [(iv[0], int(iv[1]), int(iv[2]), float(iv[3])) for iv in coverage if iv[0] != "genome"]
        uncovered_regions, bases_under = merge_uncovered_intervals(coverage_data, min_coverage)
        bases_over = 0
        if max_coverage is not None:
            bases_over = sum(e - st for _, st, e, cov in coverage_data if cov > max_coverage)
        return uncovered_regions, bases_under, bases_over, total_bases, coverage_data, chrom_sizes


class SequenceLoader:
    """Loads reference sequences from FASTA files."""
    
    @staticmethod
    def load_reference_sequences(fasta_path: Path) -> Dict[str, str]:
        """Load reference sequences from FASTA file."""
        sequences = {}
        try:
            sequences = read_reference(fasta_path)
            logging.info(f"Loaded {len(sequences)} reference sequences")
        except InputError:
            raise
        except Exception as e:
            logging.error(f"Error loading reference sequences: {e}")
            raise
        return sequences


class CoverageAnalysisOrchestrator:
    """Orchestrates coverage analysis workflow."""
    
    def __init__(self):
        """Initialize coverage analysis orchestrator."""
        self.psl_parser = PSLParser()
        self.genome_handler = GenomeFileHandler()
        self.mapping_builder = MappingBuilder()
        self.coverage_calculator = CoverageCalculator()
        self.sequence_loader = SequenceLoader()
        self.forced_handler = ForcedOligoHandler()
    
    def setup_analysis(
        self,
        psl_path: Path,
        min_length: int,
        min_similarity: float,
        temp_dir: Optional[Path] = None,
        reference_fasta: Optional[Path] = None,
        strand: str = "both"
    ) -> Tuple[Any, Dict[str, List[OligoMapping]], str]:
        """Set up the analysis by parsing PSL and creating necessary files."""
        # Parse PSL to BED
        bed = self.psl_parser.parse_psl_to_bed(
            psl_path, min_length, min_similarity, temp_dir, strand=strand
        )
        
        # Build mappings
        mappings_dict = self.mapping_builder.build_mappings(bed)
        
        # Create genome file
        genome_file = self.genome_handler.create_genome_file(bed, temp_dir, reference_fasta)
        
        return bed, mappings_dict, genome_file
    
    def create_coverage_calculator(self, genome_file: str, temp_dir: Optional[Path] = None):
        """Create a coverage calculator function for use with multi-pass selection."""
        def calculate_coverage_for_selection(
            selected: Set,
            all_mappings: Dict[str, List[OligoMapping]],
            min_coverage: float
        ) -> Tuple[Dict[str, List[Tuple[int, int]]], int]:
            """Calculate coverage for the multi-pass selection algorithm."""
            coverage_bed = self.coverage_calculator.coverage_from_selected(
                selected, all_mappings, genome_file, temp_dir
            )
            uncovered_regions, total_uncovered, _ = self.coverage_calculator.compute_uncovered_regions(
                coverage_bed, min_coverage, genome_file
            )
            return uncovered_regions, total_uncovered
        
        return calculate_coverage_for_selection
