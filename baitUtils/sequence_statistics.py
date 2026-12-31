#!/usr/bin/env python3

"""
sequence_statistics.py

Main command for calculating bait/oligo sequence statistics with filtering capabilities.
Refactored from stats.py for better organization and maintainability.
"""

import argparse
import logging
import multiprocessing
import os
import sys
import gzip
from pathlib import Path
from typing import Dict, List, Any, Iterable, Optional, Tuple
from Bio import SeqIO
from Bio.Seq import Seq

from baitUtils._version import __version__
from baitUtils import sequence_analysis
from baitUtils.cli_utils import InputError, add_argument, add_logging_arguments, logging_kwargs, positive_int
from baitUtils.logging_utils import ensure_logging
from baitUtils.sequence_analysis import SequenceAnalyzer


def _duplicate_key(sequence: str) -> str:
    """
    The same key for a sequence and its reverse complement, case ignored.
    IUPAC ambiguity codes are complemented (R and Y, K and M, ...).
    """
    upper = sequence.upper()
    return min(upper, str(Seq(upper).reverse_complement()))


def _first_occurrences(records: Iterable[Tuple[str, str]]) -> List[str]:
    """
    For each record, in input order, the ID of the first earlier record with the
    same sequence or reverse complement (case ignored), or '' if there is none.
    """
    first_ids: Dict[str, str] = {}
    duplicate_of = []
    for seq_id, sequence in records:
        key = _duplicate_key(sequence)
        duplicate_of.append(first_ids.get(key, ''))
        first_ids.setdefault(key, seq_id)
    return duplicate_of


def find_duplicates(records: Iterable[Tuple[str, str]]) -> Dict[str, str]:
    """
    Find duplicate baits.

    Args:
        records: (bait ID, sequence) pairs in input order

    Returns:
        Dictionary from each duplicate bait ID to the ID of the first earlier
        bait with the same sequence or reverse complement (case ignored)
    """
    records = list(records)
    return {seq_id: first for (seq_id, _), first in zip(records, _first_occurrences(records)) if first}


class SequenceFilter:
    """Filter sequences based on various criteria."""
    
    def __init__(self, length: int = 120, complete: bool = False, no_ns: bool = False,
                 min_gc: Optional[float] = None, max_gc: Optional[float] = None,
                 min_tm: Optional[float] = None, max_tm: Optional[float] = None,
                 max_mask: Optional[float] = None,
                 min_hairpin_dg: Optional[float] = None, min_dimer_dg: Optional[float] = None):
        """
        Initialize sequence filter with criteria.
        
        Args:
            length: Target sequence length
            complete: Require sequences to be exact length
            no_ns: Exclude sequences with N bases
            min_gc: Minimum GC content percentage
            max_gc: Maximum GC content percentage
            min_tm: Minimum melting temperature
            max_tm: Maximum melting temperature
            max_mask: Maximum percentage of masked (lowercase) bases
        """
        self.length = length
        self.complete = complete
        self.no_ns = no_ns
        self.min_gc = min_gc
        self.max_gc = max_gc
        self.min_tm = min_tm
        self.max_tm = max_tm
        self.max_mask = max_mask
        self.min_hairpin_dg = min_hairpin_dg
        self.min_dimer_dg = min_dimer_dg
    
    def passes_filters(self, sequence: str, stats: Dict[str, Any]) -> bool:
        """
        Check if sequence passes all filter criteria.
        
        Args:
            sequence: DNA sequence
            stats: Pre-calculated sequence statistics
            
        Returns:
            True if sequence passes all filters
        """
        # Length filter
        if self.complete and len(sequence) != self.length:
            return False
        
        # N bases filter
        if self.no_ns and stats['n_count'] > 0:
            return False
        
        # GC content filters
        if self.min_gc is not None and stats['gc_content'] < self.min_gc:
            return False
        if self.max_gc is not None and stats['gc_content'] > self.max_gc:
            return False
        
        # Melting temperature filters. A sequence whose Tm cannot be computed
        # (empty, or no A/C/G/T) fails a Tm filter the user asked for.
        tm = stats['melting_temperature']
        if self.min_tm is not None or self.max_tm is not None:
            if tm == 'NA':
                return False
            if self.min_tm is not None and tm < self.min_tm:
                return False
            if self.max_tm is not None and tm > self.max_tm:
                return False
        
        # Masked bases filter
        if self.max_mask is not None and stats['masked_percentage'] > self.max_mask:
            return False
        
        # Secondary structure filters: reject sequences with dG below the threshold,
        # and sequences whose dG cannot be computed when the filter is set
        for key, threshold in (('hairpin_dg', self.min_hairpin_dg), ('self_dimer_dg', self.min_dimer_dg)):
            if threshold is None:
                continue
            value = stats.get(key, 'NA')
            if value == 'NA' or value < threshold:
                return False
        
        return True


class SequenceStatsCalculator:
    """Main class for calculating sequence statistics."""
    
    def __init__(self, num_processes: int = 1, na: float = 50.0, dnac1: float = 250.0,
                 dnac2: float = 250.0, hybridization_temp: float = 65.0):
        """
        Initialize statistics calculator.
        
        Args:
            num_processes: Number of processes for parallel processing
            na: Monovalent salt concentration for Tm (mM)
            dnac1: Concentration of the more abundant strand (nM)
            dnac2: Concentration of the less abundant strand (nM)
            hybridization_temp: Temperature for secondary structure prediction (C)
        """
        self.num_processes = num_processes
        self.analyzer = SequenceAnalyzer(
            na_equivalent=na,
            dnac1_equivalent=dnac1,
            dnac2_equivalent=dnac2,
            hybridization_temp=hybridization_temp,
        )
    
    def process_sequences(self, input_file: str, seq_filter: Optional[SequenceFilter] = None,
                         sample_size: Optional[int] = None,
                         remove_duplicates: bool = False) -> List[Dict[str, Any]]:
        """
        Process sequences from FASTA file and calculate statistics.
        
        Args:
            input_file: Path to input FASTA file
            seq_filter: Optional sequence filter
            sample_size: Optional number of sequences to sample
            remove_duplicates: Among copies of one sequence (or its reverse
                complement), keep only the first copy that passes the filters
            
        Returns:
            List of sequence statistics dictionaries
        """
        sequences = self._load_sequences(input_file, sample_size)
        
        if self.num_processes > 1:
            results = self._process_parallel(sequences)
        else:
            results = self._process_sequential(sequences)
        
        # Apply filters if provided
        for result in results:
            result['kept'] = (seq_filter is None
                              or seq_filter.passes_filters(result.get('original_sequence', ''), result))
        
        # Both processing paths return results in input order, so duplicates
        # are matched to rows by position (record IDs need not be unique).
        # duplicate_of names the first earlier copy whether or not it passes the
        # filters; --remove-duplicates keeps the first copy that passes.
        for result, first_id in zip(results, _first_occurrences(sequences)):
            result['duplicate_of'] = first_id
        if remove_duplicates:
            kept_keys = set()
            for result, (_, sequence) in zip(results, sequences):
                key = _duplicate_key(sequence)
                if key in kept_keys:
                    result['kept'] = False
                elif result['kept']:
                    kept_keys.add(key)
        
        return results
    
    def _load_sequences(self, input_file: str, sample_size: Optional[int] = None) -> List[tuple]:
        """Load sequences from FASTA file."""
        sequences = []
        
        # Handle gzipped files
        if input_file.endswith('.gz'):
            file_handle = gzip.open(input_file, 'rt')
        else:
            file_handle = open(input_file, 'r')
        
        try:
            for i, record in enumerate(SeqIO.parse(file_handle, 'fasta')):
                if sample_size and i >= sample_size:
                    break
                sequences.append((record.id, str(record.seq)))
        finally:
            file_handle.close()
        
        return sequences
    
    def _process_sequential(self, sequences: List[tuple]) -> List[Dict[str, Any]]:
        """Process sequences sequentially."""
        results = []
        for seq_id, sequence in sequences:
            stats = self.analyzer.analyze_sequence(sequence, seq_id)
            stats['original_sequence'] = sequence
            results.append(stats)
        return results
    
    def _process_parallel(self, sequences: List[tuple]) -> List[Dict[str, Any]]:
        """Process sequences in parallel."""
        with multiprocessing.Pool(self.num_processes) as pool:
            results = pool.starmap(self._analyze_single_sequence, sequences)
        return results
    
    def _analyze_single_sequence(self, seq_id: str, sequence: str) -> Dict[str, Any]:
        """Analyze a single sequence (for parallel processing)."""
        stats = self.analyzer.analyze_sequence(sequence, seq_id)
        stats['original_sequence'] = sequence
        return stats
    
    def export_results(self, results: List[Dict[str, Any]], output_dir: Path,
                      save_filtered: bool = False) -> None:
        """
        Export results to files.
        
        Args:
            results: List of sequence statistics
            output_dir: Output directory
            save_filtered: Whether to save filtered FASTA
        """
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        
        # Export statistics to TSV
        stats_file = output_dir / "sequence_statistics.tsv"
        self._export_tsv(results, stats_file)
        
        # Export filtered sequences if requested; written even when nothing
        # passes, so that a file from an earlier run is not left in place
        if save_filtered:
            kept_sequences = [r for r in results if r.get('kept', False)]
            filtered_file = output_dir / "filtered_sequences.fasta"
            self._export_fasta(kept_sequences, filtered_file)
            logging.info(f"Saved {len(kept_sequences)} filtered sequences to {filtered_file}")
        
        # Export summary
        summary_file = output_dir / "summary.txt"
        self._export_summary(results, summary_file)
        
        logging.info(f"Results exported to {output_dir}")
    
    def _export_tsv(self, results: List[Dict[str, Any]], output_file: Path) -> None:
        """Export results to TSV file (the header only when there are no results)."""
        # Get all keys (excluding original_sequence and homopolymer_details)
        exclude_keys = {'original_sequence', 'homopolymer_details'}
        all_keys = set()
        for result in results:
            all_keys.update(result)
        if not results:
            # The columns of a run with records
            all_keys.update(self.analyzer.analyze_sequence('A'), ('kept', 'duplicate_of'))
        
        header = sorted(all_keys - exclude_keys)
        
        with open(output_file, 'w') as f:
            # Write header
            f.write('\t'.join(header) + '\n')
            
            # Write data
            for result in results:
                row = []
                for key in header:
                    value = result.get(key, 'NA')
                    if isinstance(value, float):
                        value = f"{value:.4f}"
                    row.append(str(value))
                f.write('\t'.join(row) + '\n')
    
    def _export_fasta(self, results: List[Dict[str, Any]], output_file: Path) -> None:
        """Export filtered sequences to FASTA."""
        with open(output_file, 'w') as f:
            for result in results:
                seq_id = result.get('sequence_id', 'unknown')
                sequence = result.get('original_sequence', '')
                f.write(f">{seq_id}\n{sequence}\n")
    
    def _export_summary(self, results: List[Dict[str, Any]], output_file: Path) -> None:
        """Export summary statistics."""
        total_sequences = len(results)
        kept_sequences = len([r for r in results if r.get('kept', True)])
        filtered_out = total_sequences - kept_sequences
        duplicates = len([r for r in results if r.get('duplicate_of')])
        
        with open(output_file, 'w') as f:
            f.write("SEQUENCE STATISTICS SUMMARY\n")
            f.write("=" * 40 + "\n\n")
            f.write(f"Total sequences analyzed: {total_sequences:,}\n")
            f.write(f"Sequences kept: {kept_sequences:,}\n")
            f.write(f"Sequences filtered out: {filtered_out:,}\n")
            f.write(f"Duplicate baits (identical or reverse complement): {duplicates:,}\n")
            if total_sequences > 0:
                f.write(f"Filter success rate: {kept_sequences/total_sequences*100:.1f}%\n\n")
            
            if kept_sequences > 0:
                f.write("STATISTICS FOR KEPT SEQUENCES:\n")
                f.write("-" * 30 + "\n")
                
                kept_results = [r for r in results if r.get('kept', True)]
                
                # Calculate summary stats
                gc_values = [r['gc_content'] for r in kept_results if isinstance(r['gc_content'], (int, float))]
                tm_values = [r['melting_temperature'] for r in kept_results if r['melting_temperature'] != 'NA']
                length_values = [r['length'] for r in kept_results]
                
                if gc_values:
                    f.write(f"GC content: {min(gc_values):.1f}% - {max(gc_values):.1f}% (mean: {sum(gc_values)/len(gc_values):.1f}%)\n")
                if tm_values:
                    f.write(f"Melting temperature: {min(tm_values):.1f}C - {max(tm_values):.1f}C (mean: {sum(tm_values)/len(tm_values):.1f}C)\n")
                if length_values:
                    f.write(f"Sequence length: {min(length_values)} - {max(length_values)} bp (mean: {sum(length_values)/len(length_values):.0f} bp)\n")



def add_arguments(parser: argparse.ArgumentParser) -> None:
    """Add command-line arguments for sequence statistics calculation."""
    parser.add_argument('--version', action='version', version=f"baitUtils stats {__version__}")
    
    # Input/output
    add_argument(parser, '-i', '--input', required=True,
                 help='Input FASTA or FASTA.GZ file')
    add_argument(parser, '-o', '--output', dest='outdir', required=True, aliases=('--outdir',),
                 help='Output directory for results')
    
    # Sequence requirements
    add_argument(parser, '-L', '--length', type=int, default=120,
                 help='Target bait length, used with --complete (default: 120)')
    add_argument(parser, '-c', '--complete', action='store_true',
                 help='Require baits to be exact target length')
    add_argument(parser, '-N', '--no-ns', dest='no_ns', action='store_true', aliases=('--noNs',),
                 help='Exclude sequences with N bases')
    
    # GC content filters
    add_argument(parser, '-n', '--min-gc', dest='min_gc', type=float, aliases=('--mingc',),
                 help='Minimum GC content percentage')
    add_argument(parser, '-x', '--max-gc', dest='max_gc', type=float, aliases=('--maxgc',),
                 help='Maximum GC content percentage')
    
    # Melting temperature filters
    add_argument(parser, '-q', '--min-tm', dest='min_tm', type=float, aliases=('--mint',),
                 help='Minimum melting temperature (C)')
    add_argument(parser, '-z', '--max-tm', dest='max_tm', type=float, aliases=('--maxt',),
                 help='Maximum melting temperature (C)')
    
    # Thermodynamic parameters
    parser.add_argument('--na', type=float, default=50.0,
                        help='Monovalent salt concentration for Tm in mM (default: 50)')
    parser.add_argument('--dnac1', type=float, default=250.0,
                        help='Concentration of the more abundant strand in nM (default: 250)')
    parser.add_argument('--dnac2', type=float, default=250.0,
                        help='Concentration of the less abundant strand in nM (default: 250)')
    parser.add_argument('--hyb-temp', dest='hyb_temp', type=float, default=65.0,
                        help='Temperature in C for secondary structure prediction (default: 65)')
    
    parser.add_argument('--min-hairpin-dg', dest='min_hairpin_dg', type=float,
                        help='Reject sequences whose hairpin dG (kcal/mol) is below this value, '
                             'e.g. -3 (requires ViennaRNA)')
    parser.add_argument('--min-dimer-dg', dest='min_dimer_dg', type=float,
                        help='Reject sequences whose self-dimer dG (kcal/mol) is below this value, '
                             'e.g. -6 (requires ViennaRNA)')
    
    add_argument(parser, '-K', '--max-mask', dest='max_mask', type=float, aliases=('--maxmask',),
                 help='Maximum percentage of masked (lowercase) bases')
    
    parser.add_argument('--remove-duplicates', dest='remove_duplicates', action='store_true',
                        help='Among baits with the same sequence or reverse complement (case '
                             'ignored), keep only the first that passes the other filters; use -f '
                             'to write the filtered FASTA')
    
    # Processing options
    add_argument(parser, '-p', '--threads', dest='threads', type=positive_int,
                 default=max(1, multiprocessing.cpu_count() - 1), aliases=('--processes',),
                 help='Number of processes for parallel computation (default: all CPUs but one)')
    parser.add_argument('-s', '--sample', type=positive_int,
                        help='Analyse only the first N sequences')
    
    # Output options
    parser.add_argument('-f', '--filter', action='store_true',
                        help='Save filtered sequences to FASTA')
    add_logging_arguments(parser)

def main(args) -> None:
    """Main function for sequence statistics calculation."""
    # Set up logging
    ensure_logging(**logging_kwargs(args))
    
    # Validate input file
    if not os.path.exists(args.input):
        logging.error(f"Input file not found: {args.input}")
        sys.exit(1)
    if (args.min_hairpin_dg is not None or args.min_dimer_dg is not None) and not sequence_analysis.HAS_VIENNA_RNA:
        raise InputError("--min-hairpin-dg and --min-dimer-dg need ViennaRNA (Python module RNA), which is "
                         "not available (not installed, or its DNA parameters failed to load); "
                         "install it (conda install -c bioconda viennarna) or drop these filters")
    
    # Initialize filter
    seq_filter = SequenceFilter(
        length=args.length,
        complete=args.complete,
        no_ns=args.no_ns,
        min_gc=args.min_gc,
        max_gc=args.max_gc,
        min_tm=args.min_tm,
        max_tm=args.max_tm,
        max_mask=args.max_mask,
        min_hairpin_dg=args.min_hairpin_dg,
        min_dimer_dg=args.min_dimer_dg
    )
    
    # Initialize calculator
    calculator = SequenceStatsCalculator(
        num_processes=args.threads,
        na=args.na,
        dnac1=args.dnac1,
        dnac2=args.dnac2,
        hybridization_temp=args.hyb_temp,
    )
    
    # Process sequences
    logging.info(f"Processing sequences from {args.input}")
    if args.sample:
        logging.info(f"Sampling {args.sample} sequences")
    
    results = calculator.process_sequences(
        args.input, 
        seq_filter=seq_filter,
        sample_size=args.sample,
        remove_duplicates=args.remove_duplicates
    )
    if not results:
        logging.warning(f"No sequences read from {args.input}")
    
    # Export results
    calculator.export_results(results, Path(args.outdir), save_filtered=args.filter)
    
    # Print summary
    total = len(results)
    kept = len([r for r in results if r.get('kept', False)])
    logging.info(f"Analysis complete: {kept}/{total} sequences passed filters")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Calculate sequence statistics with filtering')
    add_arguments(parser)
    args = parser.parse_args()
    main(args)