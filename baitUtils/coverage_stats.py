#!/usr/bin/env python3

"""
coverage_stats.py

Comprehensive coverage statistics analysis for oligo set evaluation.
Analyzes PSL mapping files and reference sequences to compute detailed
coverage metrics including breadth, depth, uniformity, and distributions.
"""

import logging
from pathlib import Path
from typing import Dict, Any, Iterable, Optional, Sequence
import numpy as np
import pandas as pd
from datetime import datetime


from baitUtils.cli_utils import InputError
from baitUtils.coverage_engine import (  # noqa: F401  (find_gap_intervals re-exported)
    breadth_by_identity, depth_arrays, find_gap_intervals, mappings_from_hits, n_masks, read_reference,
)
from baitUtils.mapping_utils import SequenceLoader, parse_alignments, build_hit_table


logger = logging.getLogger(__name__)

UNGROUPED = "ungrouped"


def read_groups(path: Path, reference_ids: Iterable[str]) -> Dict[str, str]:
    """
    Reference groups from a tab-separated file (reference_id, group), as a
    group for every id in reference_ids; ids not listed are "ungrouped".

    Empty lines and lines starting with '#' are skipped, and columns after
    the second are not used. Rows naming ids not in reference_ids are
    ignored with one warning. A line without a tab, an empty id or group, or
    a reference listed with two different groups is an input error. A
    leading byte order mark is skipped.
    """
    reference_ids = list(reference_ids)
    known = set(reference_ids)
    listed: Dict[str, str] = {}
    ignored = 0
    try:
        with open(path, encoding="utf-8-sig") as handle:
            for lineno, line in enumerate(handle, start=1):
                if not line.strip() or line.lstrip().startswith("#"):
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 2:
                    raise InputError(f"{path} line {lineno}: expected reference_id<TAB>group, found no tab")
                ref, group = fields[0].strip(), fields[1].strip()
                if not ref or not group:
                    raise InputError(f"{path} line {lineno}: empty reference id or group")
                if ref not in known:
                    ignored += 1
                elif listed.setdefault(ref, group) != group:
                    raise InputError(f"{path} line {lineno}: {ref} is already in group '{listed[ref]}'")
    except OSError as e:
        raise InputError(f"Cannot read groups file {path}: {e.strerror or e}") from None
    except UnicodeDecodeError:
        raise InputError(f"Cannot read groups file {path}: not a text file") from None
    if ignored:
        logger.warning(f"Groups file {path}: ignored {ignored} {'row' if ignored == 1 else 'rows'} "
                       f"naming references not in the reference FASTA")
    return {ref: listed.get(ref, UNGROUPED) for ref in reference_ids}


def group_summary(per_reference: Dict[str, Dict], groups: Dict[str, str]) -> Dict[str, Dict[str, float]]:
    """
    Coverage per reference group, from the per-reference statistics.

    coverage_breadth is pooled (covered bases over total bases of the group)
    and coverage_breadth_non_n the same over bases that are not N;
    min_breadth, median_breadth and max_breadth are over the breadths of the
    group's references. Groups are in order of their first reference.
    """
    members: Dict[str, list] = {}
    for ref_id, stats in per_reference.items():
        members.setdefault(groups.get(ref_id, UNGROUPED), []).append(stats)
    summary = {}
    for group, refs in members.items():
        total = sum(r['length'] for r in refs)
        assessable = sum(r['length'] - r['n_bases'] for r in refs)
        covered = sum(r['covered_bases'] for r in refs)
        # per-reference statistics hold the non-N breadth, not the base count
        covered_non_n = sum(round(r['coverage_breadth_non_n'] * (r['length'] - r['n_bases']) / 100.0)
                            for r in refs)
        breadths = [r['coverage_breadth'] for r in refs]
        summary[group] = {
            'n_references': len(refs),
            'total_bases': total,
            'coverage_breadth': covered / total * 100.0 if total else 0.0,
            'coverage_breadth_non_n': covered_non_n / assessable * 100.0 if assessable else 0.0,
            'min_breadth': float(min(breadths)),
            'median_breadth': float(np.median(breadths)),
            'max_breadth': float(max(breadths)),
        }
    return summary


class CoverageAnalyzer:
    """Comprehensive coverage statistics analyzer."""
    
    def __init__(
        self,
        psl_file: Path,
        reference_file: Path,
        min_coverage: float = 1.0,
        target_coverage: float = 10.0,
        min_identity: float = 90.0,
        min_length: int = 100,
        oligos_file: Optional[Path] = None,
        strand: str = "both",
        max_hits: Optional[int] = None,
        reference_sequences: Optional[Dict[str, str]] = None,
        identity_tiers: Optional[Sequence[float]] = None,
        target_mask: Optional[Dict[str, np.ndarray]] = None,
        groups: Optional[Dict[str, str]] = None,
    ):
        """
        Initialize the coverage analyzer.
        
        Args:
            psl_file: Path to PSL mapping file
            reference_file: Path to reference FASTA file
            min_coverage: Minimum coverage threshold
            target_coverage: Target coverage depth for analysis
            min_identity: Minimum mapping identity to consider
            min_length: Minimum mapping length to consider
            oligos_file: Input oligo FASTA; needed for a true mapping efficiency
            strand: 'both', 'plus' or 'minus'; hits on the other strand are dropped
            max_hits: Baits with more passing hits than this are treated as
                unmapped (off-target filter); None keeps every bait
            reference_sequences: Already parsed reference ({id: sequence});
                reference_file is read only when this is None
            identity_tiers: Minimum percent identities at which coverage is
                also reported (coverage_by_identity); the other statistics
                use min_identity only
            target_mask: Target regions ({id: bool array}, True inside a
                target, from coverage_engine.read_target_mask); coverage
                over them is reported under stats['targets']. The other
                statistics stay computed over whole references
            groups: Group of each reference (from read_groups); the
                per-group summary is reported under stats['groups']
        """
        self.psl_file = Path(psl_file)
        self.reference_file = Path(reference_file)
        self.oligos_file = Path(oligos_file) if oligos_file else None
        self.strand = strand
        self.max_hits = max_hits
        self.min_coverage = min_coverage
        self.target_coverage = target_coverage
        self.min_identity = min_identity
        self.min_length = min_length
        self.identity_tiers = list(identity_tiers or [])
        self.target_mask = target_mask
        self.groups = groups
        
        # Data storage
        self._given_sequences = reference_sequences
        self.reference_sequences = {}
        self.mappings = []
        self.coverage_arrays = {}
        self.n_masks = {}
        self.hit_table = None
        self._kept_hits = []
        self._tier_hits = []
        self.stats = {}
    
    def analyze(self) -> Dict[str, Any]:
        """
        Perform comprehensive coverage analysis.
        
        Returns:
            Dictionary containing all coverage statistics
        """
        logging.info("Loading reference sequences...")
        self._load_reference_sequences()
        
        logging.info("Parsing mapping data...")
        self._parse_psl_file()
        
        logging.info("Computing coverage arrays...")
        self._compute_coverage_arrays()
        
        logging.info("Calculating statistics...")
        self._calculate_statistics()
        
        return self.stats
    
    def _load_reference_sequences(self) -> None:
        """Load reference sequences, from the FASTA file unless already given."""
        try:
            sequences = self._given_sequences
            if sequences is None:
                sequences = read_reference(self.reference_file)
            for ref_id, sequence in sequences.items():
                self.reference_sequences[ref_id] = {
                    'sequence': sequence,
                    'length': len(sequence)
                }
            self.n_masks = n_masks(sequences)
            
            total_length = sum(ref['length'] for ref in self.reference_sequences.values())
            logging.info(f"Loaded {len(self.reference_sequences)} reference sequences "
                        f"({total_length:,} bp total)")
            
        except InputError:
            raise
        except Exception as e:
            logging.error(f"Error loading reference sequences: {e}")
            raise
    
    def _parse_psl_file(self) -> None:
        """
        Parse the PSL file and keep hits passing the identity and length filters.

        Hits on references absent from the reference FASTA are dropped before
        anything is counted, with one warning.
        """
        total = 0
        off_reference = 0
        kept_hits = []
        tier_hits = []
        lowest_tier = min(self.identity_tiers, default=None)
        wanted_strand = {"plus": "+", "minus": "-"}.get(self.strand)
        lowest_used = self.min_identity if lowest_tier is None else min(lowest_tier, self.min_identity)
        for hit in parse_alignments(self.psl_file):
            total += 1
            if wanted_strand is not None and hit.strand != wanted_strand:
                continue
            if hit.aligned_length < self.min_length:
                continue
            # without loaded sequences there is nothing to check the names against
            if self.reference_sequences and hit.t_name not in self.reference_sequences:
                off_reference += hit.identity >= lowest_used
                continue
            if lowest_tier is not None and hit.identity >= lowest_tier:
                tier_hits.append(hit)
            if hit.identity < self.min_identity:
                continue
            kept_hits.append(hit)
            self.mappings.append({
                'query_name': hit.q_name,
                'target_name': hit.t_name,
                'target_start': hit.t_start,
                'target_end': hit.t_end,
                'length': hit.aligned_length,
                'identity': hit.identity,
                'matches': hit.matches,
                'strand': hit.strand,
                'blocks': hit.target_blocks,
            })
        self._kept_hits = kept_hits
        self._tier_hits = tier_hits
        self.hit_table = build_hit_table(kept_hits)
        logging.info(f"Parsed {len(self.mappings)} valid mappings from {total} total lines")
        if off_reference:
            logger.warning(f"Skipped {off_reference} {'hit' if off_reference == 1 else 'hits'} "
                           f"on references not in the reference FASTA")
        
        # Off-target filter: baits with too many passing hits count as unmapped
        if self.max_hits is not None and len(self.hit_table):
            multi = set(self.hit_table.loc[self.hit_table['n_hits'] > self.max_hits, 'oligo_id'])
            self.hit_table['multi_mapping_excluded'] = self.hit_table['oligo_id'].isin(multi)
            if multi:
                self.mappings = [m for m in self.mappings if m['query_name'] not in multi]
                self._kept_hits = [h for h in self._kept_hits if h.q_name not in multi]
                self._tier_hits = [h for h in self._tier_hits if h.q_name not in multi]
                logging.info(f"Excluded {len(multi)} baits with more than {self.max_hits} hits "
                             f"({len(self.mappings)} mappings remain)")
    
    def _compute_coverage_arrays(self) -> None:
        """Depth arrays per reference from the aligned blocks of the kept hits (coverage engine)."""
        lengths = {ref_id: ref['length'] for ref_id, ref in self.reference_sequences.items()}
        mappings = mappings_from_hits(self._kept_hits, lengths)
        self.coverage_arrays = depth_arrays(
            (m for maps in mappings.values() for m in maps), lengths
        )
        logging.info("Coverage arrays computed for all reference sequences")

    def _calculate_statistics(self) -> None:
        """Calculate comprehensive coverage statistics."""
        self.stats = {
            'analysis_date': datetime.now().isoformat(),
            'parameters': {
                'min_coverage': self.min_coverage,
                'target_coverage': self.target_coverage,
                'min_identity': self.min_identity,
                'min_length': self.min_length
            }
        }
        
        # Basic mapping statistics
        unique_queries = len(set(m['query_name'] for m in self.mappings))
        total_oligos = self._count_total_oligos()
        self.stats.update({
            'total_mappings': len(self.mappings),
            'strand': self.strand,
            'strand_counts': {
                '+': sum(1 for m in self.mappings if m.get('strand') == '+'),
                '-': sum(1 for m in self.mappings if m.get('strand') == '-'),
            },
            'mapped_oligos': unique_queries,
            'total_oligos': total_oligos,
            'mapping_efficiency': (unique_queries / max(1, total_oligos)) * 100
        })
        
        # Reference statistics
        total_ref_length = sum(ref['length'] for ref in self.reference_sequences.values())
        self.stats.update({
            'reference_sequences': len(self.reference_sequences),
            'reference_length': total_ref_length
        })
        
        # Coverage depth statistics
        self._calculate_depth_statistics()
        
        # Coverage breadth statistics
        self._calculate_breadth_statistics()
        
        # Coverage over the target regions, if any
        self._calculate_target_statistics()
        
        # Coverage uniformity statistics
        self._calculate_uniformity_statistics()
        
        # Per-reference statistics
        self._calculate_per_reference_statistics()
        
        # Summary per reference group, if groups were given
        self.stats['groups'] = (None if self.groups is None
                                else group_summary(self.stats['per_reference'], self.groups))
        
        # Coverage at the requested identity tiers
        self.stats['coverage_by_identity'] = breadth_by_identity(
            self._tier_hits,
            {ref_id: ref['length'] for ref_id, ref in self.reference_sequences.items()},
            self.n_masks, self.identity_tiers, self.min_coverage,
        ) if self.identity_tiers else []
        
        logging.info("Comprehensive statistics calculated")
    
    def sequences(self) -> Dict[str, str]:
        """
        The reference sequences as loaded (case preserved), keyed by id, for
        the gap and reference analyzers so that the FASTA is read once.
        """
        return {ref_id: ref['sequence'] for ref_id, ref in self.reference_sequences.items()}
    
    def _count_total_oligos(self) -> int:
        """Count oligos in the input FASTA, or fall back to the mapped count."""
        if self.oligos_file is not None:
            return SequenceLoader.count_sequences(str(self.oligos_file))
        logging.warning("No oligo FASTA given; mapping efficiency is computed from mapped oligos only")
        return len(set(m['query_name'] for m in self.mappings))
    
    def _calculate_depth_statistics(self) -> None:
        """Calculate coverage depth statistics."""
        # Concatenate all coverage arrays
        all_coverage = np.concatenate(list(self.coverage_arrays.values()))
        
        # Basic depth statistics
        self.stats.update({
            'mean_depth': float(np.mean(all_coverage)),
            'median_depth': float(np.median(all_coverage)),
            'depth_std': float(np.std(all_coverage)),
            'max_depth': int(np.max(all_coverage)),
            'min_depth': int(np.min(all_coverage))
        })
        
        # Depth distribution
        depth_thresholds = [1, 5, 10, 20, 50, 100]
        depth_dist = {}
        
        for threshold in depth_thresholds:
            bases_above = np.sum(all_coverage >= threshold)
            percentage = (bases_above / len(all_coverage)) * 100.0
            depth_dist[threshold] = percentage
        
        self.stats['depth_distribution'] = depth_dist
        
        # Coverage histogram data
        hist, bin_edges = np.histogram(all_coverage, bins=50)
        self.stats['depth_histogram'] = {
            'counts': hist.tolist(),
            'bin_edges': bin_edges.tolist()
        }
    
    def _calculate_breadth_statistics(self) -> None:
        """
        Coverage breadth over the whole reference, and over the bases that
        are not N (assessable bases), since N runs cannot be covered.
        """
        total_bases = sum(len(cov_array) for cov_array in self.coverage_arrays.values())
        covered_bases = sum(
            int(np.sum(cov_array >= self.min_coverage))
            for cov_array in self.coverage_arrays.values()
        )
        n_bases = sum(int(mask.sum()) for mask in self.n_masks.values())
        covered_non_n = sum(
            int(np.sum((cov_array >= self.min_coverage) & ~self.n_masks[ref_id]))
            for ref_id, cov_array in self.coverage_arrays.items() if ref_id in self.n_masks
        )
        assessable = total_bases - n_bases
        
        self.stats.update({
            'total_bases': total_bases,
            'n_bases': n_bases,
            'assessable_bases': assessable,
            'covered_bases': covered_bases,
            'uncovered_bases': total_bases - covered_bases,
            'coverage_breadth': (covered_bases / total_bases * 100.0) if total_bases > 0 else 0.0,
            'coverage_breadth_non_n': (covered_non_n / assessable * 100.0) if assessable > 0 else 0.0,
        })
        
        # Target coverage breadth
        target_covered = sum(
            np.sum(cov_array >= self.target_coverage)
            for cov_array in self.coverage_arrays.values()
        )
        
        self.stats['target_coverage_breadth'] = (
            (target_covered / total_bases * 100.0) if total_bases > 0 else 0.0
        )
    
    def _calculate_target_statistics(self) -> None:
        """
        Coverage over the bases inside the target regions: breadth over all
        target bases and over target bases that are not N, mean depth, and
        the uncovered stretches of target sequence that is not N (gaps of
        any length, clipped at target ends). None without targets.
        """
        if self.target_mask is None:
            self.stats['targets'] = None
            return
        target_bases = covered = assessable = covered_non_n = gap_count = gap_bases = 0
        depth_sum = 0
        for ref_id, cov_array in self.coverage_arrays.items():
            target = self.target_mask.get(ref_id)
            if target is None or not target.any():
                continue
            above = cov_array >= self.min_coverage
            in_target_non_n = target & ~self.n_masks[ref_id]
            target_bases += int(target.sum())
            covered += int((above & target).sum())
            assessable += int(in_target_non_n.sum())
            covered_non_n += int((above & in_target_non_n).sum())
            depth_sum += int(cov_array[target].sum(dtype=np.int64))
            gaps = find_gap_intervals(cov_array, self.min_coverage, ~in_target_non_n)
            gap_count += len(gaps)
            gap_bases += sum(end - start for start, end in gaps)
        self.stats['targets'] = {
            'target_bases': target_bases,
            'coverage_breadth': covered / target_bases * 100.0 if target_bases else 0.0,
            'coverage_breadth_non_n': covered_non_n / assessable * 100.0 if assessable else 0.0,
            'mean_depth': depth_sum / target_bases if target_bases else 0.0,
            'gap_count': gap_count,
            'gap_bases': gap_bases,
        }
    
    def _calculate_uniformity_statistics(self) -> None:
        """Calculate coverage uniformity statistics."""
        all_coverage = np.concatenate(list(self.coverage_arrays.values()))
        covered_positions = all_coverage[all_coverage >= self.min_coverage]
        
        if len(covered_positions) > 0:
            # Coefficient of variation for covered positions
            cv = np.std(covered_positions) / np.mean(covered_positions)
            
            # Gini coefficient (measure of inequality)
            gini = self._calculate_gini_coefficient(covered_positions)
            
            self.stats.update({
                'coverage_cv': float(cv),
                'coverage_gini': float(gini),
                'uniformity_score': max(0.0, 1.0 - cv)  # Simple uniformity metric
            })
        else:
            # Nothing covered: uniformity is undefined (NaN, written as null in
            # JSON), not maximally uneven; the benchmark reports it as not applicable
            self.stats.update({
                'coverage_cv': float('nan'),
                'coverage_gini': float('nan'),
                'uniformity_score': float('nan')
            })
    
    def _calculate_gini_coefficient(self, values: np.ndarray) -> float:
        """Calculate Gini coefficient for coverage uniformity."""
        if len(values) == 0:
            return 1.0
        
        sorted_values = np.sort(values)
        n = len(sorted_values)
        
        # Calculate Gini coefficient
        index = np.arange(1, n + 1)
        gini = (2 * np.sum(index * sorted_values)) / (n * np.sum(sorted_values)) - (n + 1) / n
        
        return gini
    
    def _calculate_per_reference_statistics(self) -> None:
        """Calculate statistics for each reference sequence."""
        per_ref_stats = {}
        
        # Hit counts per reference and strand in one pass over the mappings
        strand_hits = {ref_id: {'+': 0, '-': 0} for ref_id in self.coverage_arrays}
        for m in self.mappings:
            counts = strand_hits.get(m['target_name'])
            if counts is not None and m.get('strand') in counts:
                counts[m['strand']] += 1
        
        for ref_id, cov_array in self.coverage_arrays.items():
            ref_length = len(cov_array)
            covered = cov_array >= self.min_coverage
            covered_bases = int(np.sum(covered))
            n_mask = self.n_masks.get(ref_id, np.zeros(ref_length, dtype=bool))
            n_bases = int(n_mask.sum())
            assessable = ref_length - n_bases
            
            stats = {
                'length': ref_length,
                'n_bases': n_bases,
                'coverage_breadth_non_n': (int(np.sum(covered & ~n_mask)) / assessable * 100.0) if assessable > 0 else 0.0,
                'plus_hits': strand_hits[ref_id]['+'],
                'minus_hits': strand_hits[ref_id]['-'],
                'mean_depth': float(np.mean(cov_array)),
                'max_depth': int(np.max(cov_array)),
                'covered_bases': int(covered_bases),
                'coverage_breadth': (covered_bases / ref_length * 100.0) if ref_length > 0 else 0.0,
                'gaps': self._count_gaps_in_sequence(cov_array, n_mask)
            }
            
            per_ref_stats[ref_id] = stats
        
        self.stats['per_reference'] = per_ref_stats
    
    def _count_gaps_in_sequence(self, coverage_array: np.ndarray, n_mask: Optional[np.ndarray] = None) -> int:
        """Count number of coverage gaps in a sequence."""
        return len(find_gap_intervals(coverage_array, self.min_coverage, n_mask))
    
    def export_coverage_data(self, output_dir: Path, per_position: bool = True):
        """
        Export a run-length bedGraph of depth (0-based half-open, compact for
        large references), gap regions in BED format and, with per_position,
        the per-position coverage as CSV (1-based positions; one row per
        base, so large for long references). Returns the per-position
        DataFrame (empty when not requested) and a DataFrame of gap regions.
        """
        data_dir = Path(output_dir) / "data"
        data_dir.mkdir(exist_ok=True)
        
        frames = []
        bedgraph_file = data_dir / "coverage.bedgraph"
        with open(bedgraph_file, "w") as bg:
            for ref_id, cov_array in self.coverage_arrays.items():
                cov_array = np.asarray(cov_array)
                if per_position:
                    frames.append(pd.DataFrame({
                        'chromosome': np.repeat(ref_id, cov_array.size),
                        'position': np.arange(1, cov_array.size + 1, dtype=np.int64),
                        'coverage': cov_array,
                    }))
                if cov_array.size:
                    change = np.flatnonzero(np.diff(cov_array)) + 1
                    starts = np.concatenate(([0], change))
                    ends = np.concatenate((change, [cov_array.size]))
                    for start, end, depth in zip(starts, ends, cov_array[starts]):
                        bg.write(f"{ref_id}\t{start}\t{end}\t{int(depth)}\n")
        
        coverage_df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(
            columns=['chromosome', 'position', 'coverage'])
        if per_position:
            coverage_file = data_dir / "coverage_per_position.csv"
            coverage_df.to_csv(coverage_file, index=False)
            logging.info(f"Coverage data exported to {coverage_file} and {bedgraph_file}")
        else:
            logging.info(f"Coverage depth exported to {bedgraph_file}")
        
        gap_regions = []
        for ref_id, cov_array in self.coverage_arrays.items():
            for gap_start, gap_end in find_gap_intervals(cov_array, self.min_coverage, self.n_masks.get(ref_id)):
                gap_regions.append({'chromosome': ref_id, 'start': gap_start, 'end': gap_end,
                                    'length': gap_end - gap_start})
        gap_file = data_dir / "gap_regions.bed"
        with open(gap_file, 'w') as f:
            for gap in gap_regions:
                f.write(f"{gap['chromosome']}\t{gap['start']}\t{gap['end']}\n")
        logging.info(f"{len(gap_regions)} gap regions exported to {gap_file}")
        
        return coverage_df, pd.DataFrame(gap_regions)
