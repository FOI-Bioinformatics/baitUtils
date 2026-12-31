#!/usr/bin/env python3

"""
sequence_analysis.py

Core sequence analysis functions for oligo/bait analysis.
Provides utilities for calculating sequence properties, statistics, and quality metrics.
"""

import logging
import math
from typing import Union, List, Tuple
from collections import Counter
from math import log2

from Bio import Seq
from Bio.SeqUtils import gc_fraction, MeltingTemp as mt
from Bio.Align import PairwiseAligner

try:
    import RNA  # ViennaRNA package for MFE calculation
    HAS_VIENNA_RNA = True
except ImportError:
    HAS_VIENNA_RNA = False

if HAS_VIENNA_RNA:
    try:
        # Load DNA nearest-neighbour parameters (Mathews 2004) once. ViennaRNA
        # defaults to RNA parameters, which are not appropriate for DNA baits.
        RNA.params_load_DNA_Mathews2004()
    except Exception as e:
        HAS_VIENNA_RNA = False
        logging.getLogger(__name__).warning(
            f"ViennaRNA DNA parameters could not be loaded ({e}); "
            "hairpin and self-dimer energies are not computed")


class SequenceAnalyzer:
    """
    Comprehensive sequence analysis toolkit for oligonucleotide analysis.
    
    Provides methods for calculating various sequence properties including
    GC content, melting temperature, minimum free energy, complexity metrics,
    and secondary structure predictions.
    """
    
    def __init__(self, na_equivalent: float = 50.0, dnac1_equivalent: float = 250.0,
                 dnac2_equivalent: float = 250.0, hybridization_temp: float = 65.0):
        """
        Initialize sequence analyzer with thermodynamic parameters.
        
        Args:
            na_equivalent: Monovalent salt concentration for Tm calculations (mM)
            dnac1_equivalent: Concentration of the more abundant strand (nM)
            dnac2_equivalent: Concentration of the less abundant strand (nM)
            hybridization_temp: Temperature for secondary structure prediction (C)
        """
        self.na_equivalent = float(na_equivalent)
        self.dnac1_equivalent = float(dnac1_equivalent)
        self.dnac2_equivalent = float(dnac2_equivalent)
        self.hybridization_temp = float(hybridization_temp)
        
        # Initialize pairwise aligner for self-alignment
        self.aligner = PairwiseAligner()
        self.aligner.match_score = 2
        self.aligner.mismatch_score = -1
        self.aligner.open_gap_score = -2
        self.aligner.extend_gap_score = -0.5
    
    def calculate_gc_content(self, sequence: str) -> float:
        """Calculate GC content percentage."""
        return gc_fraction(sequence) * 100.0
    
    def calculate_melting_temperature(self, sequence: str) -> Union[float, str]:
        """
        Calculate melting temperature using BioPython's MeltingTemp module.
        
        Args:
            sequence: DNA sequence string
            
        Returns:
            Melting temperature in Celsius, or 'NA' if it cannot be computed.
            A sequence with N or another ambiguity code gives 'NA': Biopython
            drops those bases and would report the Tm of the joined flanks.
        """
        if not sequence or set(sequence.upper()) - set("ACGT"):
            return 'NA'
        try:
            tm = mt.Tm_NN(
                sequence.upper(),
                Na=self.na_equivalent, 
                dnac1=self.dnac1_equivalent, 
                dnac2=self.dnac2_equivalent
            )
            return round(tm, 2)
        except Exception as e:
            logging.debug(f"Tm calculation error for sequence: {e}")
            return 'NA'
    
    def calculate_hairpin_dg(self, sequence: str) -> Union[float, str]:
        """
        Minimum free energy of intramolecular folding (hairpin) in kcal/mol,
        computed with ViennaRNA DNA parameters at the hybridization
        temperature. Values near zero indicate little stable structure.
        Returns 'NA' when ViennaRNA is unavailable.
        """
        if not HAS_VIENNA_RNA or not sequence:
            return 'NA'
        try:
            md = RNA.md()
            md.temperature = self.hybridization_temp
            fc = RNA.fold_compound(sequence.upper(), md)
            structure, mfe = fc.mfe()
            return float(mfe)
        except Exception as e:
            logging.debug(f"Hairpin dG calculation error for sequence: {e}")
            return 'NA'
    
    def calculate_self_dimer_dg(self, sequence: str) -> Union[float, str]:
        """
        Minimum free energy of the homodimer (two copies of the sequence)
        in kcal/mol, computed with ViennaRNA cofolding using DNA parameters
        at the hybridization temperature. Returns 'NA' when ViennaRNA is
        unavailable.
        """
        if not HAS_VIENNA_RNA or not sequence:
            return 'NA'
        try:
            md = RNA.md()
            md.temperature = self.hybridization_temp
            seq = sequence.upper()
            fc = RNA.fold_compound(f"{seq}&{seq}", md)
            structure, mfe = fc.mfe_dimer()
            return float(mfe)
        except Exception as e:
            logging.debug(f"Self-dimer dG calculation error for sequence: {e}")
            return 'NA'
    
    # Backwards-compatible name
    calculate_mfe = calculate_hairpin_dg
    
    def calculate_self_alignment_score(self, sequence: str) -> Union[float, str]:
        """
        Calculate self-alignment score between sequence and its reverse complement.
        
        Args:
            sequence: DNA or RNA sequence
            
        Returns:
            Alignment score or 'NA' if calculation fails
        """
        try:
            # the aligner compares characters, so case (masking) is removed
            sequence = sequence.upper()
            seq_obj = Seq.Seq(sequence)
            reverse_complement = str(seq_obj.reverse_complement())
            
            alignments = self.aligner.align(sequence, reverse_complement)
            if alignments:
                return alignments[0].score
            return 0.0
        except Exception as e:
            logging.debug(f"Self-alignment calculation error: {e}")
            return 'NA'
    
    def calculate_entropy(self, sequence: str) -> float:
        """
        Shannon entropy (bits) of the A/C/G/T composition, at most 2.

        N and other symbols are not counted (they used to count as a fifth
        symbol, giving values above 2 bits); 'NA' without A, C, G or T.
        """
        counts = Counter(base for base in sequence.upper() if base in "ACGT")
        length = sum(counts.values())
        if length == 0:
            return 'NA'
        
        # Calculate entropy
        entropy = 0.0
        for count in counts.values():
            if count > 0:
                probability = count / length
                entropy -= probability * log2(probability)
        
        return entropy
    
    def calculate_complexity(self, sequence: str, k: int = 2) -> float:
        """
        Calculate sequence complexity based on k-mer diversity.
        
        Args:
            sequence: Input sequence
            k: K-mer length for complexity calculation
            
        Returns:
            Complexity score (0-1, higher = more complex)
        """
        sequence = sequence.upper()
        if len(sequence) < k:
            return 0.0
        
        # Generate all k-mers
        kmers = []
        for i in range(len(sequence) - k + 1):
            kmers.append(sequence[i:i+k])
        
        # Calculate complexity as unique k-mers / total k-mers
        if not kmers:
            return 0.0
            
        unique_kmers = len(set(kmers))
        total_kmers = len(kmers)
        
        return unique_kmers / total_kmers
    
    def count_homopolymer_runs(self, sequence: str, min_length: int = 3) -> List[Tuple[str, int, int]]:
        """
        Count homopolymer runs (consecutive identical bases). Runs of N or of
        another non-ACGT symbol are not homopolymers.
        
        Args:
            sequence: Input sequence
            min_length: Minimum run length to report
            
        Returns:
            List of (base, start_pos, length) tuples
        """
        runs = []
        if not sequence:
            return runs
        
        sequence = sequence.upper()
        current_base = sequence[0]
        current_start = 0
        current_length = 1
        
        for i in range(1, len(sequence)):
            if sequence[i] == current_base:
                current_length += 1
            else:
                if current_length >= min_length and current_base in "ACGT":
                    runs.append((current_base, current_start, current_length))
                current_base = sequence[i]
                current_start = i
                current_length = 1
        
        # Check final run
        if current_length >= min_length and current_base in "ACGT":
            runs.append((current_base, current_start, current_length))
        
        return runs
    
    def calculate_dinucleotide_bias(self, sequence: str) -> float:
        """
        Calculate dinucleotide composition bias.
        
        Args:
            sequence: Input sequence
            
        Returns:
            Bias score (0 = uniform, higher = more biased)
        """
        sequence = sequence.upper()
        if len(sequence) < 2:
            return 0.0
        
        # Count dinucleotides
        dinucleotides = []
        for i in range(len(sequence) - 1):
            dinucleotides.append(sequence[i:i+2])
        
        if not dinucleotides:
            return 0.0
        
        # Calculate frequencies
        counts = Counter(dinucleotides)
        frequencies = [count / len(dinucleotides) for count in counts.values()]
        
        # Calculate bias as coefficient of variation
        if not frequencies:
            return 0.0
        
        mean_freq = sum(frequencies) / len(frequencies)
        if mean_freq == 0:
            return 0.0
        
        variance = sum((f - mean_freq) ** 2 for f in frequencies) / len(frequencies)
        return math.sqrt(variance) / mean_freq
    
    def count_n_bases(self, sequence: str) -> int:
        """Count number of N bases in sequence."""
        return sequence.upper().count('N')
    
    def count_masked_bases(self, sequence: str) -> int:
        """Count number of lowercase (masked) bases."""
        return sum(1 for c in sequence if c.islower())
    
    def analyze_sequence(self, sequence: str, sequence_id: str = "") -> dict:
        """
        Perform comprehensive sequence analysis.
        
        Args:
            sequence: DNA sequence to analyze
            sequence_id: Optional sequence identifier
            
        Returns:
            Dictionary containing all calculated metrics
        """
        results = {
            'sequence_id': sequence_id,
            'length': len(sequence),
            'gc_content': self.calculate_gc_content(sequence),
            'melting_temperature': self.calculate_melting_temperature(sequence),
            'hairpin_dg': self.calculate_hairpin_dg(sequence),
            'self_dimer_dg': self.calculate_self_dimer_dg(sequence),
            'entropy': self.calculate_entropy(sequence),
            'complexity_2mer': self.calculate_complexity(sequence, k=2),
            'complexity_3mer': self.calculate_complexity(sequence, k=3),
            'self_alignment_score': self.calculate_self_alignment_score(sequence),
            'dinucleotide_bias': self.calculate_dinucleotide_bias(sequence),
            'n_count': self.count_n_bases(sequence),
            'masked_count': self.count_masked_bases(sequence),
            'masked_percentage': (self.count_masked_bases(sequence) / len(sequence) * 100) if sequence else 0
        }
        
        # Add homopolymer analysis
        homopolymer_runs = self.count_homopolymer_runs(sequence)
        results['homopolymer_runs'] = len(homopolymer_runs)
        results['max_homopolymer_length'] = max([run[2] for run in homopolymer_runs], default=0)
        results['homopolymer_details'] = homopolymer_runs
        
        return results


def reverse_complement(sequence: str) -> str:
    """
    Calculate reverse complement of DNA sequence.
    
    Args:
        sequence: DNA sequence string
        
    Returns:
        Reverse complement sequence
    """
    complement_map = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 'N': 'N'}
    new_seq = []
    
    for base in sequence.upper()[::-1]:
        if base in complement_map:
            new_seq.append(complement_map[base])
        else:
            new_seq.append(base)
    
    return ''.join(new_seq)


def clean_sequence(sequence: str, remove_ns: bool = False) -> str:
    """
    Clean sequence by removing non-ATCGN characters.
    
    Args:
        sequence: Input sequence
        remove_ns: If True, also remove N characters
        
    Returns:
        Cleaned sequence
    """
    valid_chars = set('ATCGN')
    if remove_ns:
        valid_chars.remove('N')
    
    return ''.join(c for c in sequence.upper() if c in valid_chars)


def validate_dna_sequence(sequence: str) -> Tuple[bool, str]:
    """
    Validate DNA sequence for allowed characters.
    
    Args:
        sequence: Sequence to validate
        
    Returns:
        Tuple of (is_valid, error_message)
    """
    if not sequence:
        return False, "Empty sequence"
    
    valid_chars = set('ATCGNRYSWKMBDHV')  # Include IUPAC ambiguous codes
    invalid_chars = set(sequence.upper()) - valid_chars
    
    if invalid_chars:
        return False, f"Invalid characters found: {', '.join(sorted(invalid_chars))}"
    
    return True, "Valid DNA sequence"