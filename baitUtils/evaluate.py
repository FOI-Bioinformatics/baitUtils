#!/usr/bin/env python3

"""
evaluate.py

Comprehensive oligo set coverage evaluation command.
Integrates mapping, coverage analysis, visualization, and reporting
to provide complete assessment of oligo set performance against reference sequences.

Usage:
    baitUtils evaluate -i oligos.fasta -r reference.fasta -o coverage_report/
"""

import argparse
import logging
import sys
from pathlib import Path
from typing import Dict, List, Optional
import tempfile
import shutil

from baitUtils._version import __version__
from baitUtils.background import (add_background_arguments, background_summary, check_background,
                                  screen_background, top_background_baits)
from baitUtils.cli_utils import add_logging_arguments, logging_kwargs, positive_float, positive_int, non_negative_int, percent
from baitUtils.logging_utils import ensure_logging
from baitUtils.coverage_engine import read_reference, read_target_mask
from baitUtils.coverage_stats import CoverageAnalyzer, read_groups
from baitUtils.coverage_viz import CoverageVisualizer
from baitUtils.json_export import write_json, tool_versions, arguments_record
from baitUtils.mapping_utils import run_mapper, check_mapper_available
from baitUtils.gap_analysis import GapAnalyzer
from baitUtils.reference_analyzer import ReferenceAnalyzer
from baitUtils.quality_scorer import QualityScorer
from baitUtils.report_generator import InteractiveReportGenerator
from baitUtils.interactive_plots import InteractivePlotter
from baitUtils.benchmark import BenchmarkAnalyzer


def add_arguments(parser):
    """Add command-line arguments for the 'evaluate' subcommand."""
    parser.add_argument('--version', action='version', version=f"baitUtils evaluate {__version__}")
    
    # Required arguments
    parser.add_argument(
        '-i', '--input',
        required=True,
        help='Input oligos/baits FASTA file'
    )
    parser.add_argument(
        '-r', '--reference',
        required=True,
        help='Reference genome/target FASTA file'
    )
    parser.add_argument(
        '-o', '--output',
        required=True,
        help='Output directory for coverage evaluation results'
    )
    
    # Mapping parameters
    parser.add_argument(
        '--mapper',
        choices=['pblat', 'minimap2'],
        default='pblat',
        help='Mapping tool (default: pblat). minimap2 is run with -c and the chosen preset'
    )
    parser.add_argument(
        '--strand',
        choices=['both', 'plus', 'minus'],
        default='both',
        help='Count hits on both strands, or only plus or minus strand hits (default: both)'
    )
    parser.add_argument(
        '--minimap2-preset',
        default=None,
        help='minimap2 -x preset when --mapper minimap2 (default: sr)'
    )
    parser.add_argument(
        '--min-identity',
        type=float,
        default=90.0,
        help='Minimum BLAT percent identity for a hit to count; also passed to pblat (default: 90)'
    )
    parser.add_argument(
        '--identity-tiers',
        type=percent,
        nargs='+',
        default=None,
        metavar='T',
        help='Also report coverage at these minimum percent identities. The mapper is run at '
             'the lowest of them and --min-identity; other statistics still use --min-identity. '
             'Tiers below what the mapper reports are lower bounds (default: none)'
    )
    parser.add_argument(
        '--min-length',
        type=non_negative_int,
        default=100,
        help='Minimum aligned length in bases for a hit to count (default: 100)'
    )
    parser.add_argument(
        '--max-hits',
        type=non_negative_int,
        default=None,
        help='Treat baits with more passing hits than this as unmapped (off-target filter; default: no limit)'
    )
    parser.add_argument(
        '--threads',
        type=positive_int,
        default=1,
        help='Number of threads for mapping (default: 1)'
    )
    
    # Background (off-target) screen
    add_background_arguments(parser)
    
    # Coverage analysis parameters
    parser.add_argument(
        '--targets',
        type=Path,
        default=None,
        metavar='BED',
        help='BED file of target regions (0-based, half-open). Coverage breadth, mean depth and gaps '
             'over the target bases are reported in addition to the whole-reference statistics, '
             'which are unchanged (default: none)'
    )
    parser.add_argument(
        '--groups',
        type=Path,
        default=None,
        metavar='TSV',
        help='Tab-separated file of reference_id and group, for example one group per strain; '
             '# lines are comments and unlisted references are "ungrouped". Pooled coverage '
             'breadth (covered bases over total bases of the group) is reported per group '
             '(default: none)'
    )
    parser.add_argument(
        '--min-coverage',
        type=positive_float,
        default=1.0,
        help='Minimum depth for a base to count as covered; above 0 (default: 1.0)'
    )
    parser.add_argument(
        '--target-coverage',
        type=float,
        default=10.0,
        help='Target coverage depth for analysis (default: 10.0)'
    )
    
    # Gap analysis parameters
    parser.add_argument(
        '--min-gap-size',
        type=positive_int,
        default=100,
        help='Minimum gap size to report (default: 100)'
    )
    parser.add_argument(
        '--gap-extend',
        type=non_negative_int,
        default=0,
        help='Extend the sequence window used for gap features by N bases on each side; '
             'gap coordinates are unchanged (default: 0)'
    )
    
    # Visualization parameters
    parser.add_argument(
        '--plot-format',
        choices=['png', 'pdf', 'svg'],
        default='png',
        help='Output format for plots (default: png)'
    )
    parser.add_argument(
        '--plot-dpi',
        type=positive_int,
        default=300,
        help='Plot resolution in DPI (default: 300)'
    )
    
    # Phase 2 features
    parser.add_argument(
        '--no-html-report',
        dest='enable_html_report',
        action='store_false',
        help='Skip the interactive HTML report'
    )
    parser.add_argument(
        '--no-interactive-plots',
        dest='enable_interactive_plots',
        action='store_false',
        help='Skip interactive plots'
    )
    parser.add_argument(
        '--offline-plots',
        action='store_true',
        help='Do not load plotly.js from a CDN: embed it in the HTML report and write one copy '
             'to interactive_plots/ for the pages there'
    )
    parser.add_argument(
        '--reference-analysis-window',
        type=positive_int,
        default=1000,
        help='Window size for reference sequence analysis (default: 1000)'
    )
    parser.add_argument(
        '--no-benchmarking',
        dest='enable_benchmarking',
        action='store_false',
        help='Skip benchmarking against design targets'
    )
    
    # Output control
    parser.add_argument(
        '--keep-intermediates',
        action='store_true',
        help='Keep the mapper output under <output>/intermediates'
    )
    parser.add_argument(
        '--per-position-coverage',
        action='store_true',
        help='Also write data/coverage_per_position.csv (one row per reference base)'
    )
    parser.add_argument(
        '--temp-dir',
        type=Path,
        default=None,
        help="Parent directory for the run's temporary directory (default: system temp)"
    )
    add_logging_arguments(parser, verbose_aliases=('-l', '--log'))


def main(args):
    """Main function for the 'evaluate' subcommand."""
    ensure_logging(**logging_kwargs(args))
    
    # Validate inputs
    validate_inputs(args)
    if args.minimap2_preset is not None and args.mapper == 'pblat':
        logging.warning("--minimap2-preset has no effect with --mapper pblat")
    if args.minimap2_preset is None:
        args.minimap2_preset = 'sr'
    
    # Target regions and groups are read before mapping, so that a malformed file stops the run early
    reference_sequences = None
    target_mask = None
    groups = None
    if args.targets or args.groups:
        reference_sequences = read_reference(args.reference)
    if args.targets:
        target_mask = read_target_mask(args.targets,
                                       {ref: len(seq) for ref, seq in reference_sequences.items()})
    if args.groups:
        groups = read_groups(args.groups, reference_sequences)
    
    if args.background is not None:
        check_background(args.background)
    
    # Create output directory
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # Create temporary directory for intermediate files
    if args.temp_dir:
        Path(args.temp_dir).mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="baitUtils_evaluate_", dir=args.temp_dir) as temp_dir:
        temp_path = Path(temp_dir)
        
        logging.info("Starting comprehensive oligo set evaluation...")
        
        # Step 1: Perform mapping
        logging.info("Step 1/9: Mapping oligos to reference sequences...")
        psl_file = perform_mapping(args, temp_path)
        
        # Optional background screen, a result separate from the coverage analysis
        background = None
        background_table = None
        if args.background is not None:
            background_table = perform_background_screen(args, temp_path)
            background_table.to_csv(output_dir / "background.tsv", sep="\t", index=False)
            background = background_summary(background_table, args.background_min_identity,
                                            args.background_min_length, args.mapper)
        
        # Step 2: Analyze coverage statistics
        logging.info("Step 2/9: Analyzing coverage statistics...")
        analyzer = CoverageAnalyzer(
            psl_file=psl_file,
            reference_file=args.reference,
            min_coverage=args.min_coverage,
            target_coverage=args.target_coverage,
            min_identity=args.min_identity,
            min_length=args.min_length,
            oligos_file=args.input,
            strand=args.strand,
            max_hits=args.max_hits,
            identity_tiers=args.identity_tiers,
            reference_sequences=reference_sequences,
            target_mask=target_mask,
            groups=groups
        )
        
        coverage_stats = analyzer.analyze()
        hits_file = output_dir / "hits.tsv"
        analyzer.hit_table.to_csv(hits_file, sep="\t", index=False)
        logging.info(f"Per-bait hit table written to {hits_file}")
        analyzer.export_coverage_data(output_dir, per_position=args.per_position_coverage)
        
        # Step 3: Perform gap analysis
        logging.info("Step 3/9: Performing gap analysis...")
        gap_analyzer = GapAnalyzer(
            coverage_data=coverage_stats,
            reference_file=args.reference,
            min_gap_size=args.min_gap_size,
            extend_bp=args.gap_extend,
            coverage_arrays=analyzer.coverage_arrays,
            min_coverage=args.min_coverage,
            reference_sequences=analyzer.sequences()
        )
        
        gap_analysis = gap_analyzer.analyze()
        
        # Step 4: Analyze reference sequences
        logging.info("Step 4/9: Analyzing reference sequences...")
        ref_analyzer = ReferenceAnalyzer(
            reference_file=args.reference,
            coverage_data=coverage_stats,
            window_size=args.reference_analysis_window,
            coverage_arrays=analyzer.coverage_arrays,
            min_coverage=args.min_coverage,
            reference_sequences=analyzer.sequences()
        )
        reference_analysis = ref_analyzer.analyze()

        # Step 5: Calculate quality scores
        logging.info("Step 5/9: Calculating quality scores...")
        quality_scorer = QualityScorer(
            coverage_stats=coverage_stats,
            gap_analysis=gap_analysis,
            reference_analysis=reference_analysis,
            benchmarks={'mean_depth': args.target_coverage}
        )
        quality_score = quality_scorer.calculate_quality_score()

        # Step 6: Generate static figures
        logging.info("Step 6/9: Generating figures...")
        visualizer = CoverageVisualizer(
            coverage_stats=coverage_stats,
            gap_analysis=gap_analysis,
            output_dir=output_dir,
            plot_format=args.plot_format,
            dpi=args.plot_dpi,
            coverage_arrays=analyzer.coverage_arrays,
            quality_scores=quality_score.to_dict(),
        )
        visualizer.generate_all_plots()

        # Optional outputs
        benchmark_results = None
        benchmark_report = None
        # Step 7: Run benchmarking analysis
        if args.enable_benchmarking:
            logging.info("Step 7/9: Running benchmark analysis...")
            benchmark_analyzer = BenchmarkAnalyzer(
                coverage_stats=coverage_stats,
                gap_analysis=gap_analysis,
                reference_analysis=reference_analysis,
                quality_score=quality_score,
                targets={'mean_depth': args.target_coverage}
            )
            benchmark_results = benchmark_analyzer.run_full_benchmark()
            benchmark_report = benchmark_analyzer.generate_benchmark_report(benchmark_results)
        
        # Step 8: Generate interactive plots
        if args.enable_interactive_plots:
            logging.info("Step 8/9: Generating interactive plots...")
            interactive_plotter = InteractivePlotter(
                coverage_stats=coverage_stats,
                gap_analysis=gap_analysis,
                reference_analysis=reference_analysis,
                quality_scores=quality_score.to_dict(),
                output_dir=output_dir,
                coverage_arrays=analyzer.coverage_arrays,
                offline_plots=args.offline_plots,
            )
            interactive_plotter.create_all_interactive_plots()
        
        # Step 9: Generate interactive HTML report
        if args.enable_html_report:
            logging.info("Step 9/9: Generating interactive HTML report...")
            report_generator = InteractiveReportGenerator(
                coverage_stats=coverage_stats,
                gap_analysis=gap_analysis,
                reference_analysis=reference_analysis,
                quality_scores=quality_score.to_dict(),
                output_dir=output_dir,
                offline_plots=args.offline_plots,
                mapper=args.mapper,
                coverage_arrays=analyzer.coverage_arrays,
                background=None if background is None else
                {**background, 'top_baits': top_background_baits(background_table)},
                metadata={
                    'oligos': str(args.input),
                    'reference': str(args.reference),
                    'command': ' '.join(sys.argv),
                    'versions': tool_versions(),
                },
            )
            report_generator.generate_report()
    
        # Final: text reports and evaluation.json
        logging.info("Final step: Generating standard reports...")
        generate_reports(coverage_stats, gap_analysis, output_dir, args, benchmark_results,
                         quality_score=quality_score, reference_analysis=reference_analysis,
                         benchmark_report=benchmark_report, background=background)
        
        # Copy intermediate files if requested
        if args.keep_intermediates:
            intermediates_dir = output_dir / "intermediates"
            intermediates_dir.mkdir(exist_ok=True)
            shutil.copy2(psl_file, intermediates_dir / psl_file.name)
            if args.background is not None:
                for alignments in temp_path.glob("background.*"):
                    shutil.copy2(alignments, intermediates_dir / alignments.name)
            logging.info(f"Intermediate files saved to {intermediates_dir}")
    
    logging.info(f"Coverage evaluation complete! Results saved to {output_dir}")
    
    # Print enhanced summary to stdout
    print_summary(coverage_stats, gap_analysis, quality_score)


def validate_inputs(args) -> None:
    """Validate input files and parameters."""
    # Check input files exist
    if not Path(args.input).exists():
        logging.error(f"Input oligos file not found: {args.input}")
        sys.exit(1)
    
    if not Path(args.reference).exists():
        logging.error(f"Reference file not found: {args.reference}")
        sys.exit(1)
    
    # Check parameter ranges
    if args.min_identity < 0 or args.min_identity > 100:
        logging.error("Minimum identity must be between 0 and 100")
        sys.exit(1)
    
    if args.min_coverage < 0:
        logging.error("Minimum coverage must be >= 0")
        sys.exit(1)
    
    if args.target_coverage < args.min_coverage:
        logging.error("Target coverage must be >= minimum coverage")
        sys.exit(1)
    
    if not check_mapper_available(args.mapper):
        logging.error(f"{args.mapper} not found in PATH. Please install {args.mapper}.")
        sys.exit(1)


def perform_mapping(args, temp_dir: Path) -> Path:
    """Map oligos with the chosen mapper; returns the PSL or PAF path."""
    min_identity = min([args.min_identity, *(args.identity_tiers or [])])
    try:
        psl_file = Path(run_mapper(args.mapper, args.reference, args.input, str(temp_dir), "mapping",
                                   threads=args.threads, min_identity=min_identity,
                                   minimap2_preset=args.minimap2_preset))
    except RuntimeError as e:
        logging.error(str(e))
        sys.exit(1)
    
    if not psl_file.exists():
        logging.error(f"{args.mapper} produced no output")
        sys.exit(1)
    if psl_file.stat().st_size == 0:
        # minimap2 writes nothing when no bait aligns; the mapper itself succeeded.
        logging.warning(f"{args.mapper} reported no alignments; every bait counts as unmapped")
    
    logging.info(f"Mapping completed. Results saved to {psl_file}")
    return psl_file


def perform_background_screen(args, temp_dir: Path):
    """Screen the baits against --background; returns the per-bait table."""
    logging.info("Mapping oligos to the background genome...")
    try:
        return screen_background(args.input, args.background, args.mapper, temp_dir,
                                 threads=args.threads, min_identity=args.background_min_identity,
                                 min_length=args.background_min_length,
                                 minimap2_preset=args.minimap2_preset)
    except RuntimeError as e:
        logging.error(str(e))
        sys.exit(1)


def reference_analysis_record(reference_analysis) -> Optional[Dict]:
    """
    The parts of the reference analysis worth keeping in the JSON output:
    per-reference features and difficulty, the feature-coverage correlations
    with breadth by GC decile, and the challenging windows. The per-window
    feature table is left out because it is large.
    """
    if not reference_analysis:
        return None
    return {key: reference_analysis.get(key) for key in
            ('sequence_features', 'challenging_regions', 'coverage_correlations', 'challenging_windows')}


def generate_reports(coverage_stats: Dict, gap_analysis: Dict, output_dir: Path, args,
                     benchmark_results=None, quality_score=None, reference_analysis=None,
                     benchmark_report: Optional[str] = None,
                     background: Optional[Dict] = None) -> None:
    """Generate text reports and the machine-readable evaluation.json."""
    
    record = {
        'versions': tool_versions(),
        'arguments': arguments_record(args),
        'inputs': {'oligos': str(args.input), 'reference': str(args.reference)},
        'parameters': {
            'min_identity': args.min_identity, 'min_length': args.min_length,
            'min_coverage': args.min_coverage, 'target_coverage': args.target_coverage,
            'min_gap_size': args.min_gap_size,
        },
        'coverage_stats': coverage_stats,
        'gap_analysis': {k: v for k, v in gap_analysis.items() if k not in ('feature_analysis', 'gap_features')},
        'quality_score': quality_score.to_dict() if quality_score is not None else None,
        'benchmarks': benchmark_results,
        'reference_summary': (reference_analysis or {}).get('analysis_summary'),
        'reference_analysis': reference_analysis_record(reference_analysis),
        'background': background,    # None without --background
    }
    write_json(record, output_dir / "evaluation.json")
    
    # Coverage statistics report
    stats_file = output_dir / "coverage_statistics.txt"
    with open(stats_file, 'w') as f:
        f.write("=== OLIGO SET COVERAGE EVALUATION REPORT ===\n\n")
        f.write(f"Input oligos: {args.input}\n")
        f.write(f"Reference: {args.reference}\n")
        f.write(f"Analysis date: {coverage_stats.get('analysis_date', 'Unknown')}\n\n")
        
        f.write("=== OVERALL COVERAGE STATISTICS ===\n")
        f.write(f"Total oligos: {coverage_stats.get('total_oligos', 0):,}\n")
        f.write(f"Mapped oligos: {coverage_stats.get('mapped_oligos', 0):,}\n")
        f.write(f"Mapping efficiency: {coverage_stats.get('mapping_efficiency', 0):.1f}%\n\n")
        
        f.write(f"Reference length: {coverage_stats.get('reference_length', 0):,} bp\n")
        f.write(f"N bases: {coverage_stats.get('n_bases', 0):,} bp\n")
        f.write(f"Covered bases: {coverage_stats.get('covered_bases', 0):,} bp\n")
        f.write(f"Coverage breadth: {coverage_stats.get('coverage_breadth', 0):.1f}%\n")
        f.write(f"Coverage breadth excluding N: {coverage_stats.get('coverage_breadth_non_n', 0):.1f}%\n\n")
        
        f.write(f"Mean coverage depth: {coverage_stats.get('mean_depth', 0):.1f}x\n")
        f.write(f"Median coverage depth: {coverage_stats.get('median_depth', 0):.1f}x\n")
        f.write(f"Coverage std dev: {coverage_stats.get('depth_std', 0):.1f}x\n\n")
        
        f.write("=== COVERAGE DEPTH DISTRIBUTION ===\n")
        depth_dist = coverage_stats.get('depth_distribution', {})
        for threshold, percent in depth_dist.items():
            f.write(f"Bases with >={threshold}x coverage: {percent:.1f}%\n")
        f.write("\n")
        
        tiers = coverage_stats.get('coverage_by_identity')
        if tiers:
            f.write("=== Coverage by minimum identity ===\n")
            f.write("In-silico alignment identity; it does not measure capture efficiency.\n")
            f.write("Tiers below the mapper's sensitivity are lower bounds.\n")
            for row in tiers:
                f.write(f">={row['min_identity']:g}% identity: {row['baits']:,} baits, "
                        f"breadth {row['coverage_breadth']:.1f}%, "
                        f"excluding N {row['coverage_breadth_non_n']:.1f}%, "
                        f"mean depth {row['mean_depth']:.2f}x\n")
            f.write("\n")
        
        targets = coverage_stats.get('targets')
        if targets:
            f.write("=== Target regions ===\n")
            f.write("Over the bases inside the target BED; gap analysis, reference analysis and\n")
            f.write("the quality score are computed over whole references.\n")
            f.write(f"Target bases: {targets['target_bases']:,} bp\n")
            f.write(f"Coverage breadth: {targets['coverage_breadth']:.1f}%\n")
            f.write(f"Coverage breadth excluding N: {targets['coverage_breadth_non_n']:.1f}%\n")
            f.write(f"Mean coverage depth: {targets['mean_depth']:.2f}x\n")
            f.write(f"Uncovered stretches (any length, N excluded): {targets['gap_count']:,} "
                    f"({targets['gap_bases']:,} bp)\n\n")
        
        groups = coverage_stats.get('groups')
        if groups:
            f.write("=== Coverage by reference group ===\n")
            f.write("Pooled breadth is covered bases over total bases of the group.\n")
            for name, row in groups.items():
                f.write(f"{name}: {row['n_references']:,} references, {row['total_bases']:,} bp, "
                        f"breadth {row['coverage_breadth']:.1f}%, "
                        f"excluding N {row['coverage_breadth_non_n']:.1f}%, "
                        f"per reference min {row['min_breadth']:.1f}% / "
                        f"median {row['median_breadth']:.1f}% / max {row['max_breadth']:.1f}%\n")
            f.write("\n")
    
    # Gap analysis report
    gap_file = output_dir / "gap_analysis.txt"
    with open(gap_file, 'w') as f:
        f.write("=== GAP ANALYSIS REPORT ===\n\n")
        
        f.write(f"Total gaps: {gap_analysis.get('total_gaps', 0):,}\n")
        f.write(f"Total gap length: {gap_analysis.get('total_gap_length', 0):,} bp\n")
        f.write(f"Gap percentage (of bases that are not N): {gap_analysis.get('gap_percentage', 0):.1f}%\n\n")
        
        f.write(f"Mean gap size: {gap_analysis.get('mean_gap_size', 0):.1f} bp\n")
        f.write(f"Median gap size: {gap_analysis.get('median_gap_size', 0):.1f} bp\n")
        f.write(f"Largest gap: {gap_analysis.get('max_gap_size', 0):,} bp\n\n")
        
        f.write("=== GAP SIZE DISTRIBUTION ===\n")
        size_dist = gap_analysis.get('size_distribution', {})
        for size_range, count in size_dist.items():
            f.write(f"{size_range}: {count} gaps\n")
        f.write("\n")
        
        f.write("=== LARGEST GAPS ===\n")
        f.write("(1-based, inclusive coordinates as used by samtools and IGV; "
                "evaluation.json and data/gap_regions.bed are 0-based, half-open)\n")
        largest_gaps = gap_analysis.get('largest_gaps', [])
        for i, gap in enumerate(largest_gaps[:10], 1):
            f.write(f"{i}. {gap['chromosome']}:{gap['start'] + 1}-{gap['end']} "
                   f"({gap['length']:,} bp)\n")
    
    # Recommendations report
    rec_file = output_dir / "recommendations.txt"
    with open(rec_file, 'w') as f:
        f.write("=== COVERAGE IMPROVEMENT RECOMMENDATIONS ===\n\n")
        
        # The same recommendations as the HTML report: gap suggestions and quality scorer
        recommendations = generate_recommendations(coverage_stats, gap_analysis, quality_score,
                                                   target_coverage=args.target_coverage)
        
        for i, rec in enumerate(recommendations, 1):
            f.write(f"{i}. {rec}\n\n")
    
    # Benchmarking report (text rendered by the analyzer that ran the benchmark)
    if benchmark_results is not None:
        if benchmark_report is None:
            benchmark_report = BenchmarkAnalyzer(
                coverage_stats, gap_analysis, reference_analysis, quality_score,
                targets={'mean_depth': args.target_coverage}).generate_benchmark_report(benchmark_results)
        benchmark_file = output_dir / "benchmark_analysis.txt"
        with open(benchmark_file, 'w') as f:
            f.write(benchmark_report)
    
    logging.info("Reports generated successfully")


def generate_recommendations(coverage_stats: Dict, gap_analysis: Dict,
                             quality_score=None,
                             target_coverage: Optional[float] = None) -> List[str]:
    """
    Recommendations for recommendations.txt: the gap analysis suggestions
    followed by the quality scorer's recommendations, the same lists the
    HTML report shows. The quality score is computed here when the caller
    has none, with target_coverage (if given) as the depth target.
    """
    if quality_score is None:
        benchmarks = None if target_coverage is None else {'mean_depth': target_coverage}
        quality_score = QualityScorer(coverage_stats, gap_analysis,
                                      benchmarks=benchmarks).calculate_quality_score()
    recommendations: List[str] = []
    for text in list(gap_analysis.get('suggestions', [])) + list(quality_score.recommendations):
        if text not in recommendations:
            recommendations.append(text)
    if not recommendations:
        recommendations.append("Coverage quality appears good. No major issues identified.")
    return recommendations


def print_summary(coverage_stats: Dict, gap_analysis: Dict, quality_score=None) -> None:
    """Print a brief summary to stdout."""
    print("\n" + "="*60)
    print("COVERAGE EVALUATION SUMMARY")
    print("="*60)
    
    print(f"Coverage Breadth:     {coverage_stats.get('coverage_breadth', 0):6.1f}%")
    print(f"Mean Coverage Depth:  {coverage_stats.get('mean_depth', 0):6.1f}x")
    print(f"Total Gaps:           {gap_analysis.get('total_gaps', 0):6,}")
    print(f"Largest Gap:          {gap_analysis.get('max_gap_size', 0):6,} bp")
    print(f"Mapping Efficiency:   {coverage_stats.get('mapping_efficiency', 0):6.1f}%")
    
    if quality_score is not None:
        print(f"Overall Quality:      {quality_score.overall_score:6.2f} (0-1)")
        print(f"Quality Category:     {quality_score.category.value:>6s}")
    
    print("="*60)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description='Comprehensive oligo set coverage evaluation'
    )
    add_arguments(parser)
    args = parser.parse_args()
    main(args)