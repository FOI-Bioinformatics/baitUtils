# baitUtils

[![CI](https://github.com/FOI-Bioinformatics/baitUtils/workflows/CI/badge.svg)](https://github.com/FOI-Bioinformatics/baitUtils/actions)
[![Python 3.12+](https://img.shields.io/badge/python-3.12+-blue.svg)](https://www.python.org/downloads/)
[![MIT License](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)
[![codecov](https://codecov.io/gh/FOI-Bioinformatics/baitUtils/branch/main/graph/badge.svg)](https://codecov.io/gh/FOI-Bioinformatics/baitUtils)

Command-line tools for designing and evaluating oligonucleotide baits for
in-solution hybridization capture. baitUtils computes sequence properties of
bait sets, maps baits to a reference, quantifies coverage and gaps, selects
additional baits to close gaps, and compares alternative designs.

See [CHANGELOG.md](CHANGELOG.md) for the changes in each release. 0.6.0
renamed the options to kebab-case (the old spellings still work), moved the
quality score to a 0-1 scale, redesigned the HTML reports and requires
Python 3.12. 0.7.0 computes coverage in `check` and `fill` with numpy, so
bedtools is no longer needed, and replaces the selection in `fill` by a
marginal-gain selection.

## Installation

Requirements: Python 3.12 or later. External tools are needed for parts of
the workflow:

- pblat or minimap2 for `map`, `evaluate` and `compare` (`--mapper`)
- ViennaRNA (optional) for the hairpin and dimer energies in `stats`

```bash
conda create -n baitutils -c conda-forge -c bioconda python=3.12 pblat minimap2 viennarna
conda activate baitutils

# from a release: the wheel is attached to each GitHub release
pip install https://github.com/FOI-Bioinformatics/baitUtils/releases/download/v0.7.0/baitutils-0.7.0-py3-none-any.whl

# or from a clone
git clone https://github.com/FOI-Bioinformatics/baitUtils.git
pip install -e ./baitUtils
```

baitUtils is not on PyPI yet. Python dependencies (installed by pip): numpy,
pandas, matplotlib, seaborn, scikit-learn, biopython (1.80 or later), plotly
and scipy.

## Commands

| Command    | Purpose                                                      | Needs           |
|------------|--------------------------------------------------------------|-----------------|
| `stats`    | Per-bait sequence statistics and filtering                   | ViennaRNA (opt) |
| `plot`     | Plots from a statistics table                                |                 |
| `map`      | Map baits to a reference; per-bait hit table                 | pblat/minimap2  |
| `check`    | Coverage and uncovered regions from a PSL or PAF file        |                 |
| `fill`     | Marginal-gain selection of baits to close gaps               |                 |
| `evaluate` | Mapping, coverage, gaps, quality score and HTML report       | pblat/minimap2  |
| `compare`  | Evaluate several bait sets and test differences between them | pblat/minimap2  |

`baitUtils <command> --help` lists all options. Options are spelled in
kebab-case; the spellings used before 0.6 (`--min_coverage`, `--minIdentity`,
`-q` for the reference of `map`, `--psl`) still work but are not shown in the
help. Every command accepts `-v/--verbose`, `--quiet` and `--log-level`.
Two options sit in front of the command name (`--config` may also follow it):

- `--log-level {DEBUG,INFO,WARNING,ERROR,CRITICAL}` sets the logging level
  for any command (a per-command `--verbose` or `--quiet` wins).
- `--config file.json` supplies option defaults. The file maps command
  names to option destinations (`--min-identity` is `min_identity`), with a
  `common` block whose keys apply to every command that has them; values on
  the command line override it. Values are checked like command-line values
  (type, allowed choices, `true`/`false` for switches, a list for `--sets`),
  and an invalid value stops the run with a usage error. Write `--config`
  in full; abbreviations such as `--conf` are refused.

```json
{
  "common": {"threads": 4, "log_level": "WARNING"},
  "evaluate": {"min_identity": 95.0, "target_coverage": 10, "strand": "both"},
  "compare": {"multiple_comparison_correction": "holm"}
}
```

A `temp_dir` in the config `common` section makes `check` and `fill` print the
deprecation warning; set it under the `evaluate` and `compare` sections
instead.

### stats

```bash
baitUtils stats -i baits.fasta -o stats/ --filter \
  --min-gc 40 --max-gc 60 --min-tm 60 --max-tm 80 --min-dimer-dg -15
```

Writes `sequence_statistics.tsv` (one row per bait), `summary.txt` and, with
`--filter`, `filtered_sequences.fasta` containing the baits that pass. All
baits stay in the table with a `kept` column.

Columns: `length`, `gc_content`, `melting_temperature` (nearest-neighbour Tm;
salt and strand concentrations from `--na`, `--dnac1`, `--dnac2`; `NA` for a
bait with N or another ambiguity code), `hairpin_dg` and `self_dimer_dg`
(kcal/mol at `--hyb-temp`, default 65 C, `NA` without ViennaRNA), `entropy`
(over A, C, G and T, at most 2 bits), `complexity_2mer`, `complexity_3mer`,
`self_alignment_score`, `dinucleotide_bias`, `n_count`, `masked_count`,
`masked_percentage`, `homopolymer_runs`, `max_homopolymer_length` (runs of N
are not homopolymers).

Filters: `--length` with `--complete`, `--no-ns`, `--min-gc/--max-gc`,
`--min-tm/--max-tm`, `--max-mask`, `--min-hairpin-dg`, `--min-dimer-dg`. Free
energies are negative; a filter rejects baits whose value is below the given
threshold. A bait whose Tm or free energy cannot be computed (an empty or
all-N record) fails a filter on that value. The two energy filters need
ViennaRNA; without it they are an error rather than ignored. `--threads` sets the number of processes (default: all CPUs but
one); `--sample N` analyses only the first N sequences.

### plot

```bash
baitUtils plot -i stats/sequence_statistics.tsv -o plots/ \
  --columns gc_content melting_temperature hairpin_dg \
  --plot-type histogram boxplot scatterplot --color kept
```

Plot types: histogram, boxplot, violinplot, densityplot, boxenplot, swarmplot,
scatterplot, jointplot, heatmap, pairplot, pca. Output format with `--format`.

### map

```bash
baitUtils map -i baits.fasta -r reference.fasta -o mapping/ --prefix run \
  --threads 4 --min-identity 90 --filter-identity 95 --min-length 100 --max-hits 1
```

Runs the mapper (`-i` baits, `-r` reference) and writes, under `-o` with the
`--prefix`:

- `run-mapping.psl` (pblat) or `run-mapping.paf` (minimap2) and `run-mapping_filtered.*`
- `run-hits.tsv`: per bait, number of hits and targets, best and second-best
  identity, best locus and strand
- `run-mapped-sequence-ids.txt`, `run-unmapped-sequence-ids.txt`
- FASTA of mapped and/or unmapped baits (`--fasta-output`); with
  `--orient-to-reference`, baits whose best hit is on the minus strand are
  written reverse-complemented so that all baits are in reference orientation

Identity follows BLAT's calculation, so `--filter-identity` is on the same
scale as pblat's `-minIdentity` (`--min-identity`, `--min-score` and
`--min-match` are passed to pblat and warned about under minimap2).
`--min-match-count` additionally requires a number of matching bases per hit
(default 0, no limit).
`--max-hits` treats baits with more passing hits as unmapped, which removes
multi-mapping baits.

`--mapper minimap2` runs minimap2 with base-level alignment (`-c`, so
cigars and edit distances are available), secondary hits kept, and the
preset from `--minimap2-preset` (default `sr`). PAF input is converted to
the same hit representation as PSL, so all downstream numbers are
comparable between the two mappers apart from differences in the
alignments themselves.

In our tests pblat occasionally returned one hit fewer when run with several
threads on a very small input, and once terminated with a signal. `map`,
`evaluate` and `compare` retry once with a single thread after a signal;
for small inputs `--threads 1` is the safer choice.

### check

```bash
baitUtils check --alignments mapping/run-mapping.psl --reference reference.fasta \
  --min-coverage 1 --min-identity 95 --min-length 100 \
  --longest-uncovered-out uncovered.tsv --coverage-out coverage.tsv \
  --uncovered-fasta uncovered.fasta --n-split-fasta uncovered_split.fasta
```

Converts PSL or PAF hits (aligned blocks) to intervals, computes depth with
numpy (`baitUtils/coverage_engine.py`, the same engine as `evaluate`) and
reports runs below `--min-coverage` (default 1). Hits count when their BLAT
identity is at least `--min-identity` (default 90) and their aligned length
at least `--min-length` (default 100), the same defaults as `evaluate`. `--strand plus` or `--strand minus`
restricts the hits to one target strand (also in `fill`, `evaluate` and
`compare`; the default counts both). Reference sizes come from the FASTA, so
regions after the last mapped bait are included; hits on references that are
not in the FASTA are skipped with a warning, and blocks are clipped to the
reference end. No hit left after the filters, or none on a reference in the
FASTA (usually a reference name mismatch), stops the run with exit status 1.
`--forced-oligos` restricts the check to a list of bait IDs; IDs without a
passing hit are named in a warning. `--longest-uncovered-out` lists the uncovered
stretches, limited to those of at least `--uncovered-length-cutoff` bases
(default 0, all). `--uncovered-fasta` exports the uncovered
sequence, optionally extended by `--extend-region`; with `--n-split-fasta`
the regions are also written split at N runs into pieces of at least
`--min-oligo-length`. Depth in `check` and `fill` is held in memory; with a 50 Mb reference (10 contigs) and 300k alignments, peak memory was about 1.1 GB.
`--temp-dir` has no effect since 0.7.0 (a warning is printed) and will be
removed in 1.0.

### fill

```bash
baitUtils fill --alignments mapping/run-mapping.psl --reference reference.fasta \
  --output selected.txt --min-coverage 1 --min-contribution 5 \
  --baits baits.fasta --max-baits 5000
```

Selection works on baits. Choosing a bait adds depth on every locus it maps
to. The gain of a bait is the number of uncovered depth units (positions
times missing depth up to `--min-coverage`) it closes; a bait whose own loci
overlap is not credited twice. A lazy greedy search picks the bait with the
largest gain, breaking ties by the distance of the GC fraction of its first
locus from 0.5 and then by bait ID. Selection stops when no bait closes at
least `--min-contribution` units (default 5), when everything is covered, or
when `--max-baits` baits have been selected (forced baits not counted).
Baits in `--forced-oligos` are always included; those without a hit that
passes the filters are kept in the output with a warning.
`--spacing-distance` (default 0, no constraint) skips baits whose start lies
closer than the given distance to a selected bait on the same reference; a
skipped bait is not reconsidered, so a non-zero value can leave coverable
bases open.

For `--output selected.txt` the outputs are:

- `selected.txt`: selected bait IDs, sorted
- `selected_mappings.tsv`: every locus of every selected bait
- `selected_selection.tsv`: `rank`, `oligo_id`, `gain`, `forced`, in
  selection order (forced baits first)
- `selected.fasta`: the selected sequences, written with `--baits FASTA`

fill stops with exit status 1, before it writes anything, if `--baits` does
not exist or if an output path equals an input path or another output path.
The same optional coverage and uncovered-region outputs as `check` are also
available. `--max-passes`, `--stall-rounds`, `--max-oligos-per-pass` and
`--temp-dir` have no effect since 0.7.0 (a warning is printed) and will be
removed in 1.0.

### evaluate

```bash
baitUtils evaluate -i baits.fasta -r reference.fasta -o evaluation/ \
  --min-identity 95 --min-coverage 1 --target-coverage 10 --min-gap-size 100 \
  --max-hits 1 --threads 4 --plot-format pdf --offline-plots
```

Output:

```
evaluation/
  evaluation.json                  all results, machine readable, with the
                                   versions of baitUtils, Python, libraries and
                                   external tools, and the full argument set
  coverage_statistics.txt          breadth, depth, mapping efficiency
  hits.tsv                         per-bait hit table as written by map
  data/coverage.bedgraph           run-length depth; data/gap_regions.bed
                                   the runs of non-N bases below --min-coverage
                                   (--per-position-coverage adds a CSV with
                                   one row per base)
  gap_analysis.txt                 gap summary and largest gaps (1-based
                                   coordinates; the JSON and BED are 0-based)
  recommendations.txt
  benchmark_analysis.txt           observed metrics against design targets
  coverage_evaluation_report.html  report (plotly.js from CDN unless --offline-plots)
  plots/                           static figures (--plot-format, --plot-dpi)
  interactive_plots/               plotly figures
  intermediates/mapping.psl        mapper output, with --keep-intermediates
                                   (mapping.paf under minimap2)
```

The report has a table of contents, numbered figures and tables, summary
tiles, a per-reference table (length, GC, N, breadth over all bases and
over non-N bases, depth, gaps, hits per strand, difficulty), the coverage
profile and the cumulative depth curve embedded, and a footer with the tool
versions and the command line. Static figures (`--plot-format png|pdf|svg`):
`coverage_profile` (depth along each reference with gaps shaded),
`coverage_overview` (covered, uncovered and N bases per reference, and the
cumulative depth curve against `--min-coverage` and `--target-coverage`),
`depth_distribution`, `gap_analysis`, `per_reference_coverage`,
`coverage_heatmap` (a coverage map by relative position) and
`quality_score`. Interactive figures: `coverage_dashboard.html` (coverage
profile), `detailed_gap_analysis.html`, `quality_assessment.html` and
`reference_analysis.html`. All figures share one colour system
(`baitUtils/design.py`); see `docs/report_design_audit_2026-10.md`.

`evaluation.json` also holds a `reference_analysis` block with the
per-reference features, the challenging regions and windows, and the
feature-coverage correlations described below.

`--max-hits` treats baits with more passing hits as unmapped, as in `map`;
`--temp-dir` chooses where the mapper output is written. The reference
analysis and the quality score are always computed; `--no-html-report`,
`--no-interactive-plots` and `--no-benchmarking` skip only those outputs.

Mapping efficiency counts baits in the input FASTA. Gap coordinates come from
the per-base coverage arrays. Hits are counted per strand (`strand_counts`,
and `plus_hits` and `minus_hits` per reference). Breadth is reported both
over the whole reference and over the bases that are not N
(`coverage_breadth_non_n`), since N runs cannot be covered.

N bases are treated as unassessable throughout: a gap is an uncovered
stretch of real sequence (a run of N is not a gap and splits one), gap
percentage is over non-N bases, and GC, entropy, homopolymer and repeat
content are computed over A, C, G and T and are undefined (`null` in the
JSON, a dash in the report) where there are none. Gap repeat content is the
share of duplicated 12-mers within the gap.

Reference analysis computes sequence features per reference and per window
(`--reference-analysis-window`, default 1000 bp): GC, N content, entropy,
homopolymer content and repetitive content (fraction of duplicated
12-mers). Each window also carries its observed breadth and mean depth over
its non-N bases, and the report gives Spearman correlations between features
and coverage across windows with p-values, breadth by GC decile, and the
windows with low breadth and an extreme feature. Windows of N only take part
in none of these. All of this is linear in reference length.

The quality score is a weighted sum of five component scores in 0 to 1:
breadth over non-N bases (30 %), depth adequacy and uniformity (20 %, uniformity as 1 - Gini
against a target of 0.8), gaps (20 %), mapping efficiency (15 %) and
reference difficulty (15 %, the breadth relative to the breadth expected for
the reference's difficulty, so a hard reference gets credit for the same
breadth). With no base covered, uniformity is undefined and the benchmark
reports it as not applicable. Categories are Excellent (0.85 or more), Good
(0.70), Fair (0.50) and Poor. Weights and targets are documented in `QualityScorer` and can be
overridden in code; weight overrides are normalised to sum to 1.

### compare

```bash
baitUtils compare -r reference.fasta -o comparison/ \
  --sets "Design1:baits1.fasta" "Design2:baits2.fasta" \
  --significance-level 0.05 --multiple-comparison-correction fdr
```

Evaluates each set as `evaluate` does (with the same `--min-gap-size`,
`--gap-extend`, `--reference-analysis-window`, `--max-hits` and `--temp-dir`
options) and writes `comparison.json`,
`comparison_matrix.csv`, `pairwise_comparisons.csv`,
`gap_overlap_analysis.txt`, `comparative_analysis_report.html` and plots:
`comparative_plots/` holds `coverage_distributions`,
`gap_analysis_comparison`, `performance_heatmap` (raw values shaded within
each column) and `statistical_comparison`;
`interactive_comparative_plots/` holds `comparison_dashboard.html` (coverage
profiles with one line per set) and `metric_comparison.html` (every metric as
a fraction of the best set). Each set keeps one colour in every figure and
table. `--plot-format` and `--plot-dpi` work as in `evaluate`. In
`comparison.json`, `reference_analysis` holds the per-reference sequence
features and difficulty (the same for every set), and each set's
`reference_coverage` holds its own feature-coverage correlations and
challenging windows. The compare
report always loads plotly.js from a CDN; it has no `--offline-plots`.
Sets are ranked by a composite score in 0 to 1: quality score (40 %),
coverage breadth over non-N bases (25 %), mapping efficiency (20 %) and a
gap term, the share of the reference not in gaps (15 %).

Statistical tests are computed on observed data:

- Coverage distributions (two sets), on mean depth per 1000 bp window: a
  Wilcoxon signed-rank test paired by window (both sets cover the same
  windows) for a difference in depth, and Kolmogorov-Smirnov and Levene for
  the shape and spread of the window depths (these treat windows as
  independent)
- Per-reference metrics (breadth, mean depth, gap count): Wilcoxon
  signed-rank for two sets, Friedman for more, each reference being one
  paired observation
- Best-hit identity per mapped bait (two sets; baits that `--max-hits`
  excludes do not count): Mann-Whitney U
- Gap sizes (two sets): Mann-Whitney U

P-values are adjusted within each family of tests with
`--multiple-comparison-correction` (bonferroni, holm, fdr). Tests without a
valid input, for example a single reference sequence, are reported as not
applicable rather than with a p-value. `--no-statistical-analysis` skips
this section.

## Workflow

```bash
baitUtils stats    -i baits.fasta -o stats/ --filter --min-gc 35 --max-gc 65
baitUtils evaluate -i stats/filtered_sequences.fasta -r target.fasta -o eval/
baitUtils map      -i candidates.fasta -r target.fasta -o map/ --prefix cand
baitUtils fill     --alignments map/cand-mapping.psl --reference target.fasta --output add.txt
baitUtils compare  -r target.fasta -o cmp/ --sets "v1:baits.fasta" "v2:baits_v2.fasta"
```

## Testing

```bash
python -m pytest tests/
```

The suite includes end-to-end runs of every command on a small dataset with
hand-derived expected values; pblat and minimap2 are replaced by scripts on
PATH. Tests that need pblat, minimap2 or ViennaRNA are skipped when the tools
are absent and run in CI in a conda job. The comparison of the coverage
engine with `bedtools genomecov` runs only when the bedtools binary is on
PATH. CI runs Python 3.12 and 3.13 on
Ubuntu and macOS.

## Citation

Sjodin, A. (2024). baitUtils: tools for oligo bait design, evaluation and
comparison. https://github.com/FOI-Bioinformatics/baitUtils

## License

MIT, see [LICENSE](LICENSE). Contributions are welcome; see
[CONTRIBUTING.md](CONTRIBUTING.md).
