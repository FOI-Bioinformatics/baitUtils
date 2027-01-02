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
marginal-gain selection. 0.8.0 adds the `tile` command, target regions, a
background screen, reference groups, identity tiers and duplicate reporting;
`check` and `fill` no longer count N bases as uncovered. 0.9.0 replaces the
window depth tests in `compare` by a block permutation test and takes the
depth target of the quality score from `--target-coverage`. 0.10.0 refuses
abbreviated options, renames the `map` configuration key for `--min-identity`
to `pblat_min_identity` and reports identities in steps of 0.1 as BLAT does.

## Installation

Requirements: Python 3.12 or later. External tools are needed for parts of
the workflow:

- pblat or minimap2 for `map`, `evaluate` and `compare` (`--mapper`)
- ViennaRNA (optional) for the hairpin and dimer energies in `stats`

```bash
conda create -n baitutils -c conda-forge -c bioconda python=3.12 pblat minimap2 viennarna
conda activate baitutils

# from a release: the wheel is attached to each GitHub release
pip install https://github.com/FOI-Bioinformatics/baitUtils/releases/download/v0.10.0/baitutils-0.10.0-py3-none-any.whl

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
| `tile`     | Cut sequences into candidate baits                           |                 |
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
  names to option destinations (`--min-identity` is `min_identity`, except
  for `map`, where it is pblat's seed identity and the key is
  `pblat_min_identity`), with a
  `common` block whose keys apply to every command that has them; values on
  the command line override it. Values are checked like command-line values
  (type, allowed choices, `true`/`false` for switches, a list for `--sets`),
  and an invalid value stops the run with a usage error. Options cannot be
  abbreviated; `--conf` for `--config`, for example, is refused.

```json
{
  "common": {"threads": 4, "log_level": "WARNING"},
  "evaluate": {"min_identity": 95.0, "target_coverage": 10, "strand": "both"},
  "compare": {"multiple_comparison_correction": "holm"}
}
```

Keys in the `common` section are not applied to the options of `check` and
`fill` that have no effect (`temp_dir`, `max_passes`, `stall_rounds`,
`max_oligos_per_pass`), so a `common` `temp_dir` reaches `evaluate` and
`compare` without a deprecation warning.

### stats

```bash
baitUtils stats -i baits.fasta -o stats/ --filter \
  --min-gc 40 --max-gc 60 --min-tm 60 --max-tm 80 --min-dimer-dg -15
```

Writes `sequence_statistics.tsv` (one row per bait), `summary.txt` and, with
`--filter`, `filtered_sequences.fasta` containing the baits that pass. They are
also written when no bait passes (`filtered_sequences.fasta` is then empty)
or when the input is empty. All baits stay in the table with a `kept` column.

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

#### Duplicate baits

The column `duplicate_of` in `sequence_statistics.tsv` holds, for a bait whose
sequence or reverse complement (case ignored; IUPAC ambiguity codes are
complemented) occurs earlier in the input, the ID of the first such bait, and
is empty otherwise. `summary.txt` reports the count as
`Duplicate baits (identical or reverse complement): N`. With
`--remove-duplicates`, among the copies of one sequence the first copy that
passes the other filters is kept and the other copies are marked `kept` =
False, so a soft-masked first copy rejected by `--max-mask` does not remove
an uppercase copy later in the input. `duplicate_of` still names the first
copy in input order. `--filter` (`-f`) is still needed to write
`filtered_sequences.fasta`. Only exact matches are detected, not
near-duplicates. `plot` does not treat `duplicate_of` as a numeric column.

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
scale as pblat's `-minIdentity`, in steps of 0.1 (`--min-identity`,
`--min-score` and `--min-match` are passed to pblat and warned about under
minimap2). `--min-match-count` additionally requires a number of matching
bases per hit (default 0, no limit).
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

### tile

```bash
baitUtils tile -i uncovered.fasta -o candidates.fasta --length 120 --step 60
```

Cuts every record of a FASTA file (plain or `.gz`) into candidate baits of
`--length` bases (default 120) starting at 0, `--step` (default 60), twice the
step and so on; when these do not reach the end of the record, one more tile
ending at the end is added. Records shorter than `--length` are skipped, as are
tiles containing N unless `--allow-n`. IDs are `<record>_<start>_<end>`,
0-based half-open and relative to the input record, and the sequence case is
kept. `tile` applies no sequence filters and does not check where a tile maps;
use `stats` and `map` for that.

### check

```bash
baitUtils check --alignments mapping/run-mapping.psl --reference reference.fasta \
  --min-coverage 1 --min-identity 95 --min-length 100 \
  --longest-uncovered-out uncovered.tsv --coverage-out coverage.tsv \
  --uncovered-fasta uncovered.fasta --n-split-fasta uncovered_split.fasta
```

Converts PSL or PAF hits (aligned blocks; the files may be gzipped, `.gz`) to
intervals, computes depth with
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
sequence, optionally extended by `--extend-region`. `--n-split-fasta` writes
the regions split at N runs into pieces of at least `--min-oligo-length`, with
or without `--uncovered-fasta`. `check` stops with exit status 1 if an output
path equals an input path or another output path. Depth in `check` and `fill`
is held in memory; with a 50 Mb reference (10 contigs) and 300k alignments,
peak memory was about 1.1 GB.
`--temp-dir` has no effect since 0.7.0 (a warning is printed) and will be
removed in 1.0.

#### N bases

Since 0.8.0, `check` and `fill` treat N and the other non-ACGT (ambiguity)
codes of the reference as `evaluate` does: they are neither covered nor
uncovered. N runs split uncovered regions, the log reports the number of N
and other ambiguity bases separately, and uncovered percentages are of the
assessed bases.
`fill` can therefore stop with `complete` on a reference that contains N runs.
Regions written by `--uncovered-fasta` contain N only when `--extend-region`
reaches into an N run. The `--coverage-out` depth table still covers every
reference position. No option restores the 0.7.0 behaviour.

#### Target regions

`--targets regions.bed` (on `check`, `fill`, `evaluate` and `compare`) reads a
BED file of target regions: 0-based, half-open, with `track`, `browser` and `#`
lines skipped. Intervals are clipped to the reference and merged; rows naming
references that are not in the FASTA are ignored with one warning. A row with
fewer than three fields, a non-integer coordinate, a negative start or a start
greater than its end is an input error, and so is a BED that gives no target
base on any reference (for example `1` in the BED and `chr1` in the FASTA);
these stop the command before mapping.

```bash
baitUtils check --alignments mapping/run-mapping.psl --reference reference.fasta \
  --targets regions.bed --longest-uncovered-out uncovered.tsv
```

In `check` and `fill`, only target bases that are not N are assessed: they
alone are reported as uncovered and counted in the gain of `fill`.
`--extend-region` can extend exported sequence beyond a target, and
`--coverage-out` is not restricted to targets.

In `evaluate`, the target figures are added next to the whole-reference
statistics: `coverage_stats.targets` in `evaluation.json` (`target_bases`,
`coverage_breadth`, `coverage_breadth_non_n`, `mean_depth`, `gap_count`,
`gap_bases`), and a section in `coverage_statistics.txt` and the HTML report.
`gap_count` and `gap_bases` are uncovered stretches of non-N target sequence of
any length (`--min-gap-size` does not apply). Gap analysis, reference analysis
and the quality score are still computed over whole references. In `compare`,
each set has `coverage_stats.targets` in `comparison.json`, a
`Target_Breadth_%` column in `comparison_matrix.csv` and a target breadth
column in the comparison table of the HTML report. Reference group figures
(`--groups`) are computed over whole references, also with `--targets`.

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
  coverage_evaluation_report.html  report
  plots/                           static figures (--plot-format, --plot-dpi)
  interactive_plots/               plotly figures
  intermediates/mapping.psl        mapper output, with --keep-intermediates
                                   (mapping.paf under minimap2)
```

The report and the pages in `interactive_plots/` load plotly.js from a CDN.
With `--offline-plots` the report embeds it, and the pages load one
`plotly.min.js` written next to them (keep it with the pages when copying).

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
overridden in code; weight overrides are normalised to sum to 1 and unknown
keys are rejected. The depth target is `--target-coverage` (default 10). The
targets used are recorded as `quality_score.targets` in `evaluation.json`;
these are design targets of the score, not the BED target regions of
`--targets` (`coverage_stats.targets`).

Target regions (`--targets`) are described under [check](#check).

#### Coverage at several identity levels

```bash
baitUtils evaluate -i baits.fasta -r reference.fasta -o evaluation/ \
  --min-identity 90 --identity-tiers 80 90 95
```

`--identity-tiers` reports the number of baits, breadth (over all and over
non-N bases) and mean depth when only hits at or above each identity are
counted: `coverage_stats.coverage_by_identity` in `evaluation.json`, a section
in `coverage_statistics.txt` and a table in the HTML report. The strand and
length filters apply as elsewhere. Baits excluded by `--max-hits`, whose hits
are counted at `--min-identity`, are left out of every tier. The mapper is run
at the lowest tier when that is below `--min-identity`; all other statistics still
filter at `--min-identity`, but with pblat the set of reported alignments may
then differ slightly from a run without tiers. A tier below what the mapper
is able to report (for example 80 % with the minimap2 `sr` preset) gives a
lower bound. The values describe in-silico alignments and do not measure
capture efficiency.

#### Background screen

```bash
baitUtils evaluate -i baits.fasta -r target.fasta -o evaluation/ \
  --background host.fasta --mapper minimap2
baitUtils map -i baits.fasta -r target.fasta -o mapping/ --prefix run \
  --background host.fasta --mapper minimap2 --exclude-offtarget
```

`--background` aligns the baits to a second genome that should not be
captured and should not contain the target sequences. A bait has a background
hit when an alignment has at least `--background-min-identity` percent
identity (default 80) over at least `--background-min-length` bases (default
60).

- `map` writes `<prefix>-background.tsv` (per bait: hit count, best identity
  and best target) and `<prefix>-offtarget-ids.txt`. With
  `--exclude-offtarget`, baits with a hit are treated as unmapped in the ID
  lists and FASTA output; `<prefix>-hits.tsv` and the filtered alignment file
  are not changed.
- `evaluate` writes `background.tsv`, a `background` block in
  `evaluation.json` (`baits_with_hits`, `fraction_with_hits`, `min_identity`,
  `min_length`, `mapper`; null without `--background`) and a report table of
  the 20 baits with the highest background identity. Coverage and the quality
  score are not changed.

A background hit is an in-silico alignment, not evidence of off-target
capture, and a bait without one can still capture background DNA. pblat needs
much memory for large backgrounds; prefer `--mapper minimap2` for them. With
minimap2, hit counts are lower bounds, since it reports a limited number of
secondary alignments and can miss divergent ones. The screen uses pblat's
default `-minScore` and `-minMatch`; the `--min-score` and `--min-match`
options of `map` do not apply to it.

#### Reference groups

```bash
baitUtils evaluate -i baits.fasta -r panel.fasta -o evaluation/ --groups groups.tsv
```

`--groups` (on `evaluate` and `compare`) reads tab-separated lines of
`reference_id` and group, for example one group per strain; `#` lines are
comments. Unlisted references are placed in `ungrouped`, and unknown IDs are
ignored with one warning. A line without a tab, an empty ID or group, or one
reference in two groups is an input error. Pooled breadth is the covered bases
of a group divided by its total bases, N included; it is weighted by length,
so a short reference with low coverage has little effect on it. `evaluate`
adds `coverage_stats.groups` to `evaluation.json` and a table to the text and
HTML reports, with the non-N breadth and the minimum, median and maximum
breadth of the group's references. `compare` adds
`sets[i].coverage_stats.groups` and a table of pooled breadth per group and
set. Group figures are computed over whole references, also when `--targets`
is given.

### compare

```bash
baitUtils compare -r reference.fasta -o comparison/ \
  --sets "Design1:baits1.fasta" "Design2:baits2.fasta" \
  --significance-level 0.05 --multiple-comparison-correction fdr
```

Evaluates each set as `evaluate` does (with the same `--min-gap-size`,
`--gap-extend`, `--reference-analysis-window`, `--max-hits`, `--targets`,
`--groups` and `--temp-dir` options) and writes `comparison.json`,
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

- Window depth (two sets), on mean depth per 1000 bp window: a block
  sign-flip permutation test on the differences paired by window (both sets
  cover the same windows), with a block bootstrap 95 % interval of the mean
  difference (first set minus second), reported with 10 blocks or more.
  Blocks are `--block-windows`
  consecutive windows (default 10) and `--seed` (default 0) sets the random
  generator. The Kolmogorov-Smirnov D and the variance ratio are given as
  descriptive values only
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

The block test treats blocks as independent; windows within a block are not.
Correlation that reaches beyond a block makes p and the interval optimistic.
Blocks follow the references in name order and may span reference
boundaries. With one block (10 windows or fewer at the default, for a single
sequence 10 kb or less) the test is not applicable, and with fewer than 6
blocks p cannot reach 0.05; the report shows the smallest attainable p. With
fewer than 10 blocks the interval is not reported (`ci_low` and `ci_high` are
null; for identical sets they are 0), since the block bootstrap interval is
too narrow with few blocks; at the default this needs more than 90 kb for a
single sequence. For references below
about 50 kb, consider a smaller `--block-windows`; shorter blocks make the
independence assumption weaker. In `comparison.json` the result is
`statistics.window_depth`.

## Workflow

```bash
baitUtils stats    -i baits.fasta -o stats/ --filter --min-gc 35 --max-gc 65
baitUtils evaluate -i stats/filtered_sequences.fasta -r target.fasta -o eval/
baitUtils map      -i stats/filtered_sequences.fasta -r target.fasta -o map/ --prefix base
baitUtils check    --alignments map/base-mapping.psl --reference target.fasta \
                   --uncovered-fasta unc.fa --extend-region 60
baitUtils tile     -i unc.fa -o candidates.fa
cat stats/filtered_sequences.fasta candidates.fa > pool.fa
baitUtils map      -i pool.fa -r target.fasta -o map/ --prefix pool
baitUtils fill     --alignments map/pool-mapping.psl --reference target.fasta \
                   --forced-oligos map/base-mapped-sequence-ids.txt \
                   --baits pool.fa --output design.txt
baitUtils compare  -r target.fasta -o cmp/ \
                   --sets "v1:stats/filtered_sequences.fasta" "v2:design.fasta"
```

`fill` is run on the alignments of the base set and the candidates together,
with the mapped base baits forced, so that a candidate earns gain only where
the base set leaves the reference uncovered. Run on the candidate alignments
alone, `fill` would treat every base outside the gaps as uncovered and also
select candidates in the flanks that `--extend-region` adds. `design.txt` and
`design.fasta` then list the whole design, forced baits included; base baits
without a mapped hit are not in `base-mapped-sequence-ids.txt` and therefore
not in the design. `map --exclude-offtarget` changes the ID lists and FASTA
output but not the alignment file; to keep baits with background hits out of
`fill`, map `<prefix>-mapped-sequences.fa` of that run again and give its
alignments to `fill`. `fill` writes every forced bait, also one without
alignments, so run the `--prefix base` mapping with `--background` and
`--exclude-offtarget` as well; `base-mapped-sequence-ids.txt` then leaves out
base baits with background hits.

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
