# Changelog

## 0.10.0 (2027-01-02)

Phases 4 and 5 of `docs/code_audit_2026-11.md` (finding numbers below refer
to that report and to `docs/code_audit_2026-10.md`) and other housekeeping.
Regression tests are in `tests/test_audit2_phase4.py`,
`tests/test_audit2_phase5.py` and `tests/test_report_details.py`.

### Changed

- In a configuration file, the key of `map --min-identity` (pblat's seed
  identity) is `pblat_min_identity`. A `min_identity` key, the identity
  filter of the other commands, no longer reaches `map`: in the `common`
  section it applies to the other commands only (it made `map` fail above the
  `--filter-identity` value), and in the `map` section it is warned about as
  unused. The command-line spellings are unchanged (N-2).
- Options after the command name can no longer be abbreviated; write them in
  full. For example, `--min-cov` for `--min-coverage` is refused, and
  `map --filter 95`, ambiguous before, is reported as unrecognised; write
  `--filter-identity` (N-40).
- Percent identity is computed from BLAT's mismatches per thousand truncated
  to an integer, as BLAT does (`pslCalcMilliBad`). Identities are multiples of
  0.1 and can be up to 0.1 higher than in 0.9.0, so a hit just below a
  threshold before (for example 89.92 at 90) can now pass it (N-4).
- `versions.bedtools` is removed from `evaluation.json` and
  `comparison.json`; no command runs bedtools.
- The `gap_analysis` blocks of `evaluation.json` and `comparison.json` no
  longer have the `reference_correlations` key, which was always empty. The
  unused code behind it is removed (F-23).
- `coverage_correlations.applicable` is false, with a `reason`, when no
  correlation can be computed (coverage or every feature constant across
  windows); it was true with every rho undefined. The GC decile table is
  still shown (F-51).
- `plot` uses the colours of `baitUtils/design.py`; the correlation heatmap
  has a fixed range of -1 to 1.
- A `temp_dir`, `max_passes`, `stall_rounds` or `max_oligos_per_pass` key in
  the `common` section of a configuration file is no longer applied to the
  `check` and `fill` options that have no effect, so it prints no deprecation
  warning. A command section still sets them.
- Python API: `GapAnalyzer.analyze()` takes no argument.
  `ForcedOligoHandler.without_hits` is replaced by `without_mappings`, which
  takes the coverage mappings. `SelectionResult` has the new field
  `forced_missing`, and `select_baits` no longer logs a warning about forced
  IDs without a mapping. `PSLParser.parse_psl_file` is an instance method and
  `last_hit_table` an instance attribute (F-41). `PSLHit.milli_bad` returns
  an integer. `SequenceProcessor.export_uncovered_fasta` accepts None as
  `output_path`. `cli_utils.add_argument` takes `deprecated=True` for options
  without effect.

### Fixed

- `check` stops with exit status 1, before it reads or writes anything, if an
  output path equals an input path or another output path, as `fill` does; it
  overwrote the file. Both commands also recognise an existing output that is
  the same file under another name (a hard link, or a different case on a
  case-insensitive file system).
- `map`: a `--filter-identity` below `--min-identity` is reported as an input
  error that names the two options.
- `check` and `fill`: `--n-split-fasta` writes its file also without
  `--uncovered-fasta` (N-18).
- `check` and `fill` read gzipped PSL and PAF alignment files (`.psl.gz`,
  `.paf.gz`) (N-3).
- `check` also names, in its warning about forced baits without a passing
  hit, forced IDs whose hits are all on references absent from the FASTA; if
  that holds for every forced ID, the error now says that no forced oligo
  matched.
- `fill`: the memory used to evaluate a bait whose own loci overlap no longer
  grows with the distance between its loci. The selection is unchanged.
- `evaluate` and `compare` skip hits on references that are absent from the
  reference FASTA, with a warning; they were counted in the mapped baits and
  strand counts (N-20).
- `stats` writes its table, `summary.txt` and, with `--filter`,
  `filtered_sequences.fasta` also when no sequence passes or the input is
  empty, so a file from an earlier run is not left in place (N-9).
  `self_alignment_score` ignores case (soft masking) (N-10).
- `plot` reads `sequence_id` as text, so numeric IDs are not plotted as a
  statistic (N-13).
- A failure to load ViennaRNA's DNA parameters is a warning and the energies
  are not computed, instead of a crash on import (F-53).
- NaN and infinity inside arrays are written as `null` in JSON (N-37).
- Reports and figures: base-pair labels are rounded before the unit is chosen.
  Missing values read "n/a" in figures and base-pair labels and are shown as
  an en dash in report tables, also for results reloaded from
  `evaluation.json` (N-61). Gaps with equal truncated labels are separate bars
  in "Largest gaps", which are now spaced (N-53, N-55); the Gaps tile reads
  "bp in gaps" (N-54); the static depth histogram has an overflow bar (N-56);
  "Depth per reference" notes when only the 25 longest references are shown
  (N-57); reference and set names are escaped in Plotly text (N-58); the
  cumulative depth curve is faster to compute (N-59).
- `evaluate --offline-plots` also covers `interactive_plots/*.html`: the pages
  load one `plotly.min.js` written next to them (N-60).

## 0.9.0 (2026-12-31)

### Added

- `compare --block-windows` (default 10): number of consecutive 1000 bp
  windows per block of the window depth permutation test.
- `compare --seed` (default 0): random seed of that test and of its bootstrap
  interval. `comparison.json` records both options under `parameters`, as
  `block_windows` and `seed`.
- `quality_score.targets` in `evaluation.json` and `comparison.json`: the
  design targets the quality score used (for example `mean_depth` and
  `coverage_breadth`). It is unrelated to `coverage_stats.targets`, which
  holds the statistics over the BED target regions of `--targets`.

### Changed

- `compare` tests the difference in window depth between two sets with a
  block sign-flip permutation test on the paired window differences, with a
  block bootstrap interval of the mean difference. The interval is reported
  with 10 blocks or more only, since it is too narrow with few blocks; at the
  default this needs more than 90 kb for a single sequence. Below that
  `ci_low` and `ci_high` are null (0 for identical sets). The window-level
  Wilcoxon,
  Kolmogorov-Smirnov and Levene tests are removed, since neighbouring windows
  are not independent observations. The Kolmogorov-Smirnov D and the variance
  ratio are kept as descriptive values without p-values.
- In `comparison.json`, `statistics.coverage_distribution` is replaced by
  `statistics.window_depth`, which has different fields. Parsers of the old
  key need updating.
- Python API: `DifferentialAnalyzer.compare_coverage_distributions` and
  `CoverageDistributionComparison` are removed, replaced by
  `compare_window_depth` and `PairedWindowComparison`.
- Blocks are treated as independent; windows within a block are not.
  Correlation that reaches beyond a block makes p and the interval
  optimistic. With one block (10 windows or fewer at the default, for a
  single sequence 10 kb or less) the test is reported as not applicable, and
  with fewer than 6 blocks p cannot reach 0.05. The report shows the smallest
  attainable p. For references below about 50 kb, consider a smaller
  `--block-windows`; shorter blocks make the independence assumption weaker.
- The depth target of the quality score is `--target-coverage` (default 10)
  instead of a fixed 20x. Default runs with mean depth below 20x therefore
  get a higher score than with 0.8.0, and `depth_ratio` in
  `quality_score.benchmarks` changes. Scores from 0.8.0 and 0.9.0 are not
  directly comparable.
- The mean depth recommendation is given when the depth component is below
  0.7 and mean depth is below the depth target (it was a fixed 10x).
- The ratios in `quality_score.benchmarks` are capped at 1.0. `gap_ratio` is
  1.0 when the gap percentage is at or below its target.
- `QualityScorer` raises `ValueError` for unknown keys in the weight or
  target overrides instead of accepting them.

## 0.8.0 (2026-12-29)

### Added

- `tile` command: cuts FASTA sequences into candidate baits of `--length`
  bases (default 120) every `--step` bases (default 60), with one extra tile
  at the sequence end when needed. Shorter records are skipped, as are tiles
  with N unless `--allow-n`. IDs are `<record>_<start>_<end>`.
- `--targets BED` on `evaluate`, `compare`, `check` and `fill`. `evaluate`
  and `compare` report coverage over the target bases in addition to the
  whole-reference statistics; gap analysis, reference analysis, group
  figures and the quality score are unchanged. `check` and `fill` assess
  target bases only. A BED that gives no target base on any reference (for
  example `1` versus `chr1` naming) or has a negative start is an input
  error. In `compare`, the matrix and the HTML comparison table gain a
  target breadth column.
- `--background FASTA` on `map` and `evaluate`, with
  `--background-min-identity` (default 80) and `--background-min-length`
  (default 60): in-silico hits of each bait in a second genome. `map` also has
  `--exclude-offtarget`, which treats baits with a hit as unmapped. A hit is
  not evidence of off-target capture, and with minimap2 the counts are lower
  bounds. `evaluation.json` always has a `background` key, null without
  `--background`.
- `--groups TSV` on `evaluate` and `compare`: coverage breadth pooled per
  group of reference sequences, for example per strain, over whole
  references also with `--targets`.
- `evaluate --identity-tiers`: coverage at several minimum percent identities.
  The values describe in-silico alignments, not capture efficiency, and tiers
  below the mapper's sensitivity are lower bounds.
- `stats` writes a `duplicate_of` column (identical or reverse complement,
  case ignored, IUPAC codes complemented) and the number of duplicates in
  `summary.txt`. With `--remove-duplicates`, among the copies of one
  sequence the first copy that passes the other filters is kept and the
  other copies are marked as not kept. Since the columns of
  `sequence_statistics.tsv` are sorted by name, the columns after
  `duplicate_of` move one position to the right; parsers that read columns
  by position need updating.

### Changed

- `check` and `fill` no longer count N bases as uncovered. N and the other
  non-ACGT codes of the reference are neither covered nor uncovered, as in
  `evaluate`. N runs split uncovered regions, `fill` can stop with `complete`
  on references with N runs, the log reports N and other ambiguity bases
  separately and percentages are of the assessed bases. `--uncovered-fasta` regions contain N
  only through `--extend-region`. No option restores the 0.7.0 behaviour.

## 0.7.0 (2026-12-24)

### Changed (coverage engine and fill selection)

The work specified in `docs/superpowers/specs/2026-12-23-baitutils-audit.md`
(findings S1-S8) and planned in
`docs/superpowers/plans/2026-12-23-1-coverage-engine-and-fill.md`.

- `fill` selects baits by marginal gain. A bait is the unit; choosing it adds
  depth on every locus it maps to. The gain is the number of uncovered depth
  units it closes (overlapping loci of the same bait are not counted twice).
  A lazy greedy search picks the largest gain, breaking ties by
  |GC - 0.5| of the first locus (GC over A, C, G and T) and then by bait ID.
  Selection stops when no bait closes at least `--min-contribution` units,
  when everything is covered, or at `--max-baits`.
- The default of `--spacing-distance` changed from 30 to 0. With marginal
  gain, overlap between baits is already limited, and a non-zero spacing
  discards baits permanently and can leave coverable bases open.
- `<output>_mappings.tsv` from `fill` now lists every locus of every
  selected bait (it listed only the chosen loci before).
- `check` and `fill` compute depth with the numpy coverage engine
  (`baitUtils/coverage_engine.py`) instead of bedtools; `evaluate` and
  `compare` use the same engine. This also resolves N-17, N-19, N-20 (for
  `check` and `fill`), N-21, N-22 and N-23 of `docs/code_audit_2026-11.md`.
- `compare` reads the reference FASTA once per run instead of once per set.
- Depth in `check` and `fill` is held in memory; with a 50 Mb reference (10 contigs) and 300k alignments, peak memory was about 1.1 GB.
- Rows in the `check` and `fill` output files, and records in the uncovered
  FASTA, are in reference FASTA order; 0.6.0 used the lexicographic order
  from bedtools (ref1, ref10, ref2, ...).
- Hits on references that are absent from the reference FASTA are skipped
  with a warning (`check` failed with a bedtools error). Blocks are clipped
  to the reference end.
- `check` and `fill` exit with status 1 when no alignment is left after the
  filters, or when no alignment lies on a reference in the FASTA (usually a
  reference name mismatch).
- `fill` exits with status 1 if an output path equals an input path or
  another output path, or if `--baits` does not exist, before it writes
  anything. `--max-baits` must be a positive integer.
- Forced baits are kept in the `fill` output as before (N-15); the warning
  about forced baits that add no coverage also covers those whose hits all
  lie on references absent from the FASTA.

### Added

- `fill --max-baits` limits the number of selected baits (forced baits not
  counted).
- `fill --baits FASTA` writes the selected sequences to `<output>.fasta`.
- `fill` writes `<output>_selection.tsv` with `rank`, `oligo_id`, `gain` and
  `forced`.

### Removed

- The pybedtools dependency. `check` and `fill` no longer need bedtools or
  pybedtools; the module `baitUtils/bedtools_support.py` is deleted.
- The setup extras `[bedtools]` and `[all]`.
- Python API: `PSLParser`, `GenomeFileHandler`, `MappingBuilder`,
  `CoverageCalculator`, `CoverageAnalysisOrchestrator`, `CoverageChecker`,
  `merge_uncovered_intervals`, `SequenceLoader` and
  `ForcedOligoHandler.filter_bed_for_forced_oligos` (in `coverage_analysis`),
  `CoverageEvaluationProcessor` (in `coverage_evaluation`, replaced by
  `run_check`), `GapFillingProcessor` (in `gap_filling`, replaced by
  `run_fill`), and `CoveragePatternAnalyzer`, `OligoScorer`,
  `SpacingConstraintChecker`, `GreedySelector` and `MultiPassSelector` (in
  `gap_filling_algorithm`, replaced by `select_baits`). `OligoMapping` now
  lives in `coverage_engine` and is re-exported from `gap_filling_algorithm`.
  The reference loader `mapping_utils.read_reference_fasta` is
  `coverage_engine.read_reference`, with the same checks.

### Deprecated

- `fill --max-passes`, `--stall-rounds`, `--max-oligos-per-pass` and
  `--temp-dir`, and `check --temp-dir` (also in their pre-0.6 spellings),
  have no effect. Each prints one warning and will be removed in 1.0. The
  stall rule of the phase 1 fix below (N-14) therefore no longer applies.

### Changed (second audit, phase 3: compare statistics)

Phase 3 of `docs/code_audit_2026-11.md`. These change reported p-values,
effect sizes and the ranking, so `compare` results are not directly
comparable with 0.6.0. Regression tests are in `tests/test_audit2_phase3.py`.

- The window-depth location test is a Wilcoxon signed-rank test paired by
  window, since both sets cover the same windows; the unpaired Mann-Whitney
  test missed a consistent per-window difference (B = A + 1x everywhere:
  p 0.7 unpaired, 8e-6 paired). Windows are paired by reference name.
  Kolmogorov-Smirnov and Levene remain, described as treating windows as
  independent. In `comparison.json`, `coverage_distribution.mann_whitney_test`
  is replaced by `wilcoxon_test` (N-42).
- Both Wilcoxon tests report the matched-pairs rank-biserial correlation as
  effect size (-1 to 1, defined when every difference is the same), and
  their `n` counts the pairs that differ, which are the ones the test uses.
- The bait-identity test leaves out baits that `--max-hits` turned into
  unmapped baits; with nothing mapped it is not applicable instead of
  highly significant (N-41).
- A Mann-Whitney test whose values are all tied is not applicable instead of
  applicable with a null p-value (N-45). Half-integer U statistics are
  printed in full.
- `comparison.json` keeps the sequence-only reference analysis at the top
  and each set's coverage correlations and challenging windows under
  `sets[i].reference_coverage`; they came from the first set only and
  changed with the order of `--sets` (N-43).
- The ranking's gap term is the share of the reference not in gaps, and
  the breadth term uses breadth over non-N bases; counting gaps gave a set
  that covers nothing almost the full gap weight (N-44).
- `Uniformity_Diff` in `pairwise_comparisons.csv` is the difference in
  uniformity (1 - Gini), positive when the first set is more uniform; it
  was the Gini difference (N-46).
- The recommendations name the ranking winner first and the best quality
  score separately when another set has it (N-47).
- Distinct gap regions merge overlapping gaps across sets (N-48).
- The effect-size panel shows only signed effects (rank-biserial
  correlations) (N-49).
- An empty or blank set name in `--sets` is an error (N-50).

### Changed (second audit, phase 2: N bases and evaluate semantics)

Phase 2 of `docs/code_audit_2026-11.md`. One rule now holds everywhere:
statistics are computed over A, C, G and T, and are undefined (NaN, `null`
in JSON, `NA` in the `stats` table, a dash in the report) where there are
none. These changes alter numbers for references with N runs, so results
are not directly comparable with 0.6.0 for such references. Regression
tests are in `tests/test_audit2_phase2.py`.

- Windows and references of N only have no GC, entropy, homopolymer or
  repeat content, and window breadth and depth are computed over non-N
  bases. N windows no longer create GC-coverage correlations, a "0-10 %"
  GC decile, or "extreme GC" and "low complexity" flags (N-28).
- Gap features (GC, entropy, homopolymers, low complexity) are computed
  over A, C, G and T, so a gap over an N run is neither GC-extreme nor
  low-complexity and gets only the N-content suggestion (N-29). An empty
  gap slice returns the full set of features, which a negative
  `--gap-extend` used to crash on (N-33).
- A gap is an uncovered stretch of real sequence: N runs are not gaps and
  split them, gap percentage is over non-N bases, and the per-reference
  gap counts and `data/gap_regions.bed` follow the same rule. The quality
  score and the breadth benchmark use breadth over non-N bases, and an
  all-N contig no longer counts as "extreme GC" (N-30). A 20 kb reference
  with a 5 kb N run and every other base covered now scores 0.91
  (Excellent) instead of 0.73.
- Gap repeat content is the share of duplicated 12-mers within the gap;
  6-mers measured gap length (70 % on a random 5 kb gap) and triggered a
  masking suggestion for every long gap (N-31).
- With no base covered, the Gini coefficient and CV are undefined instead
  of 1.0 and infinity, so uniformity is "not applicable" and the
  "CV=inf" recommendation is gone (N-27).
- `--min-coverage` must be above 0 in `evaluate`, `compare`, `check` and
  `fill`; 0 counted every base as covered (N-26).
- One set of half-open gap size classes, starting at `--min-gap-size`, is
  used for the size distribution and the size-stratified analysis; the
  latter's keys are now the same ranges instead of Small/Medium/Large/Very
  Large (N-34).
- `gap_analysis.txt` prints gaps as 1-based inclusive coordinates
  (`chrA:1081-1380`), the samtools and IGV convention; the JSON and BED
  files stay 0-based half-open (N-35).
- `stats`: Tm is `NA` for a bait with N or another ambiguity code (Biopython
  dropped them and reported the Tm of the joined flanks) (N-11); runs of N
  are not homopolymers (N-12); entropy is over A, C, G and T, at most 2
  bits (F-52).

### Fixed (second audit, phase 1)

Phase 1 of `docs/code_audit_2026-11.md` (finding numbers below refer to
that report): hangs, crashes and silent failures on realistic input. Each
fix has a regression test in `tests/test_audit2_phase1.py`.

- `evaluate` no longer hangs on references with thousands of gaps: the
  interactive coverage profile sets all gap rectangles in one layout update
  instead of one `add_vrect` call per gap, which was quadratic (2,800 gaps:
  about an hour per figure, now under a second) (N-51).
- A `$` in a reference name no longer crashes `evaluate`: the figure style
  turns off matplotlib's mathtext, and one failing figure is logged without
  stopping the others, the report or `evaluation.json` (N-52).
- The psLayout header that pblat writes is read as header: the "Skipped 1
  malformed line" warning on every pblat file is gone and the filtered PSL
  keeps all five header lines (N-1).
- `evaluate --mapper minimap2` treats an empty PAF (no bait aligned) as no
  hits instead of a mapper failure, as with pblat (N-32).
- `fill` no longer stops while coverage is still improving (N-14); in 0.7.0
  the stall rule is replaced by marginal-gain selection, see Deprecated.
  Forced baits are always written to the output, and forced IDs without a
  passing hit are named in a warning, also by `check` (N-15).
  `--min-contribution 0` no longer fails with "math domain error" (N-16).
- Reference FASTA files are read by one function for every command:
  duplicate sequence ids are an error (they were merged and one record was
  lost), and empty records are skipped with a warning (they crashed
  `evaluate` and `check`) (N-24, N-25). Input errors of this kind are
  reported as one line and exit status 1, without a traceback.
- `stats`: a bait whose Tm or free energy cannot be computed fails a filter
  on that value (N-6); `--min-hairpin-dg` and `--min-dimer-dg` without
  ViennaRNA are an error instead of being ignored (N-7).
- `plot` skips columns without values (the energy columns without
  ViennaRNA), draws a histogram's density curve only where it is defined,
  and reports a PCA that cannot run as a failure instead of "success"
  (N-8).
- Configuration files: values are checked like command-line values (type,
  choices, booleans for switches, lists for multi-value options), and a
  missing file, invalid JSON or a section that is not an object is a usage
  error instead of a traceback (N-38). An abbreviated `--config` such as
  `--conf` is refused; it used to be accepted and the file ignored (N-39).

### Documentation

- README: installation from the release wheel or a clone (baitUtils is not
  on PyPI), the dependency list without `tqdm`, the current option spellings
  in the workflow example, and the options that were missing
  (`map --min-match-count`, `check`/`fill --uncovered-length-cutoff`,
  `fill --max-oligos-per-pass`, `evaluate --keep-intermediates`,
  `--plot-dpi`, `compare --plot-format`).
- CLAUDE.md: setup with `pip install -e ".[dev]"`, the lint checks CI
  enforces, the release process, the test fixtures, and the rules for
  figures and reports; the class names and module descriptions match the
  code.
- CONTRIBUTING.md: setup, linting, architecture and test structure match
  the repository; references to an issue template, GitHub Discussions and a
  coverage threshold that do not exist are removed.
- The two audit reports in `docs/` state that their findings were released
  in 0.6.0.

## 0.6.0 (2026-11-01)

### Changed (requirements)

- Python 3.12 or later is required; 3.10 and 3.11 are no longer tested or
  supported (`requires-python`, classifiers and the CI matrix).

### Changed (reports and figures)

The report and figure redesign in `docs/report_design_audit_2026-10.md`
(D-numbers refer to that report).

- One design system (`baitUtils/design.py`) for every figure and both
  reports: a fixed-order categorical palette that passes the colour-vision
  checks, one sequential blue ramp for magnitudes, status colours reserved
  for the quality category and shown with their label, one reserved red for
  gaps, shared fonts, number formats, axis styling and a Plotly template
  (D-10 to D-13).
- Chart forms follow the data: the donut and the radar charts are gone
  (D-1, D-2); the compare matrix shows raw values shaded within each column
  (D-3); p-values are lollipops against alpha, effect sizes are signed bars,
  and tests on fewer than five references carry a caveat (D-4); the depth
  thresholds are the user's `--min-coverage` and `--target-coverage` (D-5);
  count axes have integer ticks and histograms round bin widths (D-6);
  empty panels say why they are empty (D-7); one colour scale per figure
  (D-8).
- New figures: `plots/coverage_profile` (depth along the references with
  gaps shaded), `plots/quality_score`, and a coverage map in
  `plots/coverage_heatmap`. `coverage_dashboard.html` and
  `comparison_dashboard.html` are coverage profiles;
  `metric_comparison.html` replaces `performance_radar.html` (D-9).
- The evaluate report has a per-reference results table (length, GC, N,
  breadth, breadth over non-N bases, depth, gaps, hits per strand,
  difficulty) (D-9).
- Both reports share one stylesheet and script, with a table of contents,
  numbered sections, numbered figures and tables with captions, summary
  tiles, a metadata line and a footer with tool versions and the command
  line; `templates/comparative_report.css` and `.js` are removed (D-14 to
  D-18).
- Plot ids are prefixed `fig-` so that they cannot collide with section
  ids, which displaced three figures above their headings (D-19); legends
  sit above the subplot titles and are omitted for single series (D-20).
- `CoverageVisualizer`, `InteractivePlotter` and `InteractiveReportGenerator`
  take `coverage_arrays`; the visualizer takes `quality_scores`; both report
  generators take `metadata` (inputs, command, versions).

### Code audit remediation

The remediation plan in `docs/code_audit_2026-10.md` (finding numbers below
refer to that report).

### Changed (performance and tests)

- Per-reference strand counts are gathered in one pass over the hits
  instead of one pass per reference (F-29).
- `evaluate` and `compare` read the reference FASTA once:
  `CoverageAnalyzer.sequences()` hands the loaded sequences to `GapAnalyzer`
  and `ReferenceAnalyzer` (both accept `reference_sequences`), and the gap
  analysis upper-cases only the gap slices it characterises instead of a
  copy of the whole reference (F-30).
- `plot --plot-type pca` drops rows with missing values (with a warning)
  instead of aborting (F-39).
- Test fixtures: the fake pblat and minimap2 only emit hits for the baits
  in the query FASTA, and the dataset has a second bait set
  (`baits_subset`), so `compare` is tested with sets that differ and the
  statistical tests, the Friedman path and the report's p-values are
  exercised end to end. The gap filling algorithm, the fake minimap2 `map`
  run and the plot command's PCA and SVG paths have tests.

### Changed (quality score and packaging)

- The uniformity half of the depth component is `1 - Gini` relative to the
  `depth_uniformity` target (0.8), as documented; the coefficient of
  variation is used only when no Gini coefficient is available (F-19).
- The reference difficulty component is the breadth relative to the breadth
  expected for the reference's difficulty (the breadth target, reduced by up
  to half for the hardest references), so the same breadth scores higher on
  a harder reference, as the docstring always said; without a reference
  analysis the reference counts as easy instead of scoring a fixed 0.7
  (F-20, F-45).
- Weight overrides are normalised to sum to 1, so the overall score stays
  in 0-1 (F-21).
- `recommendations.txt` lists the gap analysis suggestions and the quality
  scorer's recommendations, the same lists as the HTML report, instead of a
  third set of thresholds (F-43); `benchmark_analysis.txt` carries the
  overall score header (F-44); the benchmark reports uniformity as not
  applicable instead of a fabricated 0.5 when no Gini coefficient exists
  (F-47).
- The evaluate report's methodology section is generated from the analysis
  parameters, the mapper used and the scorer's constants (F-40).
- Packaging moved to `pyproject.toml` (`setup.py` is a shim); `tqdm` is no
  longer a dependency; `requirements.txt` matches the project dependencies
  and `pybedtools` is the `bedtools` extra; matplotlib >= 3.6 and
  seaborn >= 0.12 are required, and the category plots pass `hue` so that
  seaborn 0.14 keeps working; Python 3.13 is tested and declared (F-37,
  F-38, F-69).
- CI uses current action versions, tests Python 3.13 and installs bedtools
  on Ubuntu so that the `check` and `fill` end-to-end tests run (F-70).

### Changed (command line)

- Every option is spelled in kebab-case. The previous spellings still work
  as hidden aliases, so existing scripts keep running, but the help text,
  the documentation and the configuration-file keys use the new names:
  - `stats`: `--no-ns`, `--min-gc`, `--max-gc`, `--min-tm`, `--max-tm`,
    `--max-mask`, `--threads` (was `-p/--processes`; `-p` remains),
    `-o/--output` (was `--outdir`; the configuration key stays `outdir`).
    Configuration keys: `no_ns`, `min_gc`, `max_gc`, `min_tm`, `max_tm`,
    `max_mask`, `threads`.
  - `plot`: `--plot-type`, `-o/--output`.
  - `map`: `-r/--reference` (was `-q/--query`), `--threads` (was `-X`),
    `--min-match`, `--min-score`, `--min-identity`, `--filter-identity`,
    `--min-match-count` (were camelCase), `-o/--output`. Configuration keys
    are the snake_case forms (`min_identity`, `filter_identity`, ...).
  - `check` and `fill`: `--alignments` (`--psl` remains an alias),
    `--forced-oligos`, `--min-coverage`, `--min-length`, `--min-identity`
    (was `--min_similarity`), `--uncovered-length-cutoff`, `--coverage-out`,
    `--longest-uncovered-out`, `--uncovered-fasta`, `--n-split-fasta`,
    `--extend-region`, `--min-oligo-length`, `--temp-dir`; `fill` also
    `--spacing-distance`, `--min-contribution`, `--max-passes`,
    `--max-oligos-per-pass`, `--stall-rounds`. Configuration key for the
    alignment file: `alignments` (was `psl`); for identity: `min_identity`.
  - Every command accepts `-v/--verbose`, `--quiet` and `--log-level`
    (`-l/--log` remain aliases of `--verbose` where they existed), so
    `common.log_level` in a configuration file applies everywhere (F-9).
- Defaults aligned across commands (F-33): `check --min-coverage` is 1
  (was 10); `check` and `fill --min-identity` are 90 (was 95), the values
  `evaluate` and `map` use. `check --longest-uncovered-out` no longer
  defaults to a file in the working directory (F-64).
- `--config` is parsed with argparse, so `--config=file.json` works, the
  option may follow the command, and a missing file name is a usage error
  (F-8). Sections that are not commands and `common` keys that no command
  has are reported; a `common` key is applied silently to the commands
  that have it (F-9).
- Numeric options are validated by the parser (`--threads` at least 1,
  `--min-length` not negative, `--min-gap-size`, `--plot-dpi` and the
  analysis window at least 1).

### Added

- `evaluate` and `compare`: `--max-hits` (off-target filter as in `map`),
  `--temp-dir`; `compare`: `--min-gap-size`, `--gap-extend` and
  `--reference-analysis-window`, which were fixed at the `evaluate`
  defaults. `evaluate` writes the per-bait hit table (`hits.tsv`), a
  run-length `data/coverage.bedgraph` and `data/gap_regions.bed`, and with
  `--per-position-coverage` the per-base CSV; the report's data links point
  to these files (F-17).
- `map` warns when a pblat-only option (`--min-identity`, `--min-score`,
  `--min-match`) is given with `--mapper minimap2`, and when
  `--minimap2-preset` is given with pblat (also in `evaluate` and
  `compare`); the `--filter-identity >= --min-identity` check applies to
  pblat only (F-26). The filtered alignment file keeps the mapper's format
  (`-mapping_filtered.paf` for minimap2), and `--keep-intermediates` keeps
  the mapper output under its own name (F-25).
- `fill` warns that `--min-coverage` above 1 cannot be reached by stacking
  baits because of the spacing rule (F-31).
- `evaluate` always computes the reference analysis and the quality score;
  `--no-html-report`, `--no-interactive-plots` and `--no-benchmarking` skip
  only those outputs (F-18).
- `pytest.ini` is read (its section header was the setup.cfg form) and
  CLAUDE.md and CONTRIBUTING.md describe the pytest suite (F-34, F-35,
  F-36).

### Fixed

- `evaluate` and `compare` no longer crash on a single extreme-GC reference
  (division by zero in the reference difficulty score, F-1) or when no hit
  passes the identity, length and strand filters (coverage heatmap, F-2).
- `stats` no longer segfaults on an empty FASTA record when ViennaRNA is
  installed; empty sequences get `NA` energies (F-3).
- `compare` treated the 0-1 quality score as 0-10: the ranking now combines
  terms that are all in 0-1 (quality 40 %, breadth 25 %, mapping efficiency
  20 %, gap term 15 %), so the composite score is itself in 0-1; the HTML
  report prints the score on its own scale instead of "x/10" and the radar
  plot no longer divides it by 10 (F-4).
- The evaluate HTML report takes the quality category from the scorer
  (Excellent >= 0.85, Good >= 0.70, Fair >= 0.50) instead of its own
  0.8/0.6/0.4 thresholds, so report and `evaluation.json` agree (F-10).
- `evaluation.json` now contains `reference_summary` (it was always null
  because of a key mismatch) and a `reference_analysis` block with the
  per-reference features, challenging regions, the feature-coverage
  Spearman correlations with breadth by GC decile, and the challenging
  windows; `comparison.json` carries the same block for the shared
  reference. The evaluate HTML report gains the correlation, GC-decile and
  challenging-window tables (F-5).
- The gap analysis result includes `gap_features`, so the gap-feature panels
  of `detailed_gap_analysis.html` are populated; the reference feature
  heatmap of the HTML report reads `shannon_entropy` and scales each row to
  0-1 (F-22).
- The fabricated "Quality Trends" panel and the always-empty "Theoretical
  vs Actual" panel of `quality_assessment.html` are replaced by the overall
  score against the category thresholds (F-7).
- `compare --plot-format` and `--plot-dpi` are kept: the report embeds the
  plots generated by the command instead of regenerating them with default
  settings; SVG is embedded with its own media type and PDF is linked (F-6).
- Statistical test interpretations are written from the adjusted p-value,
  so text, stars and colour agree; star labels and the legend follow
  `--significance-level` (F-12, F-13).
- The paired per-reference gap-count test counts the gaps of the gap
  analysis (at or above `--min-gap-size`), the same definition as
  `total_gaps` and the gap-size test (F-14).
- Gap overlap between sets uses half-open intervals, so gaps that only touch
  are not reported as overlapping (F-15); links to the interactive plots in
  the comparative report point to their directory (F-16).
- Set names, reference ids and test text are HTML-escaped in both reports
  (F-11).
- Infinite values are written as `null` in the JSON outputs instead of the
  non-standard `Infinity` token (F-28).
- `stats` exits with status 1 when the input file is missing (F-27).
- `check --uncovered_fasta` and `fill --uncovered_fasta` write the uncovered
  FASTA without `--n_split_fasta`; the N-split file is optional (F-24).
- The comparative report's methodology section is generated from the
  scorer's weights and thresholds and names the tests that are run; its
  grade colours apply to the Excellent/Good/Fair/Poor categories (F-40).

### Added

- `docs/code_audit_2026-10.md`: code audit with gap and switch analysis.
- `tests/test_phase1_regressions.py`.

## 0.5.1 (2026-09-25)

### Added

- Coverage breadth over assessable (non-N) bases is reported alongside the
  breadth over the whole reference (`coverage_breadth_non_n`, `n_bases`,
  `assessable_bases`, overall and per reference) and in
  `coverage_statistics.txt`.
- `CoverageAnalyzer.export_coverage_data` writes a run-length
  `coverage.bedgraph` in addition to the per-position CSV and gap BED.

### Changed

- The per-position export is built with numpy instead of one dictionary
  per base.
- Reports, plots and console output use ASCII only (no emoji, ">=" instead
  of the symbol, "C" for degrees), which also removes matplotlib font
  warnings.

## 0.5.0 (2026-09-25)

### Added

- `--strand {both,plus,minus}` on `evaluate`, `compare`, `check` and `fill`
  restricts hits to one target strand; coverage statistics report hit
  counts per strand overall and per reference.
- `map --orient-to-reference` writes mapped baits in reference orientation
  by reverse-complementing baits whose best hit is on the minus strand.
- `--config file.json` in front of the command name supplies option
  defaults per command with a `common` block; command-line values win.
- `--log-level` in front of the command name; one logging format for all
  commands (`baitUtils.logging_utils`). `check` and `fill` accept
  `--log-level` (the old `--log_level` spelling still works).
- `evaluation.json` and `comparison.json` record the versions of baitUtils,
  Python, numpy, pandas, scipy, biopython, ViennaRNA, pblat, minimap2 and
  bedtools, and the full parsed argument set.
- Content tests for the evaluate and compare HTML reports and interactive
  plots, and tests for the configuration file, logging, strand handling
  and orientation.

## 0.4.0 (2026-09-25)

### Added

- minimap2 as an alternative mapper for `map`, `evaluate` and `compare`
  (`--mapper minimap2`, `--minimap2-preset`). PAF files from minimap2 -c are
  parsed into the same hit representation as PSL, including aligned blocks
  from the cigar and mismatches from the NM tag.
- `check` and `fill` accept PAF as well as PSL through `--alignments`
  (`--psl` remains as an alias); the format is chosen by file extension.
- Reference analysis reports real Spearman correlations between window
  features and observed coverage (with p-values and window counts), breadth
  by GC decile, and challenging windows (low breadth with an extreme
  feature). Window-level coverage is taken from the per-base arrays.

### Changed

- Reference analysis is vectorized (new `sequence_features` module) and
  runs in linear time; a 5 Mb reference takes about two seconds. Repeat
  content is the fraction of duplicated 12-mers rather than a heuristic
  scan. The fixed-formula "correlations" are removed. The
  `window_features` and `coverage_correlations` entries in
  `evaluation.json` have a new structure.
- Gap analysis repeat content uses the same k-mer routine instead of a
  quadratic loop.

## 0.3.0 (2026-09-25)

This release makes the documented functionality work as described. An audit
found that `evaluate` and `compare` crashed on every run, that several
reported values were simulated or wrong, and that the test suite mocked the
broken code paths. The changes below are grouped by their effect on users.

### Breaking

- `stats`: the `mfe` column is replaced by `hairpin_dg` and `self_dimer_dg`
  (kcal/mol, ViennaRNA DNA parameters at `--hyb-temp`, default 65 C).
- `map`: `-o` is now the output directory and `--prefix` the file name
  prefix (`-Z` is removed). A per-bait hit table `<prefix>-hits.tsv` is
  written.
- `check` and `fill`: `--reference` is required and replaces
  `--fasta_reference` and `--reference_sequence`. Reference sizes come from
  the FASTA, so unmapped tails are reported. `--max_coverage` (check, fill)
  and `--force` (fill) are removed; neither had an effect.
  `fill --longest_uncovered_out` no longer defaults to a file in the
  working directory; `fill` also writes `<output>_mappings.tsv`.
- `evaluate`: `--enable-html-report`, `--enable-interactive-plots` and
  `--enable-benchmarking` were always on and could not be disabled; they
  are replaced by `--no-html-report`, `--no-interactive-plots` and
  `--no-benchmarking`. `compare`: `--enable-statistical-analysis` is
  replaced by `--no-statistical-analysis`; `--keep-intermediates` is removed.
- Quality scores are reported on their real 0 to 1 scale with the
  categories Excellent, Good, Fair and Poor. Earlier output printed them as
  a 0 to 10 score with letter grades.
- The benchmark compares observed metrics with the design targets in
  `QualityScorer.DEFAULT_BENCHMARKS`; the "theoretical optimum" is removed.
- `plot --color` takes `kept` (the column the stats command writes).
- Forced-oligo IDs are matched case-sensitively.
- biopython 1.80 or later is required.

### Fixed

- `evaluate` and `compare` crashed at the reference analysis step
  (constructor and method name mismatches).
- `stats` reported the melting temperature as `NA` for every sequence; the
  salt concentration was passed as a string. `--mint` and `--maxt` now
  filter. `--na`, `--dnac1` and `--dnac2` expose the Tm parameters.
- Secondary structure energies used RNA parameters at 37 C; they now use
  DNA parameters at the hybridization temperature.
- Gap coordinates in `evaluate` were simulated; they are now taken from the
  per-base coverage arrays.
- Mapping efficiency was always 100 %; it now counts oligos in the input
  FASTA.
- `compare` ran its distribution tests on random samples and its metric
  tests on one value per group (always NaN). Tests now use observed
  window-level depth and paired per-reference metrics; cases without valid
  input are reported as not applicable. The multiple-comparison correction
  is applied and the configured significance level is used in reports.
- `check` and `fill` failed with `'NoneType' object is not callable` when
  pybedtools was missing; they now exit with an installation message.
- Four PSL parsers with two identity formulas are replaced by one parser
  using BLAT's identity calculation, so filters match pblat's own
  `-minIdentity`. Coverage uses aligned blocks rather than the target span.
- Uncovered-region merging dropped a run at the end of one reference when
  the next reference started covered.
- `fill` selects individual mappings, so selecting an oligo no longer adds
  its other loci silently.
- `check` and `fill` left temporary files in the working directory.
- Composition metrics (complexity, homopolymers, dinucleotide bias) ignore
  case; soft-masked input no longer skews them.

### Added

- `evaluate` writes `evaluation.json`; `compare` writes `comparison.json`.
- `map` writes a per-bait hit table and gains `--min-length` and
  `--max-hits` for off-target filtering.
- `stats` gains `--min-hairpin-dg` and `--min-dimer-dg` filters.
- `evaluate --offline-plots` embeds plotly.js in the HTML report.
- End-to-end CLI tests with a fake pblat and hand-derived fixtures; a CI job
  with pblat, bedtools and ViennaRNA.

### Removed

- `coverage_checking.py` (merged into `coverage_analysis.py`), the
  theoretical-optimum benchmark, unused scorer methods and unused imports.
