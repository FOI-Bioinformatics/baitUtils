# baitUtils audit, gap analysis and SWOT (main at 0.5.1, 2026-12-23)

Note: main released its own 0.6.0 first; the release numbers in this spec and in the plans shift by one (the coverage engine and fill work ships as 0.7.0).

This document is the specification for the plans in `docs/superpowers/plans/2026-12-23-*`.
Each numbered finding is referenced by the plans as `S<n>`.

## Method

Read the CLI, packaging, CI and the main modules; ran the test suite (240 passed,
5 skipped without pblat, minimap2, bedtools and ViennaRNA; ruff clean); exercised
`gap_filling_algorithm.py` directly on synthetic data.

## Findings

### fill (the step that improves a design)

- S1. Redundant selection. One 1000 bp gap with 89 candidate 120-mers at 10 bp steps:
  one pass selects 30 baits where 1x tiling needs 9. Scores are computed once per pass
  against the gaps at the start of the pass and are not updated as baits are chosen;
  the only constraint is the spacing between start positions.
- S2. Scaling. Every candidate is scored against every gap. 2 Mb reference, 20k
  candidates, 2000 gaps: 12.1 s per pass. Time grows with candidates x gaps.
- S3. Stop rule. `if total_uncovered >= prev_uncovered: break` fires before the stall
  counter matters, so `--stall_rounds` has little effect.
- S4. Undocumented score terms (log2 of region length, a bonus for small gaps, a GC
  optimum at 0.5). No cap on the total number of baits. Output is IDs only, no FASTA.
- S5. Selection is per mapping: a bait with several loci is credited for one locus,
  although a bait hybridizes at every locus it matches.
- S6. Tests check only that more than 0 baits are selected, and skip without bedtools.

### Coverage engines

- S7. `check` and `fill` compute coverage with pybedtools/bedtools; `evaluate` and
  `compare` use numpy arrays. Two engines, one extra dependency, risk of disagreement.
- S8. `evaluate` parses the reference FASTA three times (CoverageAnalyzer, GapAnalyzer,
  ReferenceAnalyzer); `compare` does so per set.

### compare and scoring

- S9. Window-level KS, Mann-Whitney and Levene tests treat windows as independent and
  unpaired. Neighbouring windows are correlated and both sets are measured on the same
  windows; on large references the p-values are very small for trivial differences.
- S10. The `reference_difficulty` component (weight 0.15) scores the reference, not the
  bait set. In `compare` the reference analysis is computed once, from the coverage of
  the first set, and reused for all sets.
- S11. The quality score depth target is fixed at 20x and ignores `--target-coverage`.
- S12. `generate_ranking` adds the quality score (0-1) to breadth/10 and efficiency/10
  (0-10) and to (100 - gap count)/10, so the quality score has little influence and the
  gap term depends on absolute gap counts.
- S13. `evaluate` computes the quality score only when the HTML report, interactive
  plots or benchmarking is enabled; with all three `--no-*` flags it is missing.

### Capabilities missing for a bait-design toolkit

- S14. No candidate generation (tiling of targets or uncovered regions).
- S15. No off-target screen against a background genome.
- S16. No duplicate detection within a bait set.
- S17. One identity cutoff; no coverage at several identity levels, although capture
  works at roughly 75-90 % identity.
- S18. Evaluation always uses whole references; no target-region BED.
- S19. Per-reference metrics only; no summary for groups of references (strain panels).

### CLI, distribution, housekeeping

- S20. Three option styles (`--min_coverage`, `--min-coverage`, `--minIdentity`); `-q`
  is the reference in `map` and the minimum Tm in `stats`. Defaults differ between
  commands (`check --min_coverage` 10, `fill` and `evaluate` 1; identity 95 in
  check/fill, 90 in map/evaluate).
- S21. README says `pip install baitutils`, but PyPI publishing is disabled; no bioconda
  recipe; `setup.py` only, no `pyproject.toml`.
- S22. `evaluate` emits a numpy "invalid value encountered in divide" RuntimeWarning.
- S23. `pytest.ini` uses the `[tool:pytest]` header, which pytest ignores in that file,
  so markers and filterwarnings are not applied (it also lists an invalid option,
  `--strict-warnings`).
- S24. CLAUDE.md describes unittest and "intermediate file caching"; CI uses
  `setup-python@v4`, `cache@v3`, `codecov-action@v3`; evaluate step numbers in log
  messages are inconsistent ("5/8", "7/9").

## SWOT

Strengths: results computed from data; two mappers with one hit representation;
`evaluation.json` records versions and arguments; config file; tests with hand-derived
expected values; CI job with the real tools; linear-time reference analysis.

Weaknesses: S1-S6; S7; S9-S13; S20-S21.

Opportunities: marginal-gain selection on numpy arrays (fewer baits, faster, no
bedtools); `tile`; background screen; identity tiers; target BED; group summaries;
PyPI and bioconda; position as an independent evaluator of designs from any source.

Threats: established design tools with set-cover methods (CATCH, Syotti, BaitsTools,
ProbeTools); the quality score read as an absolute measure; over-read p-values;
in-silico depth not validated against capture data; external binaries complicate
installation.

## Priorities

1. 0.6.0: one numpy coverage engine; marginal-gain `fill`; drop pybedtools (S1-S8).
2. 0.7.0: identity tiers, target BED, background screen, duplicates, groups, `tile` (S14-S19).
3. 0.8.0: paired window statistics, quality score and ranking (S9-S13).
4. 0.9.0: CLI names and defaults, packaging, housekeeping (S20-S24).

## Status on main (2026-12-24)

Checked against main e63ad37 (0.7.0); evidence in `.superpowers/sdd/plans-refresh/status.md`. Release numbers below are those of the revised plans.

- S9: partly met. Windows are paired (Wilcoxon signed-rank, N-42, `differential_analysis.py:146-207`) but neighbouring windows are still independent observations; block permutation test in plan 3 (0.9.0), Task 1.
- S10: met another way. Since F-20 (0.6.0) the component scores the set's breadth against a target lowered for hard references (`quality_scorer.py:309-338`); N-43 (0.7.0) computes the reference analysis per set (`comparative_analyzer.py:184-197`). Plan 3 Task 3 marked superseded.
- S11: open. The depth target is fixed at 20x (`quality_scorer.py:98`) and `evaluate` and `compare` do not pass `--target-coverage`; plan 3 Task 2.
- S12: met. F-4 (0.6.0) puts every ranking term in 0-1 and N-44 (0.7.0) bases the gap term on the share of the reference in gaps (`comparative_analyzer.py:324-359`).
- S13: met. F-18 (0.6.0): `evaluate` always computes the reference analysis and the quality score (`evaluate.py:256-275`).
- S14: open; plan 2 (0.8.0), Task 6 (`tile`).
- S15: open; plan 2 Task 3.
- S16: open; plan 2 Task 4.
- S17: open; plan 2 Task 1.
- S18: open; plan 2 Task 2.
- S19: open; plan 2 Task 5.
- S20: met in 0.6.0 (kebab-case options with hidden aliases, `cli_utils.py:26-42`; check and fill defaults aligned with evaluate and map). Left over: N-2 and N-40, plan 4 (0.10.0) Task 2.
- S21: partly met. `pyproject.toml` with a `setup.py` shim (0.6.0); the README installs from the release wheel and says baitUtils is not on PyPI. PyPI publishing and a bioconda recipe are not wanted (user decision, 2026-12-25); plan 4 Task 7 adds a wheel test and corrects the release install line.
- S22: met. No RuntimeWarning in the suite with `-W error::RuntimeWarning` or in an evaluate run on the fixture; plan 4 Task 7 adds the `error::RuntimeWarning` filter to keep it so.
- S23: met in 0.6.0 (F-34): `[pytest]` header, no `--strict-warnings`.
- S24: met. CLAUDE.md describes pytest and has no caching claim; CI uses `setup-python@v5` and `cache@v4`; evaluate logs steps 1/9 to 9/9. Left over: `codecov-action@v4`, plan 4 Task 7.
