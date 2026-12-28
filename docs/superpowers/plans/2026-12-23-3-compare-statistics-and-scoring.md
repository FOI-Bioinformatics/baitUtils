# 0.9.0: Block Permutation Window Test and Depth Target of the Quality Score - Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

> **Revised 2026-12-24 against main e63ad37** (0.7.0 tagged at cdf2407). Written on 2026-12-23 as 0.8.0 against 0.5.1. Since then 0.6.0 (first audit, F-4, F-18, F-20) and phase 3 of the second audit (`docs/code_audit_2026-11.md`, N-42 to N-50, released in 0.7.0) changed the compare statistics and the score. Status of the original tasks:
> - Task 1 (paired window test): partly done. Main pairs windows (Wilcoxon signed-rank, `differential_analysis.py:146-207`) but still treats neighbouring windows as independent and leads with p-values, which S9 also names. Rewritten below as the block test, replacing main's three window tests.
> - Task 2 (quality score): S13 done in 0.6.0 (`evaluate.py:256-275` computes the reference analysis and score unconditionally; F-18). S10 superseded: since F-20 the `reference_difficulty` component scores the set's breadth against a breadth target lowered for hard references (`quality_scorer.py:309-338`), not the reference itself. S11 still open. Rewritten below as the depth target task, with N-36 and F-46 from the audits.
> - Task 3 (per-set reference analysis, ranking): superseded. N-43 computes the reference analysis per set (`comparative_analyzer.py:184-197`, `compare.py` `sets[i].reference_coverage`); F-4 and N-44 put every ranking term on 0-1 and base the gap term on the share of the reference in gaps (`comparative_analyzer.py:324-359`). Kept below as a marker only.
>
> Status evidence: `.superpowers/sdd/plans-refresh/status.md`.

**Goal:** Make the window-level comparison of two bait sets account for spatially correlated, paired windows and report an effect with an interval first; make the depth target of the quality score follow `--target-coverage`.

**Architecture:** `DifferentialAnalyzer.compare_coverage_distributions` and `CoverageDistributionComparison` are replaced by `compare_window_depth` and `PairedWindowComparison`: a sign-flip permutation test on block means of paired window differences, with a block bootstrap interval. The KS and Levene statistics stay as descriptive numbers without p-values. `QualityScorer` takes its depth target from the caller and records the targets it used.

**Tech Stack:** Python >= 3.12, numpy, scipy, pytest.

**Spec:** `docs/superpowers/specs/2026-12-23-baitutils-audit.md` (findings S9, S11; S10, S12, S13 are met on main)

**Prerequisite:** 0.7.0 (released); independent of plan 2. **Branch:** `compare-statistics` from `main`; one PR; version 0.9.0.

## Global Constraints

- ASCII only; modest scientific language. Reports lead with effect sizes and intervals; p-values come second, with the stated caveat that blocks are treated as independent and windows within a block are not.
- Random procedures take a `seed` argument (default 0) and give identical output for identical input.
- `comparison.json` and `evaluation.json` structures change only where a task says so; the CHANGELOG lists every changed key.
- No new dependencies. New options are kebab-case without aliases, with `cli_utils` value types; figures and report tables follow `design.py` and the existing helpers (`ComparativeReportGenerator._table`, `_test_row`; `comparative_visualizations.signed_effects`).
- Tests use pytest; the unittest-style classes in `tests/test_comparative_analysis.py` and `tests/test_quality_scorer.py` are edited in place, new tests go into new pytest files.

## Review Focus

- Sets with no shared reference, or references of different lengths: not applicable with the reason, as main does now (`differential_analysis.py:154-167`); windows stay paired by reference name. Test in Task 1.
- Fewer than 2 blocks (one short reference): not applicable with the reason, not a p-value. With few blocks the smallest attainable p-value is reported (2 / 2^n_blocks with exact enumeration). Test in Task 1.
- Large references (10,000 blocks, as for 100 Mb with 1000 bp windows and 10-window blocks): permutations run in batches and stay under 200 MB extra memory. Test in Task 1.
- The window test is computed once per pair even though `compare.py:297`, `comparative_report_generator.py:327` and `comparative_visualizations.py:200` all ask for it. Test in Task 1.
- `--target-coverage 5`: the depth adequacy part of the score is 1.0 at mean depth 5, and the report shows a 5x target. Test in Task 2.

---

### Task 1: block permutation test on paired window depth - open (S9; main has the paired Wilcoxon of N-42)

**Files:**
- Modify: `baitUtils/differential_analysis.py` (replace `CoverageDistributionComparison` `:57-66` and `compare_coverage_distributions` `:146-207`; keep `_window_means` `:124-143`; module docstring `:8-25`; `__init__` `:105-121` gains `block_windows`, `n_permutations`, `n_bootstrap`, `seed` and a per-pair cache)
- Modify: `baitUtils/compare.py` (options next to `--significance-level` `:155-166`; `DifferentialAnalyzer(...)` `:246-249`; `statistics['coverage_distribution']` `:297` becomes `statistics['window_depth']`)
- Modify: `baitUtils/comparative_report_generator.py` (`:326-339` window table; methodology `:492-494`)
- Modify: `baitUtils/comparative_visualizations.py` (`:200-202`; `signed_effects` `:56-65` keeps the block test out of the rank-biserial panel because its effect is in depth units)
- Modify: `CLAUDE.md` ("Comparative Framework": window test description)
- Test: `tests/test_block_test.py` (new); update `tests/test_audit2_phase3.py:50-69` and `tests/test_comparative_analysis.py:24`, `:277-305`

**Interfaces:**
- Consumes: `OligoSetResult.coverage_arrays`, `StatisticalTest`, `_not_applicable`, `_adjust`.
- Produces:

```python
@dataclass
class PairedWindowComparison:
    set1_name: str
    set2_name: str
    window_size: int
    block_windows: int
    n_windows: int
    n_blocks: int
    mean_difference: float        # mean over windows of (set1 - set2) window mean depth
    ci_low: float                 # 2.5 % block bootstrap percentile
    ci_high: float                # 97.5 %
    fraction_set1_higher: float   # fraction of windows with set1 > set2
    min_attainable_p: float       # 2 / 2**n_blocks (exact) or 1 / (n_permutations + 1)
    test: StatisticalTest         # "Block sign-flip permutation (paired windows)"; effect_size = mean_difference
    summary_stats: Dict[str, Dict[str, float]]   # per set as now, plus 'ks_d' and 'variance_ratio' (descriptive)

DifferentialAnalyzer(significance_level=0.05, correction_method='fdr', window_size=1000,
                     block_windows=10, n_permutations=9999, n_bootstrap=2000, seed=0)
def compare_window_depth(self, set1: OligoSetResult, set2: OligoSetResult) -> PairedWindowComparison
```

Windows are the shared references sorted by name, as `_window_means` builds them now. Blocks are consecutive runs of `block_windows` windows, the remainder forming the last block, and may span reference boundaries (the docstring says so). Procedure, not fixed by the signature: `d = w1 - w2`; block means of `d`; observed statistic `|mean(d)|`; if `2**n_blocks <= n_permutations` every sign vector is enumerated, otherwise `n_permutations` random sign vectors from `np.random.default_rng(seed)` in batches of at most 2**22 entries; `p = (1 + count) / (n_permutations + 1)` (exact: `count / 2**n_blocks`); bootstrap of block means for the interval. Identical depth in every window is not applicable ("identical depth in every window"), with difference 0 and interval (0, 0), as main reports for the Wilcoxon test now. The result for a pair is cached on the analyzer, so the three consumers share one computation.

- [ ] **Step 1: Write the failing tests** in `tests/test_block_test.py` (the `_set` helper as in `tests/test_audit2_phase3.py`):

```python
def test_identical_sets_not_applicable():
    r = DifferentialAnalyzer().compare_window_depth(s, s)
    assert r.mean_difference == 0 and (r.ci_low, r.ci_high) == (0, 0) and not r.test.applicable

def test_constant_shift_detected():
    # base = 20 windows of 1000 bp (as test_audit2_phase3); B = A + 1; block_windows=1 -> 20 blocks
    r = DifferentialAnalyzer(block_windows=1).compare_window_depth(b, a)
    assert r.mean_difference == pytest.approx(1.0) and r.test.p_value < 0.01
    assert r.fraction_set1_higher == 1.0 and r.ci_low == pytest.approx(1.0)

def test_two_blocks_report_min_attainable_p():
    r = DifferentialAnalyzer(block_windows=10).compare_window_depth(b, a)   # 2 blocks, exact
    assert r.n_blocks == 2 and r.min_attainable_p == 0.5 and r.test.p_value == 0.5

def test_one_block_not_applicable():
    r = DifferentialAnalyzer().compare_window_depth(short1, short2)      # 3 windows
    assert not r.test.applicable and "block" in r.test.interpretation

def test_seed_gives_identical_result():
    assert (DifferentialAnalyzer(seed=3).compare_window_depth(a, b)
            == DifferentialAnalyzer(seed=3).compare_window_depth(a, b))

def test_paired_by_reference_name():
    # same arrays stored in another order -> not applicable (identical depth), as main now

def test_result_is_computed_once():
    da = DifferentialAnalyzer(); assert da.compare_window_depth(a, b) is da.compare_window_depth(a, b)

def test_many_blocks_memory():
    # 10 Mb random int16 depth per set, window_size=100, block_windows=10 -> 10,000 blocks;
    # tracemalloc after the inputs are built
    assert peak_bytes_during_call < 200 * 2**20

def test_compare_json_window_depth_key(dataset, tmp_path, run_cli, fake_pblat):
    # comparison.json statistics has "window_depth" with mean_difference, ci_low, ci_high,
    # n_blocks, test; no "coverage_distribution" key
```

- [ ] **Step 2: Run** `python -m pytest tests/test_block_test.py -v`. Expected: FAIL (AttributeError).
- [ ] **Step 3: Implement** the method; delete the KS, Wilcoxon and Levene window tests (their D and variance ratio move into `summary_stats`); add `compare --block-windows` (`positive_int`, default 10) and `--seed` (`non_negative_int`, default 0); update the three consumers (report table columns: mean difference, 95 % interval, fraction of windows higher, blocks, p-value, adjusted p-value, smallest attainable p) and the tests that read `wilcoxon_test`, `ks_test` or `levene_test`.
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS; `grep -rn "compare_coverage_distributions\|CoverageDistributionComparison\|ks_test\|levene_test" baitUtils/ tests/` returns nothing, and `wilcoxon` appears only for the per-reference tests.
- [ ] **Step 5: Commit** `git commit -m "compare: block sign-flip permutation test on paired window depth"`

### Task 2: depth target from --target-coverage; weight keys and benchmark ratios - open (S11; N-36; F-46)

**Files:**
- Modify: `baitUtils/quality_scorer.py` (`QualityScore` `:25-44`; class docstring `:56-86`; `DEFAULT_BENCHMARKS` `:96-103`; `__init__` `:112-146`; depth recommendation `:368`; `_calculate_benchmarks` `:430-450`)
- Modify: `baitUtils/evaluate.py` (`QualityScorer(...)` `:270-274`, `BenchmarkAnalyzer(...)` `:296-301`, `generate_recommendations` `:530-531`), `baitUtils/comparative_analyzer.py` (`:200-213`)
- Modify: `baitUtils/report_generator.py` (methodology `:432-459` reads the score's targets), `baitUtils/interactive_plots.py` (`:292-299`), `baitUtils/comparative_report_generator.py` (`:481-482`)
- Test: `tests/test_quality_scorer.py`, `tests/test_phase3_scoring.py`, new `tests/test_depth_target.py`

**Interfaces:**
- Produces:
  - `QualityScorer.DEFAULT_BENCHMARKS['mean_depth'] = 10.0` (the `--target-coverage` default); `evaluate` and `ComparativeAnalyzer` pass `benchmarks={'mean_depth': target_coverage}` to `QualityScorer` and `targets={'mean_depth': target_coverage}` to `BenchmarkAnalyzer`.
  - `QualityScore.targets: Dict[str, float] = field(default_factory=dict)`, the targets used, in `to_dict()` as `'targets'`; report, interactive plots and compare methodology read it and fall back to `DEFAULT_BENCHMARKS`.
  - The depth recommendation compares mean depth with the depth target instead of a fixed 10.
  - Unknown keys in `weights` or `benchmarks` raise `ValueError` naming the key (N-36).
  - The four ratios of `_calculate_benchmarks` are capped at 1.0, documented as "fraction of the target reached" (F-46: zero gaps gave a gap ratio of 20).

- [ ] **Step 1: Write the failing tests** in `tests/test_depth_target.py`:

```python
def test_depth_target_follows_target_coverage():
    s = QualityScorer({**STATS, "mean_depth": 5.0}, GAPS, benchmarks={"mean_depth": 5.0})
    # depth adequacy half is 1.0: _score_coverage_depth() == (1.0 + uniformity) / 2
    assert s.calculate_quality_score().targets["mean_depth"] == 5.0

def test_default_depth_target_is_ten():
    assert QualityScorer.DEFAULT_BENCHMARKS["mean_depth"] == 10.0

def test_evaluate_passes_target_coverage(dataset, tmp_path, run_cli, fake_pblat):
    # evaluate --target-coverage 5 -> evaluation.json quality_score.targets.mean_depth == 5.0
    # and the report's methodology says "mean depth 5x"

def test_unknown_weight_key_rejected():
    with pytest.raises(ValueError, match="coverage_bredth"):
        QualityScorer(STATS, GAPS, weights={"coverage_bredth": 0.5})

def test_benchmark_ratios_capped():
    # gap_percentage 0 -> benchmarks["gap_ratio"] == 1.0 (was 20.0)
```

- [ ] **Step 2: Run** `python -m pytest tests/test_depth_target.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement**; update `test_init_custom_weights` (`tests/test_quality_scorer.py:112-128`) only if it passes keys that are not in `DEFAULT_WEIGHTS` (it does not today).
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "Quality score: depth target from --target-coverage; reject unknown keys; cap benchmark ratios"`

### Task 3: per-set reference analysis and ranking - superseded on main

No work. S10 (reference analysis from the first set only) is met by N-43 (`comparative_analyzer.py:184-197`, `compare.py:319-325`); S12 (ranking scale and absolute gap counts) by F-4 and N-44 (`comparative_analyzer.py:324-359`). The original design, ranking by the quality score alone with a breadth and name tie-break, is not required by the spec; `list.sort` is stable, so ties keep the `--sets` order. `reference_difficulty` stays in the score as on main (user decision, 2026-12-25); scores stay comparable with 0.7.0 apart from the depth target of Task 2.

### Task 4: documentation and release 0.9.0 - open

**Files:** `README.md` (compare statistics list; quality score depth target), `CHANGELOG.md` (0.9.0, Changed: `statistics.coverage_distribution` replaced by `statistics.window_depth`; KS, Wilcoxon and Levene window tests removed, KS D and variance ratio kept as descriptive values; new `compare --block-windows`, `--seed`; depth target 20x -> `--target-coverage` (default 10x), which raises scores for default runs with mean depth between 10x and 20x; `quality_score.targets`; unknown weight keys rejected; benchmark ratios capped at 1), `CLAUDE.md` (comparative framework), `baitUtils/_version.py` (`0.9.0`).

- [ ] **Step 1:** Make the edits.
- [ ] **Step 2: Run** `python -m pytest tests/ -q && ruff check baitUtils/ --select=E9,F63,F7,F82,F401,F811,F841 && LC_ALL=C grep -nP '[^\x00-\x7F]' README.md CHANGELOG.md CLAUDE.md baitUtils/*.py`. Expected: pass, clean, no output.
- [ ] **Step 3: Commit** `git commit -m "Release 0.9.0"`; ask the user before pushing and opening the PR. Release as in CLAUDE.md, "Releasing".
