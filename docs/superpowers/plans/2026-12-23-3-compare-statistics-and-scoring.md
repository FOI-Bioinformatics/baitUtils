# 0.8.0: Paired Window Statistics, Quality Score and Ranking - Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make the comparison of bait sets account for paired, spatially correlated windows, score only properties of the bait set, and rank sets on one documented scale.

**Architecture:** `DifferentialAnalyzer.compare_coverage_distributions` is replaced by `compare_window_depth`, a sign-flip permutation test on block means of paired window differences with a bootstrap interval. `QualityScorer` drops `reference_difficulty` from the weighted sum and reports it as context. `ComparativeAnalyzer` computes reference analysis per set and ranks by the overall quality score.

**Tech Stack:** Python 3.10+, numpy, scipy, pytest.

**Spec:** `docs/superpowers/specs/2026-12-23-baitutils-audit.md` (findings S9-S13)

**Prerequisite:** none (independent of plans 1 and 2; rebase if they merged first). **Branch:** `compare-statistics` from `main`; one PR; version 0.8.0.

## Global Constraints

- ASCII only; modest scientific language. Reports lead with effect sizes and intervals; p-values come second, with the stated caveat that windows within a block are treated as exchangeable and blocks as independent.
- Random procedures take a `seed` argument (default 0) and give identical output for identical input.
- `comparison.json` and `evaluation.json` structures change only where a task says so; the CHANGELOG lists every changed key.
- No new dependencies.

## Review Focus

- Sets evaluated against references of different lengths or names (user passed a different reference): `compare_window_depth` raises `ValueError` naming the reference, instead of pairing wrong windows. Test in Task 1.
- Fewer than 2 blocks (one short reference): the test is reported as not applicable with the reason, not with a p-value. Test in Task 1.
- Large references (10,000 blocks, as for 100 Mb with 1000 bp windows and 10-window blocks): the permutation test runs in batches and stays under 200 MB extra memory. Test in Task 1.
- Two sets with identical coverage: difference 0, interval [0, 0], p = 1, ranking order stable (by name). Tests in Tasks 1 and 3.
- `evaluate` with `--no-html-report --no-interactive-plots --no-benchmarking`: the quality score is still computed and written. Test in Task 2.

---

### Task 1: paired window test

**Files:**
- Modify: `baitUtils/differential_analysis.py` (replace `CoverageDistributionComparison` and `compare_coverage_distributions`)
- Modify: `baitUtils/compare.py:228`, `baitUtils/comparative_report_generator.py:353-365`, `baitUtils/comparative_visualizations.py:408-419` (use the new result)
- Test: `tests/test_comparative_analysis.py` (replace the KS/Mann-Whitney/Levene tests near lines 281-296)

**Interfaces:**
- Consumes: `OligoSetResult.coverage_arrays`, `StatisticalTest`, `_not_applicable`.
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
    ci_low: float                 # 2.5 % bootstrap percentile over blocks
    ci_high: float                # 97.5 %
    fraction_set1_higher: float   # fraction of windows with set1 > set2
    test: StatisticalTest         # "Block sign-flip permutation"; effect_size = mean_difference

def compare_window_depth(self, set1: OligoSetResult, set2: OligoSetResult,
                         block_windows: int = 10, n_permutations: int = 9999,
                         n_bootstrap: int = 2000, seed: int = 0) -> PairedWindowComparison
```

Windows are taken per reference in the order of `set1.coverage_arrays` (same `_window_means` rule as now). Blocks are consecutive runs of `block_windows` windows, the remainder forming the last block, and may span reference boundaries (say so in the docstring). The procedure, not fixed by the signature:

```python
d = w1 - w2
blocks = block means of d
obs = d.mean()
rng = np.random.default_rng(seed)
# permutations in batches of 1000 rows to bound memory
count = sum(np.sum(np.abs((rng.choice([-1, 1], (b, n_blocks)) * blocks).mean(1)) >= abs(obs) - 1e-12)
            for b in batch_sizes(n_permutations, 1000))
p = (1 + count) / (n_permutations + 1)
boot = [blocks[rng.integers(0, n_blocks, n_blocks)].mean() for batch ...]
ci_low, ci_high = np.percentile(boot, [2.5, 97.5])
```

`comparison.json['statistics']['coverage_distribution']` is replaced by `['window_depth']` holding the dataclass fields.

- [ ] **Step 1: Write the failing tests:**

```python
def test_identical_sets_no_difference():
    r = analyzer.compare_window_depth(s, s)
    assert r.mean_difference == 0 and (r.ci_low, r.ci_high) == (0, 0) and r.test.p_value == 1.0

def test_constant_shift_detected():
    # set2 = set1 + 1 on every base; 30 kb reference, 1 kb windows, block_windows=1 -> 30 blocks
    r = analyzer.compare_window_depth(s1, s2, block_windows=1)
    assert r.mean_difference == pytest.approx(-1.0) and r.test.p_value < 0.01
    assert r.fraction_set1_higher == 0.0

def test_seed_gives_identical_result():
    assert analyzer.compare_window_depth(a, b, seed=3) == analyzer.compare_window_depth(a, b, seed=3)

def test_mismatched_references_raise():
    with pytest.raises(ValueError, match="chrB"):
        analyzer.compare_window_depth(set_on_chrA_chrB, set_on_chrA_only)

def test_one_block_not_applicable():
    r = analyzer.compare_window_depth(short1, short2)      # 3 windows, block_windows 10
    assert r.test.applicable is False and "block" in r.test.interpretation

def test_many_blocks_memory():
    # 10 Mb random int16 depth per set, DifferentialAnalyzer(window_size=100), block_windows 10
    # -> 10,000 blocks, as for 100 Mb with 1 kb windows. Measure with tracemalloc after the
    # inputs are built.
    assert peak_bytes_during_call < 200 * 2**20
```

- [ ] **Step 2: Run** `python -m pytest tests/test_comparative_analysis.py -v`. Expected: the new tests FAIL (AttributeError).
- [ ] **Step 3: Implement** the method, delete the KS/Mann-Whitney/Levene path, update the three consumers (report table columns: mean difference, 95 % interval, fraction of windows higher, p-value, adjusted p-value).
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS; `grep -rn "ks_test\|levene_test\|mann_whitney_test" baitUtils/ tests/` returns nothing.
- [ ] **Step 5: Commit** `git commit -m "compare: paired block permutation test on window depth"`

### Task 2: quality score of the bait set only

**Files:**
- Modify: `baitUtils/quality_scorer.py`, `baitUtils/evaluate.py` (always compute reference analysis and the score; consistent step numbers), `baitUtils/comparative_analyzer.py` (pass the depth target), every consumer found by `grep -rn "reference_difficulty" baitUtils/ tests/`
- Test: `tests/test_quality_scorer.py`, `tests/test_comparative_analysis.py:47-54`, `tests/test_phase2_integration.py:44-51`

**Interfaces:**
- Produces:
  - `QualityScorer.DEFAULT_WEIGHTS = {'coverage_breadth': 0.35, 'coverage_depth': 0.25, 'mapping_efficiency': 0.15, 'gap_characteristics': 0.25}`
  - `QualityScorer.DEFAULT_BENCHMARKS['mean_depth'] = 10.0` (matches `--target-coverage`); `evaluate` and `ComparativeAnalyzer` pass `benchmarks={'mean_depth': target_coverage}`
  - `QualityScore.reference_context: Dict[str, float]` with keys `score`, `extreme_gc_fraction`, `high_repeat_fraction`, `challenging_fraction` (the old `_score_reference_difficulty` value is `score`); it is in `to_dict()` and not in `component_scores` or `weighted_scores`
  - `evaluation.json['quality_score']` is not null for any combination of `--no-*` flags

- [ ] **Step 1: Write the failing tests:**

```python
def test_weights_sum_to_one_without_reference_term():
    assert set(QualityScorer.DEFAULT_WEIGHTS) == {"coverage_breadth", "coverage_depth",
                                                  "mapping_efficiency", "gap_characteristics"}
    assert sum(QualityScorer.DEFAULT_WEIGHTS.values()) == pytest.approx(1.0)

def test_reference_analysis_does_not_change_score():
    a = QualityScorer(cov, gaps, reference_analysis=easy).calculate_quality_score()
    b = QualityScorer(cov, gaps, reference_analysis=hard).calculate_quality_score()
    assert a.overall_score == b.overall_score
    assert a.reference_context["score"] != b.reference_context["score"]

def test_depth_target_follows_target_coverage():
    s = QualityScorer(cov_mean_depth_5, gaps, benchmarks={"mean_depth": 5.0})
    # depth adequacy part is 1.0 at the target

def test_evaluate_scores_with_all_optional_outputs_off(dataset, tmp_path, run_cli, fake_pblat):
    run_cli([... "--no-html-report", "--no-interactive-plots", "--no-benchmarking"])
    assert json.loads((out / "evaluation.json").read_text())["quality_score"] is not None
```

- [ ] **Step 2: Run** `python -m pytest tests/test_quality_scorer.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement**; update the report and interactive plot code that shows the component list so it shows four components and a separate "Reference context" line.
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "Quality score covers the bait set only; depth target from --target-coverage"`

### Task 3: per-set reference analysis and ranking

**Files:**
- Modify: `baitUtils/comparative_analyzer.py` (`OligoSetResult.reference_analysis`, `_analyze_oligo_set`, `generate_ranking`), consumers of `analyzer.reference_analysis` found by `grep -rn "\.reference_analysis" baitUtils/`
- Test: `tests/test_comparative_analysis.py`

**Interfaces:**
- Produces:
  - `OligoSetResult.reference_analysis: Optional[Dict] = None`, computed from that set's own coverage arrays.
  - `generate_ranking(self) -> List[Tuple[str, float]]`: sets sorted by `quality_score.overall_score` descending, then `coverage_breadth` descending, then name ascending; the float is the overall score. The `weights` parameter is removed.
  - The report and `comparison.json['ranking']` describe the rule in one sentence: "Sets are ranked by overall quality score; ties are broken by coverage breadth, then by name."

- [ ] **Step 1: Write the failing tests:**

```python
def test_reference_analysis_per_set():
    # set A covers chrA only, set B covers chrA and chrB
    assert ra(A)["window_coverage"] != ra(B)["window_coverage"]   # computed from own arrays

def test_ranking_follows_quality_score():
    # scores 0.9 / 0.7 with breadths 80 / 99 -> ["S1", "S2"]
    assert [n for n, _ in analyzer.generate_ranking()] == ["S1", "S2"]

def test_ranking_ties_by_breadth_then_name():
    # equal scores, equal breadth -> alphabetical
```

- [ ] **Step 2: Run** `python -m pytest tests/test_comparative_analysis.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "compare: reference analysis per set; rank by quality score"`

### Task 4: documentation and release 0.8.0

**Files:** `README.md` (compare statistics list; quality score section with the four weights and the reference context), `CHANGELOG.md` (0.8.0: Changed keys `window_depth`, `reference_context`, ranking rule; Removed KS, Mann-Whitney and Levene window tests), `baitUtils/_version.py` (`0.8.0`).

- [ ] **Step 1:** Make the edits.
- [ ] **Step 2: Run** `python -m pytest tests/ -q && ruff check baitUtils/ && LC_ALL=C grep -nP '[^\x00-\x7F]' README.md CHANGELOG.md baitUtils/*.py`. Expected: pass, clean, no output.
- [ ] **Step 3: Commit** `git commit -m "Release 0.8.0"`; ask the user before pushing and opening the PR.
