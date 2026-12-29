#!/usr/bin/env python3

"""
differential_analysis.py

Statistical comparison of oligo sets evaluated against the same reference.

All tests run on observed data:

- Window depth is compared on mean depth per non-overlapping window (default
  1000 bp) taken from the per-base coverage arrays. Both sets cover the same
  windows, so the test is paired on the per-window differences (first set
  minus second). Neighbouring windows are not independent, so the windows
  are grouped into blocks of consecutive windows (default 10) and the sign
  of each block is flipped as a unit (block sign-flip permutation test).
  Blocks are taken over the windows of the shared references sorted by name,
  the remainder forming the last block, and may span reference boundaries.
  The interval of the mean difference comes from a block bootstrap and is
  reported with 10 blocks or more. The
  Kolmogorov-Smirnov D and the variance ratio of the window depths are
  reported as descriptive values only.
- Per-reference metrics (breadth, mean depth, gap count) are compared with
  paired tests across references (Wilcoxon signed-rank for two sets,
  Friedman for more). With fewer than two references the test is reported
  as not applicable rather than given a p-value.
- Gap sizes are compared with a Mann-Whitney U test.

P-values within each family of tests are adjusted for multiple comparisons
with the configured method and stored in p_adjusted.
"""

from dataclasses import dataclass
from typing import Dict, List, Optional

import numpy as np
import scipy.stats as stats

from baitUtils.comparative_analyzer import OligoSetResult


@dataclass
class StatisticalTest:
    """Result of one statistical test."""
    test_name: str
    statistic: float
    p_value: float
    effect_size: float
    significance_level: str        # '***', '**', '*', 'ns' or 'n/a'
    interpretation: str
    p_adjusted: Optional[float] = None
    applicable: bool = True
    n: int = 0
    what: str = ""      # quantity compared, used to word the interpretation
    detail: str = ""    # statistic summary shown in the interpretation

    @property
    def p_reported(self) -> float:
        """Adjusted p-value when available, otherwise the raw p-value."""
        return self.p_value if self.p_adjusted is None else self.p_adjusted


@dataclass
class PairedWindowComparison:
    """Paired comparison of window mean depth between two oligo sets."""
    set1_name: str
    set2_name: str
    window_size: int
    block_windows: int
    n_windows: int
    n_blocks: int
    mean_difference: float        # mean over windows of (set1 - set2) window mean depth
    ci_low: float                 # 2.5 % block bootstrap percentile; NaN below MIN_BLOCKS_FOR_INTERVAL
    ci_high: float                # 97.5 %
    fraction_set1_higher: float   # fraction of windows with set1 > set2
    min_attainable_p: float       # 2 / 2**n_blocks (exact) or 1 / (n_permutations + 1)
    test: StatisticalTest         # effect_size = mean_difference
    summary_stats: Dict[str, Dict[str, float]]   # per set; ks_d and variance_ratio (set1/set2) are descriptive


BLOCK_TEST = "Block sign-flip permutation (paired windows)"
# Largest number of entries (draws x blocks) held at once when resampling
BATCH_ENTRIES = 2 ** 22
# Fewest blocks for which the bootstrap interval is reported; with fewer it is
# too narrow (its coverage falls well below the nominal 95 %)
MIN_BLOCKS_FOR_INTERVAL = 10


def _batches(n_draws: int, n_blocks: int):
    """(start, size) of batches of at most BATCH_ENTRIES entries."""
    step = max(1, BATCH_ENTRIES // n_blocks)
    for start in range(0, n_draws, step):
        yield start, min(step, n_draws - start)


def _not_applicable(test_name: str, reason: str, n: int = 0) -> StatisticalTest:
    return StatisticalTest(test_name, float('nan'), float('nan'), float('nan'),
                           'n/a', f"Not applicable: {reason}", None, False, n)


def _matched_rank_biserial(diff: np.ndarray) -> float:
    """
    Matched-pairs rank-biserial correlation of paired differences, in -1..1:
    (sum of ranks of positive differences - sum of ranks of negative ones) /
    total rank sum, zero differences dropped as in the Wilcoxon test.
    Positive when the first set is larger. Defined also when every
    difference is the same, unlike a standardised mean difference.
    """
    diff = np.asarray(diff, dtype=float)
    diff = diff[diff != 0]
    if diff.size == 0:
        return float('nan')
    ranks = stats.rankdata(np.abs(diff))
    return float((ranks[diff > 0].sum() - ranks[diff < 0].sum()) / ranks.sum())


def _all_tied(*samples) -> bool:
    """True when every value in every sample is the same (rank tests are undefined)."""
    values = np.concatenate([np.asarray(s, dtype=float) for s in samples])
    return values.size == 0 or bool(np.allclose(values, values[0]))


class DifferentialAnalyzer:
    """Statistical comparison of oligo set performance."""

    METRIC_LABELS = {
        'coverage_breadth': 'coverage breadth',
        'mean_depth': 'mean coverage depth',
        'gap_count': 'gap count',
    }

    def __init__(self, significance_level: float = 0.05, correction_method: str = 'fdr',
                 window_size: int = 1000, block_windows: int = 10, n_permutations: int = 9999,
                 n_bootstrap: int = 2000, seed: int = 0):
        """
        Args:
            significance_level: Alpha used to call a difference significant
            correction_method: 'bonferroni', 'holm', 'fdr' or 'none'
            window_size: Window length in bp for the window depth comparison
            block_windows: Consecutive windows per block of the permutation test
            n_permutations: Random sign vectors; all are enumerated if there are no more
            n_bootstrap: Block bootstrap draws for the interval of the mean difference
            seed: Seed of the random generator
        """
        if correction_method not in ('bonferroni', 'holm', 'fdr', 'none'):
            raise ValueError(f"Unknown correction method: {correction_method}")
        self.significance_level = significance_level
        self.correction_method = correction_method
        self.window_size = window_size
        self.block_windows = block_windows
        self.n_permutations = n_permutations
        self.n_bootstrap = n_bootstrap
        self.seed = seed
        self._window_cache: Dict[tuple, tuple] = {}
        # Star labels scale with alpha: '*' at alpha, '**' at alpha/5, '***' at alpha/50
        # (0.05, 0.01 and 0.001 for the default alpha of 0.05)
        self.alpha_levels = {significance_level / 50: '***', significance_level / 5: '**',
                             significance_level: '*'}

    # ------------------------------------------------------------------ data
    def _window_means(self, oligo_set: OligoSetResult, references: Optional[List[str]] = None) -> np.ndarray:
        """
        Mean depth per non-overlapping window, concatenated over the given
        references in that order (default: all, sorted by name), so that two
        sets give aligned windows.
        """
        arrays = oligo_set.coverage_arrays or {}
        if not arrays:
            raise ValueError(
                f"Oligo set '{oligo_set.name}' has no coverage arrays; "
                "window depth tests need per-base coverage")
        means = []
        for ref in (sorted(arrays) if references is None else references):
            arr = np.asarray(arrays[ref], dtype=float)
            n_full = len(arr) // self.window_size
            if n_full:
                means.append(arr[:n_full * self.window_size].reshape(n_full, self.window_size).mean(axis=1))
            if len(arr) % self.window_size:
                means.append(np.array([arr[n_full * self.window_size:].mean()]))
        return np.concatenate(means) if means else np.array([])

    # ------------------------------------------------------------ window depth
    def compare_window_depth(self, set1: OligoSetResult, set2: OligoSetResult) -> PairedWindowComparison:
        """
        Block sign-flip permutation test on the paired differences of window
        mean depth (set1 - set2), over the references both sets share. The
        result for a pair of sets is computed once per analyzer.
        """
        key = (id(set1), id(set2))
        if key not in self._window_cache:
            # the sets are kept with the result so that their ids stay unique
            self._window_cache[key] = (set1, set2, self._paired_windows(set1, set2))
        return self._window_cache[key][2]

    def _paired_windows(self, set1: OligoSetResult, set2: OligoSetResult) -> PairedWindowComparison:
        shared = sorted(set(set1.coverage_arrays or {}) & set(set2.coverage_arrays or {}))
        if not shared:
            # raises the usual error for a set without coverage arrays
            self._window_means(set1), self._window_means(set2)
        w1 = self._window_means(set1, shared)
        w2 = self._window_means(set2, shared)
        nan = float('nan')
        mean_diff = ci_low = ci_high = higher = min_p = nan
        n_windows = min(len(w1), len(w2))
        n_blocks = -(-n_windows // self.block_windows)

        if len(w1) != len(w2) or n_windows == 0:
            if not shared:
                reason = "the sets share no reference"
            else:
                reason = "the sets' references differ in length" if len(w1) != len(w2) else "no windows"
            test = _not_applicable(BLOCK_TEST, reason, n_blocks)
        else:
            diff = w1 - w2
            starts = np.arange(0, n_windows, self.block_windows)
            sums = np.add.reduceat(diff, starts)
            sizes = np.diff(np.append(starts, n_windows)).astype(float)
            mean_diff = float(diff.mean())
            higher = float(np.mean(diff > 0))
            exact = 2 ** n_blocks <= self.n_permutations
            min_p = 2 / 2 ** n_blocks if exact else 1 / (self.n_permutations + 1)
            if not np.any(diff):
                mean_diff = ci_low = ci_high = 0.0
                test = _not_applicable(BLOCK_TEST, "identical depth in every window", n_blocks)
            elif n_blocks < 2:
                test = _not_applicable(
                    BLOCK_TEST, f"only one block of {self.block_windows} windows of {self.window_size} bp",
                    n_blocks)
            else:
                rng = np.random.default_rng(self.seed)
                p_value = self._sign_flip_p(sums, rng, exact)
                if n_blocks >= MIN_BLOCKS_FOR_INTERVAL:
                    ci_low, ci_high = self._bootstrap_interval(sums, sizes, rng)
                test = self._test(BLOCK_TEST, abs(mean_diff), p_value, mean_diff,
                                  "window depth (paired by window)",
                                  f"mean difference {mean_diff:+.3g}x, {n_blocks} blocks", n_blocks)
                self._adjust([test])
                if min_p > self.significance_level:
                    # no result at this block count could be called a difference
                    test.interpretation = (f"Cannot reach alpha {self.significance_level:g} with {n_blocks} blocks "
                                           f"(smallest attainable p {min_p:.3g})")

        return PairedWindowComparison(
            set1_name=set1.name, set2_name=set2.name, window_size=self.window_size,
            block_windows=self.block_windows, n_windows=n_windows, n_blocks=n_blocks,
            mean_difference=mean_diff, ci_low=ci_low, ci_high=ci_high, fraction_set1_higher=higher,
            min_attainable_p=min_p, test=test,
            summary_stats=self._window_summary(set1.name, w1, set2.name, w2))

    def _sign_flip_p(self, sums: np.ndarray, rng: np.random.Generator, exact: bool) -> float:
        """
        Two-sided p-value of |sum of block sums| under random block signs;
        exact over all sign vectors, otherwise with n_permutations draws.
        """
        n_blocks = len(sums)
        n_draws = 2 ** n_blocks if exact else self.n_permutations
        total = sums.sum()
        # tolerance so that sign vectors tied with the observed one are counted
        threshold = abs(total) - 1e-12 * np.abs(sums).sum()
        count = 0
        for start, size in _batches(n_draws, n_blocks):
            if exact:
                flips = (np.arange(start, start + size)[:, None] >> np.arange(n_blocks)) & 1
            else:
                flips = rng.integers(0, 2, size=(size, n_blocks), dtype=np.int8)
            flipped = total - 2.0 * (flips.astype(float) @ sums)
            count += int(np.count_nonzero(np.abs(flipped) >= threshold))
        return count / n_draws if exact else (1 + count) / (n_draws + 1)

    def _bootstrap_interval(self, sums: np.ndarray, sizes: np.ndarray, rng: np.random.Generator):
        """2.5 and 97.5 percentiles of the mean difference over resampled blocks."""
        means = np.empty(self.n_bootstrap)
        for start, size in _batches(self.n_bootstrap, len(sums)):
            picks = rng.integers(0, len(sums), size=(size, len(sums)))
            means[start:start + size] = sums[picks].sum(axis=1) / sizes[picks].sum(axis=1)
        low, high = np.percentile(means, [2.5, 97.5])
        return float(low), float(high)

    @staticmethod
    def _window_summary(name1: str, w1: np.ndarray, name2: str, w2: np.ndarray) -> Dict[str, Dict[str, float]]:
        ks_d = variance_ratio = float('nan')
        if len(w1) and len(w2):
            ks_d = float(stats.ks_2samp(w1, w2).statistic)
        if len(w1) > 1 and len(w2) > 1:
            var1, var2 = np.var(w1, ddof=1), np.var(w2, ddof=1)
            if var2 > 0:
                variance_ratio = float(var1 / var2)

        def summary(w: np.ndarray) -> Dict[str, float]:
            values = {'mean': float('nan'), 'median': float('nan'), 'std': 0.0, 'q25': float('nan'),
                      'q75': float('nan')}
            if len(w):
                values = {'mean': float(np.mean(w)), 'median': float(np.median(w)),
                          'std': float(np.std(w, ddof=1)) if len(w) > 1 else 0.0,
                          'q25': float(np.percentile(w, 25)), 'q75': float(np.percentile(w, 75))}
            return {**values, 'windows': int(len(w)), 'ks_d': ks_d, 'variance_ratio': variance_ratio}

        return {name1: summary(w1), name2: summary(w2)}

    # ------------------------------------------------------ per-reference tests
    def compare_quality_metrics(self, oligo_sets: List[OligoSetResult]) -> Dict[str, StatisticalTest]:
        """
        Paired comparison of per-reference metrics across oligo sets.

        Each reference sequence is one paired observation. Two sets are
        compared with the Wilcoxon signed-rank test, more with the Friedman
        test. Metrics with fewer than two references, or with no difference
        between sets, are reported as not applicable.
        """
        if len(oligo_sets) < 2:
            raise ValueError("Need at least 2 oligo sets for comparison")

        per_ref = [s.coverage_stats.get('per_reference', {}) for s in oligo_sets]
        refs = sorted(set.intersection(*(set(p) for p in per_ref))) if per_ref else []
        # Gap counts per reference use the gaps of the gap analysis (at or above
        # min_gap_size), the same definition as total_gaps and the gap-size test.
        # Gap lists without coordinates (synthetic data) fall back to the
        # per-reference run counts of the coverage statistics.
        located = all('chromosome' in g for s in oligo_sets for g in s.gap_analysis.get('gaps', []))
        gap_counts = [self._gaps_per_reference(s) for s in oligo_sets] if located else None
        source_keys = {'coverage_breadth': 'coverage_breadth', 'mean_depth': 'mean_depth',
                       'gap_count': None if located else 'gaps'}

        results: Dict[str, StatisticalTest] = {}
        for metric, key in source_keys.items():
            label = self.METRIC_LABELS[metric]
            if len(refs) < 2:
                results[metric] = _not_applicable(
                    "Wilcoxon signed-rank" if len(oligo_sets) == 2 else "Friedman",
                    f"{len(refs)} shared reference(s); paired tests need at least 2", len(refs))
                continue

            if key is None:
                matrix = np.array([[float(counts.get(r, 0)) for r in refs] for counts in gap_counts])
            else:
                matrix = np.array([[float(p[r].get(key, 0.0)) for r in refs] for p in per_ref])
            if len(oligo_sets) == 2:
                diff = matrix[0] - matrix[1]
                if np.all(diff == 0):
                    results[metric] = _not_applicable("Wilcoxon signed-rank",
                                                      f"identical {label} on every reference", len(refs))
                    continue
                stat, p = stats.wilcoxon(matrix[0], matrix[1])
                effect = _matched_rank_biserial(diff)
                # scipy drops zero differences, so n is the references that differ
                nonzero = int(np.count_nonzero(diff))
                results[metric] = self._test("Wilcoxon signed-rank", stat, p, effect, label,
                                             f"W={stat:g}, {nonzero} of {len(refs)} references differ",
                                             nonzero)
            else:
                if np.all(matrix == matrix[0]):
                    results[metric] = _not_applicable("Friedman", f"identical {label} on every reference", len(refs))
                    continue
                stat, p = stats.friedmanchisquare(*matrix)
                k, n = matrix.shape
                kendall_w = float(stat / (n * (k - 1))) if n * (k - 1) > 0 else float('nan')
                results[metric] = self._test("Friedman", stat, p, kendall_w,
                                             label, f"chi2={stat:.2f}, n={n}", n)

        self._adjust(list(results.values()))
        return results

    # -------------------------------------------------------------- gap sizes
    def analyze_gap_patterns(self, set1: OligoSetResult, set2: OligoSetResult) -> Dict[str, StatisticalTest]:
        """Compare gap size distributions between two oligo sets."""
        sizes1 = [g['length'] for g in set1.gap_analysis.get('gaps', [])]
        sizes2 = [g['length'] for g in set2.gap_analysis.get('gaps', [])]
        if len(sizes1) < 2 or len(sizes2) < 2:
            return {'gap_size_distribution': _not_applicable(
                "Mann-Whitney U (gap sizes)", "fewer than two gaps in a set", len(sizes1) + len(sizes2))}
        if _all_tied(sizes1, sizes2):
            return {'gap_size_distribution': _not_applicable(
                "Mann-Whitney U (gap sizes)", "every gap has the same length", len(sizes1) + len(sizes2))}
        stat, p = stats.mannwhitneyu(sizes1, sizes2, alternative='two-sided')
        effect = 2.0 * float(stat) / (len(sizes1) * len(sizes2)) - 1.0
        result = self._test("Mann-Whitney U (gap sizes)", stat, p, effect,
                            "gap size distributions", f"U={stat:g}", len(sizes1) + len(sizes2))
        self._adjust([result])
        return {'gap_size_distribution': result}

    # ------------------------------------------------------- per-oligo identity
    def compare_oligo_identity(self, set1: OligoSetResult, set2: OligoSetResult) -> StatisticalTest:
        """
        Mann-Whitney U test on best-hit identity per mapped bait. Baits are
        independent observations, so this is the most direct comparison of
        design quality between two sets.
        """
        def identities(oligo_set):
            table = oligo_set.per_oligo
            if table is None or len(table) == 0:
                return np.array([])
            # baits that --max-hits turned into unmapped baits are not mapped baits
            if 'multi_mapping_excluded' in table.columns:
                table = table[~table['multi_mapping_excluded'].astype(bool)]
            return table['best_identity'].to_numpy(dtype=float)

        a, b = identities(set1), identities(set2)
        if len(a) < 2 or len(b) < 2:
            return _not_applicable("Mann-Whitney U (bait identity)", "fewer than two mapped baits in a set",
                                   len(a) + len(b))
        if _all_tied(a, b):
            return _not_applicable("Mann-Whitney U (bait identity)", "identical identity for every bait",
                                   len(a) + len(b))
        stat, p = stats.mannwhitneyu(a, b, alternative='two-sided')
        effect = 2.0 * float(stat) / (len(a) * len(b)) - 1.0
        result = self._test("Mann-Whitney U (bait identity)", stat, p, effect,
                            "best-hit identity per bait", f"U={stat:g}", len(a) + len(b))
        self._adjust([result])
        return result

    # ----------------------------------------------------- multiple comparison
    def multiple_comparison_correction(self, p_values: List[float], method: Optional[str] = None) -> List[float]:
        """Adjust p-values with 'bonferroni', 'holm', 'fdr' (Benjamini-Hochberg) or 'none'."""
        method = method or self.correction_method
        p = np.asarray(p_values, dtype=float)
        if p.size == 0:
            return []
        if method == 'none':
            return p.tolist()
        if method == 'bonferroni':
            return np.minimum(p * p.size, 1.0).tolist()
        if method == 'holm':
            order = np.argsort(p)
            adjusted = np.empty_like(p)
            running = 0.0
            for rank, idx in enumerate(order):
                running = max(running, min(1.0, p[idx] * (p.size - rank)))
                adjusted[idx] = running
            return adjusted.tolist()
        if method == 'fdr':
            order = np.argsort(p)
            adjusted = np.empty_like(p)
            running = 1.0
            for rank in range(p.size - 1, -1, -1):
                idx = order[rank]
                running = min(running, p[idx] * p.size / (rank + 1))
                adjusted[idx] = min(1.0, running)
            return adjusted.tolist()
        raise ValueError(f"Unknown correction method: {method}")

    def _adjust(self, tests: List[StatisticalTest]) -> None:
        """
        Fill p_adjusted for the applicable tests in one family. Stars and the
        interpretation are rewritten from the adjusted p-value so that the
        three never disagree.
        """
        live = [t for t in tests if t.applicable]
        if not live:
            return
        for test, p_adj in zip(live, self.multiple_comparison_correction([t.p_value for t in live])):
            test.p_adjusted = p_adj
            test.significance_level = self._get_significance_level(p_adj)
            test.interpretation = self._interpret(p_adj, test.what, test.detail)

    @staticmethod
    def _gaps_per_reference(oligo_set: OligoSetResult) -> Dict[str, int]:
        counts: Dict[str, int] = {}
        for gap in oligo_set.gap_analysis.get('gaps', []):
            chrom = gap.get('chromosome')
            if chrom is not None:
                counts[chrom] = counts.get(chrom, 0) + 1
        return counts

    def _test(self, test_name: str, statistic, p_value, effect_size, what: str, detail: str,
              n: int) -> StatisticalTest:
        """Build an applicable test result; p_adjusted is filled by _adjust."""
        return StatisticalTest(test_name, float(statistic), float(p_value), float(effect_size),
                               self._get_significance_level(p_value),
                               self._interpret(p_value, what, detail), None, True, n, what, detail)

    # ----------------------------------------------------------------- helpers
    def _get_significance_level(self, p_value: float) -> str:
        """Star label for a p-value relative to the configured alpha; 'ns' above alpha."""
        if p_value is None or np.isnan(p_value):
            return 'n/a'
        for threshold, level in sorted(self.alpha_levels.items()):
            if p_value <= threshold:
                return level
        return 'ns'

    def significance_legend(self) -> str:
        """Text explaining the star labels for the configured alpha."""
        a = self.significance_level
        return (f"*** p<={a / 50:g}, ** p<={a / 5:g}, * p<={a:g}, ns p>{a:g} "
                f"(adjusted p-values, {self.correction_method})")

    def _interpret(self, p_value: float, what: str, detail: str) -> str:
        if p_value <= self.significance_level:
            return f"Difference in {what} at alpha {self.significance_level} ({detail})"
        return f"No difference in {what} at alpha {self.significance_level} ({detail})"
