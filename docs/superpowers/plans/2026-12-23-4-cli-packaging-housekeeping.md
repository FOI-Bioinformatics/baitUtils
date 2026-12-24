# 0.10.0: check and fill Fixes, Remaining Audit Items, Packaging and Housekeeping - Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

> **Revised 2026-12-24 against main e63ad37** (0.7.0 tagged at cdf2407). Written on 2026-12-23 as 0.9.0 against 0.5.1. Most of its original scope shipped in 0.6.0:
> - Original Task 1 (option helper and renames): superseded. 0.6.0 spells every option in kebab-case with hidden aliases (`cli_utils.add_argument`, `cli_utils.py:26-42`), keeps the `dest` names, and aligned the defaults (`check --min-coverage` 1, check/fill `--min-identity` 90; `coverage_evaluation.py:78-85`). Aliases do not log a deprecation warning; the spec (S20) does not ask for one. Left over: N-2 and N-40, now in Task 2.
> - Original Task 2 (pytest.ini, RuntimeWarning): done. `pytest.ini` has the `[pytest]` header and no `--strict-warnings` (F-34); the suite passes with `-W error::RuntimeWarning` (456 passed, 2 skipped on 2026-12-24) and an evaluate run on the fixture emits none. Left over: the `error::RuntimeWarning` filter itself, Task 7.
> - Original Task 3 (pyproject, PyPI, bioconda): partly done. `pyproject.toml` with templates as package data exists and `setup.py` is a shim (F-37); the README installs from the release wheel. Left over: a wheel test, and PyPI publishing and a bioconda recipe, which need the user's decision (Task 7).
> - Original Task 4 (CI, CLAUDE.md, README): mostly done. CI uses `setup-python@v5`, `cache@v4` (F-70); CLAUDE.md describes pytest and the release process; evaluate logs steps 1/9 to 9/9 (`evaluate.py:219-320`). Left over: `codecov-action@v4` with `file:` (Task 7).
>
> The plan now carries the items deferred from 0.7.0 and the open items of the second audit (`docs/code_audit_2026-11.md`, phases 4 and 5 and section 4), except the N-base item, which plan 2 Task 2 takes. Status evidence: `.superpowers/sdd/plans-refresh/status.md`.

**Goal:** Close the correctness gaps left in `check` and `fill`, the smaller open findings of the second audit, the deferred 0.7.0 items, and the remaining packaging and CI work.

**Architecture:** Small, independent fixes, each with a regression test that fails on main. No new module except `tests/test_packaging.py` and `tests/test_audit2_phase4.py` / `tests/test_audit2_phase5.py` for the audit items, following `tests/test_audit2_phase1.py` to `phase3.py`.

**Tech Stack:** Python >= 3.12, numpy, argparse, setuptools (PEP 621), GitHub Actions, pytest.

**Spec:** `docs/superpowers/specs/2026-12-23-baitutils-audit.md` (S20-S24, met on main except as listed above); `docs/code_audit_2026-11.md` (N-numbers); `docs/code_audit_2026-10.md` (F-numbers).

**Prerequisite:** plan 2 (0.8.0) merged, because Tasks 1 and 5 touch `coverage_analysis.py`, `coverage_engine.py` and `select_baits` after plan 2 Task 2. Independent of plan 3. **Branch:** `housekeeping` from `main`; one PR; version 0.10.0.

## Global Constraints

- ASCII only; modest scientific language.
- Old option spellings keep working until 1.0 (hidden aliases); `dest` names do not change except `map`'s pblat identity in Task 2, which the CHANGELOG states.
- Input problems raise `cli_utils.InputError` (one line, exit 1); options use the `cli_utils` value types; figures and report changes go through `design.py`.
- CLI tests read logs from stderr with `capsys`.
- Publishing to PyPI and opening a bioconda PR are outward-facing: Task 7 prepares them only if the user confirms they are wanted, and nothing is published without the user.

## Review Focus

- `check` with an output path equal to an input (for example `--longest-uncovered-out` pointing at the reference): exit 1 before any file is written, as `fill` does. Test in Task 1.
- `--n-split-fasta` without `--uncovered-fasta` writes the split FASTA (N-18). Test in Task 1.
- A configuration file with `common.temp_dir` (used by evaluate and compare) gives no deprecation warning in `check` or `fill`. Test in Task 1.
- Gzipped PSL and PAF input give the same result as the plain files (N-3). Test in Task 1.
- A `common.min_identity` in a configuration file no longer breaks `map` (N-2). Test in Task 2.
- Reports built from a reloaded `evaluation.json` (NaN written as null) do not crash (N-61). Test in Task 4.
- Tests that emit a RuntimeWarning from baitUtils code fail, so the S22 class of warning does not return. Task 7.

---

### Task 1: check and fill: path guard, N-split export, forced warnings, config temp_dir, gz alignments - open (deferred 0.7.0 items; N-18; N-3)

**Files:**
- Modify: `baitUtils/coverage_analysis.py` (`export_uncovered_fasta` `:97-160`, `write_coverage_outputs` `:181-208`, `ForcedOligoHandler` `:163-178`; new `check_output_paths`)
- Modify: `baitUtils/gap_filling.py` (`_output_paths` `:37-49` and `check_paths` `:52-66` use the shared helper; forced warning `:136-143`)
- Modify: `baitUtils/gap_filling_algorithm.py` (`SelectionResult` `:35-42`; the forced warning in `select_baits` `:211-217`)
- Modify: `baitUtils/coverage_evaluation.py` (`run_check` `:31-63`)
- Modify: `baitUtils/cli_utils.py` (`add_argument` `:37-42`), `baitUtils/config.py` (`apply_config` `:87-134`, common values `:115`)
- Modify: `baitUtils/mapping_utils.py` (`read_psl_header` `:134-147`, `parse_psl` `:150-178`, `parse_paf` `:255-268`)
- Test: `tests/test_audit2_phase4.py`

**Interfaces:**
- Produces:
  - `check_output_paths(inputs: Iterable[Path], outputs: Iterable[Path]) -> None` in `coverage_analysis.py`: `InputError` when an output resolves to an input or to another output. `check` calls it with `--alignments`, `--reference`, `--forced-oligos` against `--coverage-out`, `--longest-uncovered-out`, `--uncovered-fasta`, `--n-split-fasta`, before reading anything; `fill.check_paths` keeps its `--baits` check and uses the helper.
  - `SequenceProcessor.export_uncovered_fasta(uncovered_regions, fasta_path, output_path: Optional[Path], n_split_path: Optional[Path] = None, ...)`; `write_coverage_outputs` calls it when either path is set (N-18).
  - `ForcedOligoHandler.without_mappings(forced: Set[str], mappings: Mappings) -> List[str]`: forced IDs, sorted, with no mapping on a reference in the FASTA. `check` and `fill` each log one warning from it, so both name the same IDs (on main, `check` counts a forced bait whose only hit is on a reference absent from the FASTA as matched, and `fill` does not).
  - `SelectionResult.forced_missing: List[str]`; `select_baits` no longer logs about forced IDs, and `run_fill` passes all forced IDs instead of `forced & candidates` (`gap_filling.py:161`).
  - `cli_utils.add_argument(..., deprecated: bool = False)` marks the action; `apply_config` does not apply `common` keys to deprecated actions (a command-specific key still applies and warns). The deprecated options (`coverage_evaluation.py:112-113`, `gap_filling.py:197-203`) set `deprecated=True`.
  - `mapping_utils._open_text(path)`: `gzip.open(path, "rt")` for names ending in `.gz`, `open(path)` otherwise; used by the three readers (N-3).

- [ ] **Step 1: Write the failing tests** in `tests/test_audit2_phase4.py`:

```python
def test_check_refuses_to_overwrite_reference(dataset, tmp_path, run_cli, capsys):
    # copy the reference to tmp_path; --longest-uncovered-out <copy> -> SystemExit 1, copy unchanged

def test_check_two_outputs_equal(dataset, tmp_path, run_cli):
    # --coverage-out x.tsv --longest-uncovered-out x.tsv -> SystemExit 1, x.tsv not created

def test_n_split_fasta_alone_is_written(dataset, tmp_path, run_cli):
    # check --n-split-fasta s.fa only -> 1 record, id "chrA_uncovered_1_split_1" (tails < 120 bp)

def test_forced_warning_once_and_same_in_check_and_fill(tmp_path, run_cli, capsys):
    # 1 kb reference chrA, baits b0..b7 tiling it, fz with its only hit on chrZ,
    # forced file b0, fz, missing
    # fill: exactly one stderr line containing "forced oligo", naming "fz, missing"
    # check: the same count (2) and IDs

def test_select_baits_reports_missing_forced_without_logging(caplog):
    r = select_baits(m, L, forced={"o000", "absent"})
    assert r.forced_missing == ["absent"] and "forced" not in caplog.text

def test_common_temp_dir_does_not_warn_in_check(dataset, tmp_path, run_cli, capsys):
    # --config {"common": {"temp_dir": "<tmp>"}} check ... -> no "--temp-dir has no effect"
    # {"check": {"temp_dir": "<tmp>"}} still warns once

def test_gzipped_alignments(dataset, tmp_path, run_cli):
    # gzip hits.psl and hits.paf; check --longest-uncovered-out on each gives the same
    # rows as on the plain file
```

- [ ] **Step 2: Run** `python -m pytest tests/test_audit2_phase4.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS (`tests/test_selection.py:98-102` reads `r.forced_missing` instead of the log).
- [ ] **Step 5: Commit** `git commit -m "check and fill: output path guard, N-split export, one forced warning, config temp_dir, gz alignments"`

### Task 2: map, stats, plot and CLI parsing - open (N-2, N-4, N-9, N-10, N-13, N-40; F-41, F-53)

**Files:**
- Modify: `baitUtils/sequence_mapping.py` (pblat identity option `:229-232`, `PBLAT_DEFAULTS` `:178`, `resolve_mapper_options` `:182-199`, `validate_identity_parameters` call `:53`, `map_sequences` call `:86-99`, `last_hit_table` use `:121`)
- Modify: `baitUtils/mapping_utils.py` (`milli_bad` `:69-91`; `PSLParser` `:488-526`)
- Modify: `baitUtils/sequence_statistics.py` (`export_results` `:213-242`, `_export_tsv` `:244-247`, `main` `:379-432`)
- Modify: `baitUtils/sequence_analysis.py` (ViennaRNA import `:19-26`; `calculate_self_alignment_score` `:134-154`)
- Modify: `baitUtils/statistical_plots.py` (`read_csv` `:40-43`)
- Modify: `baitUtils/__main__.py` (`subparsers.add_parser` `:47`)
- Test: `tests/test_audit2_phase5.py`

**Interfaces:**
- Produces:
  - N-2: `map --min-identity` (pblat `-minIdentity`) gets `dest='pblat_min_identity'`; spellings `--min-identity`, `--minIdentity` unchanged; `PBLAT_DEFAULTS` maps dests to option names so the minimap2 warning still prints `--min-identity`. Config key in the `map` section: `pblat_min_identity` (CHANGELOG, Changed).
  - N-4: `PSLHit.milli_bad` truncates to an integer as BLAT's `pslCalcMilliBad` does, so `identity` is a multiple of 0.1.
  - F-41: `PSLParser.parse_psl_file` is an instance method that sets `self.last_hit_table`; the class attribute is removed.
  - N-9: `stats` always writes `sequence_statistics.tsv` (header only when there are no records), `summary.txt`, and with `-f` `filtered_sequences.fasta` (empty when nothing passes); zero input records is a warning.
  - N-10: `calculate_self_alignment_score` upper-cases first.
  - N-13: `plot` reads `sequence_id` as text (`dtype={'sequence_id': str}`).
  - F-53: the ViennaRNA guard catches `Exception` around `RNA.params_load_DNA_Mathews2004()` and logs one warning; `HAS_VIENNA_RNA` is then False.
  - N-40: subcommand parsers use `allow_abbrev=False`, as the main parser does since N-39.

- [ ] **Step 1: Write the failing tests** in `tests/test_audit2_phase5.py`:

```python
def test_common_min_identity_does_not_break_map(dataset, tmp_path, run_cli, fake_pblat):
    # {"common": {"min_identity": 95}} map -i baits -r ref -o out -> exit 0;
    # fake pblat records its arguments: "-minIdentity=90.0"

def test_milli_bad_truncated():
    hit = psl_hit(matches=107, mismatches=12)      # 1000 * 12 / 119 = 100.84
    assert hit.identity == pytest.approx(90.0)
    assert list(filter_hits([hit], min_identity=90))

def test_hit_table_is_per_parser(dataset):
    assert not hasattr(PSLParser, "last_hit_table")

def test_stats_rewrites_filtered_fasta_when_nothing_passes(dataset, tmp_path, run_cli):
    # first run keeps 43 records; second run with --min-gc 99 -f -> filtered FASTA has 0 records

def test_stats_empty_input_writes_outputs(tmp_path, run_cli, capsys):
    # empty FASTA -> sequence_statistics.tsv (header) and summary.txt exist; warning logged

def test_self_alignment_case_insensitive():
    a = SequenceAnalyzer()
    s = "ACGTACGTTTGGCCAA" * 4
    assert a.calculate_self_alignment_score(s[:32] + s[32:].lower()) == a.calculate_self_alignment_score(s)

def test_numeric_sequence_ids_not_plotted(tmp_path, run_cli):
    # stats table with ids "1".."5" -> plot writes no histogram_sequence_id.png

def test_vienna_loader_error_disables_energies(monkeypatch):
    # fake RNA module whose params_load_DNA_Mathews2004 raises AttributeError;
    # importlib.reload(sequence_analysis) -> HAS_VIENNA_RNA is False

def test_subcommand_abbreviation_refused(dataset, tmp_path, run_cli, capsys):
    # map --filter 95 -> SystemExit 2, "unrecognized arguments"; --filter-identity 95 works
```

- [ ] **Step 2: Run** `python -m pytest tests/test_audit2_phase5.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement.** The truncation changes expected identities in `tests/test_psl.py:48`, `:57-60` and `tests/test_paf.py:38` (L_00: milliBad 166, identity 83.4 % instead of 83.33 %; the query-insert case: 72, identity 92.8 %); update them and the `tests/conftest.py:19` comment to the integer milliBad.
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "map, stats, plot: pblat identity dest, BLAT milliBad, empty outputs, case, ids, ViennaRNA guard, no abbreviations"`

### Task 3: evaluate outputs and dead code - open (N-20 evaluate part, N-37, F-23, F-51; deferred bedtools version)

**Files:**
- Modify: `baitUtils/coverage_stats.py` (`_parse_psl_file` `:125-160`)
- Modify: `baitUtils/json_export.py` (`to_jsonable` `:35-36`; `tool_versions` `:86`), `tests/test_config_logging.py:83`
- Modify: `baitUtils/gap_analysis.py` (`analyze` `:71-94`; delete `_correlate_with_reference_features`, `_calculate_gap_feature_correlation`, `_identify_feature_driven_gaps`, `_calculate_problematic_overlap`, `:473-636`)
- Modify: `baitUtils/reference_analyzer.py` (`coverage_correlations['applicable']` `:207`)
- Test: `tests/test_audit2_phase5.py`

**Interfaces:**
- Produces:
  - N-20: `CoverageAnalyzer` drops hits on references absent from the FASTA before counting `mapped_oligos`, `total_mappings` and `strand_counts`, with one warning giving the count (`check` and `fill` already do since 0.7.0).
  - N-37: `to_jsonable` converts arrays element by element, so NaN and infinity become `None`.
  - `tool_versions()` no longer reports bedtools, which no command uses since 0.7.0; `evaluation.json` and `comparison.json` lose the `versions.bedtools` key (CHANGELOG).
  - F-23: `GapAnalyzer.analyze()` takes no `reference_analysis` argument and its result has no `reference_correlations` key (no caller passes it; the code was unreachable).
  - F-51: `coverage_correlations['applicable']` is False, with a `reason`, when every rho is NaN.

- [ ] **Step 1: Write the failing tests** (append to `tests/test_audit2_phase5.py`):

```python
def test_hits_on_unknown_reference_not_counted(dataset, tmp_path):
    # fixture PSL plus one row for U_00 on chrZ -> mapped_oligos == 39, strand_counts["+"] == 39

def test_to_jsonable_array_nan():
    assert to_jsonable(np.array([np.nan, np.inf, 1.0])) == [None, None, 1.0]

def test_tool_versions_without_bedtools():
    assert "bedtools" not in tool_versions()

def test_gap_analysis_has_no_reference_correlations(dataset, ...):
    assert "reference_correlations" not in GapAnalyzer(...).analyze()

def test_correlations_not_applicable_when_all_rho_nan():
    # constant window breadth on every window -> applicable False and a reason
```

- [ ] **Step 2: Run** `python -m pytest tests/test_audit2_phase5.py -v`. Expected: the new tests FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `python -m pytest tests/ -q && grep -rn "_correlate_with_reference_features\|reference_correlations" baitUtils/ tests/`. Expected: PASS; grep prints nothing.
- [ ] **Step 5: Commit** `git commit -m "evaluate: skip hits off the reference, NaN in arrays, no bedtools version, remove dead gap correlation code"`

### Task 4: reports and figures - open (N-53 to N-61; plot colours from design.py)

**Files:**
- Modify: `baitUtils/design.py` (`fmt_bp` `:108-115`; an `escape_plotly(text)` helper)
- Modify: `baitUtils/interactive_plots.py` (`_write` `:99-101`; cumulative curve `:169-176`; gap figure `:202-245`; names in titles, legends, ticks and hover text)
- Modify: `baitUtils/coverage_viz.py` (`_draw_cumulative_depth` `:231-240`; depth histogram `:262-290`; "Depth per reference" `:305`)
- Modify: `baitUtils/report_generator.py` (Gaps tile `:209`), `baitUtils/evaluate.py` (pass `offline_plots` to `InteractivePlotter`, `:308-316`)
- Modify: `baitUtils/coverage_engine.py` (`depth_at_least`)
- Modify: `baitUtils/plotting_utils.py` (`color='blue'` `:47`, `palette="Set1"` `:62` and the other hard-coded colours)
- Test: `tests/test_reports.py`, new `tests/test_report_details.py`

**Interfaces:**
- Produces:
  - N-61: `fmt_bp` rounds to the display precision before it picks the unit, and returns `"n/a"` for `None` and NaN.
  - N-59: `depth_at_least(arrays: Iterable[np.ndarray], max_depth: int) -> np.ndarray` (percent of bases with depth >= d for d = 0..max_depth, from `np.bincount` and a reverse cumulative sum); both cumulative curves use it.
  - N-60: `InteractivePlotter(..., offline_plots: bool = False)` embeds plotly.js in `interactive_plots/*.html` when set.
  - N-58: reference and set names pass through `design.escape_plotly` before they reach Plotly text.
  - N-53: "Largest gaps" uses unique category values (`ref:start-end`) with truncated tick text; N-55: explicit `bargap=0.2` on that subplot.
  - N-54: the Gaps tile reads "N bp in gaps" (gaps at or above `--min-gap-size`).
  - N-56: the static depth histogram has an overflow bin labelled ">= upper" above the 99.5th percentile; N-57: "Depth per reference (25 longest of N)".
  - `plot` takes its colours from `design.series_color` and the sequential ramp (CLAUDE.md, "Reports and figures").

- [ ] **Step 1: Write the failing tests** in `tests/test_report_details.py`:

```python
def test_fmt_bp_rounds_before_unit():
    assert fmt_bp(999.5) == "1.0 kb" and fmt_bp(999_500) == "1.0 Mb"
    assert fmt_bp(float("nan")) == "n/a" and fmt_bp(None) == "n/a"

def test_report_from_reloaded_json(dataset, tmp_path, run_cli, fake_pblat):
    # evaluation.json reloaded (NaN -> null) and passed to InteractiveReportGenerator -> no exception

def test_depth_at_least_matches_loop():
    # random depths 0..150 on 100 kb: depth_at_least == [100 * mean(v >= d) for d in range(151)]

def test_offline_interactive_plots(dataset, tmp_path, run_cli, fake_pblat):
    # evaluate --offline-plots -> no "cdn.plot.ly" in interactive_plots/*.html

def test_names_escaped_in_plotly(...):
    # reference "chr<b>A</b>" -> figure JSON has "chr&lt;b&gt;A&lt;/b&gt;" and no "<b>A</b>"

def test_largest_gaps_unique_categories():
    # three 540 bp gaps on refs whose 18-character truncations coincide -> 3 distinct y values

def test_gaps_tile_says_in_gaps():
    # total_gap_length 300, uncovered_bases 440 -> tile text "300 bp in gaps"

def test_depth_histogram_overflow_bin_and_reference_count(...):
    # 0.4 % of bases at depth 50 -> histogram counts sum to all bases;
    # 30 references -> title "Depth per reference (25 longest of 30)"

def test_plot_uses_design_colours():
    src = Path(plotting_utils.__file__).read_text()
    assert "'blue'" not in src and '"Set1"' not in src
```

- [ ] **Step 2: Run** `python -m pytest tests/test_report_details.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "Reports and figures: rounding, escaping, offline plots, unique gap labels, design colours in plot"`

### Task 5: own-overlap span in select_baits - open (deferred 0.7.0 item)

`bait_gain` builds a multiplicity array over the whole span of a bait's blocks on a reference whenever two of its own blocks overlap there (`gap_filling_algorithm.py:173-185`, span from `_own_overlaps` `:68-87`). A bait with an overlapping pair near 0 and a third locus at 9 Mb allocates a 9 Mb array on every gain evaluation.

**Files:**
- Modify: `baitUtils/gap_filling_algorithm.py` (`_own_overlaps` `:68-87`, `bait_gain` `:173-185`)
- Test: `tests/test_selection.py`

**Interfaces:**
- Produces: `_own_overlaps(bait_maps) -> Dict[str, List[Tuple[int, int, List[Tuple[int, int]]]]]`, one entry per cluster of mutually overlapping blocks (merged span and its blocks); blocks outside clusters are counted as single blocks. Gains are unchanged.

- [ ] **Step 1: Write the failing tests:**

```python
def test_own_overlap_clusters_not_whole_span():
    maps = bait_on("chr", [(0, 120), (60, 180), (9_000_000, 9_000_120)])
    assert _own_overlaps(maps)["chr"] == [(0, 180, [(0, 120), (60, 180)])]

def test_gain_with_distant_own_locus():
    r = select_baits(m, {"chr": 10_000_000})
    assert r.gains["Z"] == 180 + 120
```

- [ ] **Step 2: Run** `python -m pytest tests/test_selection.py -v`. Expected: the first test FAILS.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS, including `test_overlapping_own_hits_*` and `test_partially_overlapping_own_hits`.
- [ ] **Step 5: Commit** `git commit -m "fill: multiplicity only over clusters of a bait's overlapping blocks"`

### Task 6: test-strength minors - open (deferred 0.7.0 item)

Assertions that pass for wrong results; the values below were measured on main e63ad37.

**Files:** `tests/test_selection.py`, `tests/test_coverage_engine.py`, `tests/test_e2e_cli.py`

- [ ] **Step 1:** Tighten:
  - `tests/test_selection.py:61` `len(r.selected) <= 19` -> `== 19`.
  - `tests/test_selection.py:70-74` (spacing 200) -> starts `== [0, 200, 400, 600, 800]` and `r.uncovered_bases == 400`.
  - `tests/test_selection.py:177-189`: keep the timing test; add `test_scaling_case_closes_every_coverable_base` with `spacing=0`, asserting `r.uncovered_bases` equals the count of positions no candidate covers (from `depth_arrays` over all candidates) and `r.stop_reason == "no_gain"`.
  - `tests/test_coverage_engine.py:37-38` membership -> `unc == {"chrA": [(1080, 1380), (2940, 3000)], "chrB": [(1920, 2000)]}`.
  - `tests/test_e2e_cli.py:165-168` membership -> `regions == {("chrA", 1080, 1380), ("chrA", 2940, 3000), ("chrB", 1920, 2000)}`.
  - `tests/test_e2e_cli.py:263` `> 0` -> `== 39`; `:277` `<= 39` -> `== 39`.
  - `tests/test_e2e_cli.py:237-238` `startswith(">")` -> `fa` has 3 records, `nfa` 1 record.
- [ ] **Step 2: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 3: Commit** `git commit -m "Tests: exact values for selection, uncovered regions and check/fill outputs"`

### Task 7: test configuration, packaging and CI - partly done on main (S21, S22, S23, S24 remainders)

**Files:**
- Modify: `pytest.ini` (`filterwarnings`: add `error::RuntimeWarning`)
- Create: `tests/test_packaging.py`
- Modify: `.github/workflows/ci.yml` (`codecov/codecov-action@v4` with `file:` -> `@v5` with `files:`, `:46-52`)
- Only if the user confirms (Step 5): `.github/workflows/release.yml` (job `pypi` after `build-and-release`: `pypa/gh-action-pypi-publish@release/v1`, `permissions: id-token: write`, environment `pypi`, tags `v*` only; release body install line), `packaging/bioconda/meta.yaml` (noarch python recipe from the PyPI sdist; run requirements as in `pyproject.toml` with `matplotlib-base`; optional tools in `about.description`; test `baitUtils --help`)

- [ ] **Step 1: Write the test:**

```python
@pytest.mark.slow
def test_wheel_contains_templates(tmp_path):
    subprocess.run([sys.executable, "-m", "build", "--wheel", "--outdir", tmp_path], check=True)
    names = zipfile.ZipFile(next(tmp_path.glob("*.whl"))).namelist()
    assert "baitUtils/templates/report.css" in names and "baitUtils/templates/report.js" in names
```

- [ ] **Step 2: Run** `python -m pytest tests/test_packaging.py -v`. Expected: PASS (`build` is in the `dev` extra); skip with a reason when `build` is not importable.
- [ ] **Step 3:** Add `error::RuntimeWarning` to `pytest.ini`; bump the codecov action. **Run** `python -m pytest tests/ -q`. Expected: PASS (measured on main: 456 passed, 2 skipped with `-W error::RuntimeWarning`).
- [ ] **Step 4: Commit** `git commit -m "Fail tests on RuntimeWarning; wheel template test; codecov action v5"`
- [ ] **Step 5: User decision (ask first):** is PyPI publishing still wanted, and a bioconda recipe? If yes: check the name with `pip index versions baitUtils`, set up a trusted publisher on PyPI, add the `pypi` job and the recipe draft, and change the README and CLAUDE.md "Releasing" lines; commit `git commit -m "PyPI publishing on tags; bioconda recipe draft"`. If no: leave this step unchecked and note it in the CHANGELOG as unchanged.

### Task 8: documentation and release 0.10.0 - open

**Files:** `CHANGELOG.md` (0.10.0: Fixed with N-numbers; Changed: `map` config key `pblat_min_identity`, no option abbreviations after the command, `versions.bedtools` removed, `GapAnalyzer.analyze` signature), `README.md` (`--n-split-fasta` alone; gz alignments), `CLAUDE.md` (deprecated options and config; test files `test_audit2_phase4.py`, `test_audit2_phase5.py`), `docs/code_audit_2026-11.md` (phase 4 and 5 marked fixed, as phases 1-3 are), `baitUtils/_version.py` (`0.10.0`).

- [ ] **Step 1:** Make the edits.
- [ ] **Step 2: Run** `python -m pytest tests/ -q && ruff check baitUtils/ --select=E9,F63,F7,F82,F401,F811,F841 && for c in stats plot map check fill evaluate compare tile; do python -m baitUtils $c --help >/dev/null || echo FAIL $c; done && LC_ALL=C grep -nP '[^\x00-\x7F]' README.md CHANGELOG.md CLAUDE.md baitUtils/*.py`. Expected: tests pass, ruff clean, no FAIL lines, no non-ASCII output.
- [ ] **Step 3: Commit** `git commit -m "Release 0.10.0"`; ask the user before pushing, opening the PR and tagging.

### Left out

- N-5 (PAF query block starts on the minus strand): nothing reads them (`mapping_utils.py:181-253`); fix when a consumer appears.
- F-48 (window repeat density above 100 %): the reported value is clipped at 100 % (`sequence_features.py:228`).
- F-50 (hard-coded 10 % homopolymer flag): the window flag ("homopolymer-rich", `reference_analyzer.py:153`, `:157`) and the run-length reason (`:229-231`) are now worded differently; a named constant would change no result.
- The `-q` overlap of S20 (`map -q` reference, `stats -q` minimum Tm): `map -q` is a hidden alias since 0.6.0 and goes with the other aliases in 1.0.
