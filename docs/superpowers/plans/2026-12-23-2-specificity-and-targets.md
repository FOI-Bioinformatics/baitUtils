# 0.8.0: Identity Tiers, Target Regions, Background Screen, Duplicates, Groups and tile - Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

> **Revised 2026-12-24 against main e63ad37** (0.7.0 tagged at cdf2407). Written on 2026-12-23 as 0.7.0 against 0.5.1. None of the six features exists on main, so every task is still open; the tasks are rewritten for the 0.7.0 code (numpy coverage engine, `select_baits`, `cli_utils`, `InputError`, `design.py`). Task 2 also takes the deferred 0.7.0 item "check and fill count N bases as uncovered", because it changes the same functions. Status evidence: `.superpowers/sdd/plans-refresh/status.md`.

**Goal:** Add the design checks that a bait-design toolkit is expected to provide and baitUtils lacks: coverage at several identity levels, restriction to target regions, an off-target screen against a background genome, duplicate detection, per-group summaries and candidate tiling.

**Architecture:** Each feature is a small function in an existing or new module, exposed through options on existing commands, plus one new command (`tile`). Tiers, target masks and groups build on `baitUtils/coverage_engine.py`. New results go into `evaluation.json` (and `comparison.json` where stated), the text reports, and one HTML report table per feature built with `InteractiveReportGenerator._section` and `_table` (`baitUtils/report_generator.py:127-150`); no new figure is planned, and any figure that is added goes through `design.py`.

**Tech Stack:** Python >= 3.12, numpy, pandas, biopython, pytest.

**Spec:** `docs/superpowers/specs/2026-12-23-baitutils-audit.md` (findings S14-S19)

**Prerequisite:** 0.7.0 (released). **Branch:** `specificity-targets` from `main`; one PR; version 0.8.0. Plan 3 (0.9.0) touches `comparative_analyzer.py` and `compare.py` as well; whichever merges second rebases.

## Global Constraints

- ASCII only in source, reports, console output and docs (write non-ASCII report characters as escapes, as `interactive_plots.py` does).
- Modest scientific language; state what each number measures and what it does not (for example, in-silico identity is not capture efficiency).
- No new runtime dependencies.
- New options are kebab-case and have no alias spellings; register them with `parser.add_argument` (use `cli_utils.add_argument` only when an alias is needed). Values use the `cli_utils` types: `percent`, `positive_int`, `non_negative_int`, `positive_float`. Every new option is opt-in, so 0.7.0 runs give the same output apart from added empty sections, except the N-base change in Task 2, which the CHANGELOG lists under Changed.
- Problems with user input (unreadable or malformed BED/TSV, unknown option combinations) raise `cli_utils.InputError`; the dispatcher prints one line and exits 1. New command modules re-raise `InputError` in `main` as `coverage_evaluation.main` does (`coverage_evaluation.py:122-130`).
- Coordinates are 0-based half-open; BED input follows the same convention.
- Every new result is written to `evaluation.json` under the key named in its task; `arguments_record` picks up the new options without changes.
- CLI tests read log output from stderr with `capsys` (`caplog` does not see it; see CLAUDE.md, "Fixtures and external tools"). Tests use the `dataset`, `run_cli`, `fake_pblat` and `fake_minimap2` fixtures in `tests/conftest.py`.

## Review Focus

- BED or groups file naming references that are not in the reference FASTA: ignore those rows with one warning giving the count. Tests in Tasks 2 and 5.
- BED intervals that extend past the reference end or overlap each other: clip and merge, with no double counting of target bases. BED `track`, `browser` and `#` lines are headers; a reference called `track_1` is still read (cf. N-19). Test in Task 2.
- N bases are neither covered nor uncovered in `check` and `fill` (as in `evaluate` since phase 2 of the second audit): on a reference with an N run, `fill` can stop with `complete`. Test in Task 2.
- A background mapping with no hits at all (PSL header only, or an empty PAF from minimap2): every bait is reported as without background hits, not as an error. Test in Task 3.
- Soft-masked (lowercase) input in `tile` and in duplicate detection: N detection and sequence comparison are case-insensitive, and output keeps the input case. Tests in Tasks 4 and 6.
- Identity tiers below what the mapper reports (for example 80 % with minimap2 `sr`): the tier is still reported, and the report states that it is a lower bound limited by mapper sensitivity. Test in Task 1.

---

### Task 1: coverage at several identity levels (evaluate) - open (S17)

**Files:**
- Modify: `baitUtils/coverage_engine.py` (add `breadth_by_identity` after `uncovered_regions`, `:184-195`)
- Modify: `baitUtils/coverage_stats.py` (`CoverageAnalyzer.__init__` `:31-79`; `_parse_psl_file` `:125-160` keeps a second list of hits that pass strand and length with identity >= the lowest tier)
- Modify: `baitUtils/evaluate.py` (option in `add_arguments` `:37-192`; mapper identity in `perform_mapping` `:387-405`; `coverage_statistics.txt` in `generate_reports` `:444-470`)
- Modify: `baitUtils/report_generator.py` (one section between `_create_coverage_overview` and `_create_per_reference_section`, `:110-112`)
- Test: `tests/test_identity_tiers.py`

**Interfaces:**
- Consumes: `mappings_from_hits`, `depth_arrays` (`coverage_engine.py:83-159`); `CoverageAnalyzer.n_masks` (`coverage_stats.py:76`, filled at `:113`); `PSLHit.identity`, `aligned_length`, `strand` (`mapping_utils.py:28-96`).
- Produces:
  - `breadth_by_identity(hits: Sequence[PSLHit], lengths: Dict[str, int], n_masks: Dict[str, np.ndarray], tiers: Sequence[float], min_coverage: float = 1.0) -> List[Dict[str, float]]`; one row per tier in descending order with keys `min_identity`, `hits`, `baits`, `coverage_breadth`, `coverage_breadth_non_n`, `mean_depth`. The caller passes hits already filtered for strand, length and `--max-hits`.
  - `CoverageAnalyzer(..., identity_tiers: Optional[Sequence[float]] = None)`; `stats['coverage_by_identity']` holds the rows (empty list without tiers). Baits excluded by `--max-hits` in the main statistics are excluded in every tier.
  - `evaluate --identity-tiers T [T ...]` (`type=percent`, `nargs='+'`, default none). With tiers, the mapper is run with `min_identity = min(args.min_identity, min(tiers))`; all other statistics still use `--min-identity`.
  - `coverage_statistics.txt` gains a section "Coverage by minimum identity" with the note "Tiers below the mapper's sensitivity are lower bounds."

- [ ] **Step 1: Write the failing tests** in `tests/test_identity_tiers.py`:

```python
def test_tiers_on_fixture(dataset):
    # tiers 95 and 80, min_length 100: L_00 (identity 83.3 %) counts only at 80
    rows = breadth_by_identity(hits, lengths, n_masks, [80, 95])
    assert [r["min_identity"] for r in rows] == [95, 80]
    assert rows[0]["baits"] == 39 and rows[1]["baits"] == 40
    assert rows[0]["coverage_breadth"] == pytest.approx(100 * 4560 / 5000)
    assert rows[1]["coverage_breadth"] == pytest.approx(100 * 4560 / 5000)  # L_00 lies in covered sequence

def test_main_statistics_unchanged_by_tiers(dataset, tmp_path, run_cli, fake_pblat):
    # evaluate with and without --identity-tiers 95 80: coverage_breadth, mean_depth and
    # quality_score.overall_score equal in evaluation.json; coverage_by_identity has 2 rows
    # only in the second run and [] in the first

def test_mapper_identity_lowered_to_lowest_tier(monkeypatch, ...):
    # capture run_mapper's min_identity: 80.0 with --min-identity 90 --identity-tiers 95 80

def test_text_report_states_lower_bound(dataset, tmp_path, run_cli, fake_pblat):
    assert "lower bounds" in (out / "coverage_statistics.txt").read_text()

def test_tiers_from_config_file(tmp_path, run_cli, ...):
    # {"evaluate": {"identity_tiers": [95, 80]}} gives the same two rows (config._convert, nargs '+')
```

- [ ] **Step 2: Run** `python -m pytest tests/test_identity_tiers.py -v`. Expected: FAIL (ImportError).
- [ ] **Step 3: Implement** the function, the analyzer parameter, the option and the report table (columns: minimum identity, baits, breadth %, breadth over non-N %, mean depth; caption with the lower-bound note).
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "evaluate: coverage at several identity levels"`

### Task 2: target regions (evaluate, compare, check, fill) and N bases in check and fill - open (S18; deferred 0.7.0 item)

**Files:**
- Modify: `baitUtils/coverage_engine.py` (add `read_target_mask`, `n_masks`; extend `uncovered_regions` `:184-195`)
- Modify: `baitUtils/gap_filling_algorithm.py` (`select_baits` `:108-268`: `mapping_gains` `:167-171`, `bait_gain` `:173-185` and the uncovered count `:247` count masked positions only)
- Modify: `baitUtils/coverage_evaluation.py` (`run_check` `:31-63`; `--targets` in `add_coverage_arguments` `:66-113`, shared with fill)
- Modify: `baitUtils/gap_filling.py` (`run_fill` `:121-173`: mask for `before`, `select_baits` and `after`)
- Modify: `baitUtils/coverage_stats.py` (`CoverageAnalyzer`; targets block next to `_calculate_breadth_statistics` `:265-302`)
- Modify: `baitUtils/evaluate.py`, `baitUtils/compare.py` (option and `ComparativeAnalyzer` construction `:215-231`), `baitUtils/comparative_analyzer.py` (`__init__` `:69-115`, `_analyze_oligo_set` `:154-226`, `generate_comparison_matrix` `:228-259`), `baitUtils/report_generator.py`
- Test: `tests/test_targets.py`

**Interfaces:**
- Consumes: `find_gap_intervals(coverage_array, min_coverage, n_mask)` (`coverage_engine.py:162-181`, where `n_mask` True excludes a position); `sequence_features.encode` (`== 4` marks N, as `coverage_stats.py:113`).
- Produces:
  - `read_target_mask(bed: Path, lengths: Dict[str, int]) -> Dict[str, np.ndarray]` in `coverage_engine.py`: bool per reference, True inside a target; references absent from the BED are all False; rows on references not in `lengths` are ignored with one warning giving the count; intervals clipped to `[0, length)`; overlaps merged by construction. A row with fewer than 3 fields, non-integer coordinates or start > end raises `InputError` naming the line number.
  - `n_masks(reference: Dict[str, str]) -> Dict[str, np.ndarray]` in `coverage_engine.py` (True at N, case-insensitive); `CoverageAnalyzer._load_reference_sequences` uses it instead of its own loop.
  - `uncovered_regions(depth, min_coverage, mask: Optional[Dict[str, np.ndarray]] = None)`: `mask` True marks assessable positions; positions outside it are neither reported nor counted, and a reference missing from `mask` has none.
  - `select_baits(..., mask: Optional[Dict[str, np.ndarray]] = None)`: gain and `uncovered_bases` count only positions inside `mask`; `stop_reason` is `complete` when no masked position is below `min_coverage`.
  - `check` and `fill` always pass `mask = non-N` (and with `--targets`, `target & non-N`). This is the deferred item: N runs are no longer reported as uncovered, and they split uncovered regions, as in `evaluate`. There is no option to restore the 0.7.0 behaviour (user decision, 2026-12-25); the CHANGELOG states the change. The log line in `run_check` (`:57-61`) reports N bases separately. `--uncovered-fasta` regions then contain N only through `--extend-region`.
  - `CoverageAnalyzer(..., target_mask: Optional[Dict[str, np.ndarray]] = None)`; `stats['targets']` = `{target_bases, coverage_breadth, coverage_breadth_non_n, mean_depth, gap_count, gap_bases}` over target bases, or `None` without targets. Gap analysis, reference analysis and the quality score stay computed over whole references; the README says so.
  - Option `--targets BED` (`type=Path`) on `evaluate`, `compare`, `check`, `fill`. In `compare`, `comparison.json` `sets[i].coverage_stats.targets` and a `Target_Breadth_%` column in the comparison matrix when targets are given.

- [ ] **Step 1: Write the failing tests** in `tests/test_targets.py`:

```python
def test_mask_clips_and_merges(tmp_path, caplog):
    # BED: "track name=x", "r 0 50", "r 40 120", "r 180 260" (r length 200), "chrZ 0 10"
    m = read_target_mask(bed, {"r": 200})
    assert int(m["r"].sum()) == 120 + 20 and "chrZ" not in m      # one warning, "1 row"

def test_reference_named_track_is_read(tmp_path):
    # "track_1 0 10" with lengths {"track_1": 100} -> 10 target bases

def test_malformed_bed_is_input_error(tmp_path):
    # "r 50 10" -> InputError mentioning "line 1"

def test_targets_block_on_fixture(dataset):
    # target = the hole plus 100 covered bases: chrA 980 1380
    t = analyzer_with_targets.stats["targets"]
    assert t["target_bases"] == 400 and t["coverage_breadth"] == pytest.approx(25.0)
    assert t["gap_count"] == 1 and t["gap_bases"] == 300

def test_check_with_targets_reports_only_target_gaps(dataset, tmp_path, run_cli):
    # --targets "chrA 0 2000" -> regions == {("chrA", 1080, 1380)}; tails not reported

def test_fill_ignores_gaps_outside_targets(tmp_path):
    # 1000 bp reference, candidates every 10 bp, target 0-500 -> every selected bait
    # overlaps 0-500 and uncovered_bases == 0 with stop_reason "complete"

def test_n_run_not_uncovered_in_check(tmp_path, run_cli, capsys):
    # reference "chr": 400 bp sequence, 100 N at 150-250, hits cover 0-150 and 250-400
    # -> --longest-uncovered-out has no rows; log reports 100 N bases

def test_fill_completes_on_reference_with_n_run():
    # same reference, candidates tile 0-150 and 250-400 -> stop_reason == "complete"
    # (0.7.0 stops with "no_gain" and 100 uncovered bases)

def test_compare_targets_column(dataset, tmp_path, run_cli, fake_pblat):
    # compare --targets chrA 980 1380 -> comparison_matrix.csv has Target_Breadth_% for both sets
```

- [ ] **Step 2: Run** `python -m pytest tests/test_targets.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement** the mask functions, the `select_baits` and `uncovered_regions` parameter, the option on the four commands, and a "Target regions" table in the evaluate report.
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS; existing check and fill tests are unchanged because the fixture has no N.
- [ ] **Step 5: Commit** `git commit -m "Target regions from BED for evaluate, compare, check and fill; N bases are not uncovered in check and fill"`

### Task 3: background (off-target) screen (map, evaluate) - open (S15)

**Files:**
- Create: `baitUtils/background.py`
- Modify: `baitUtils/sequence_mapping.py` (`SequenceMappingProcessor.process_command` `:40-75`, `_write_results` `:146-158`, `add_arguments` `:201-257`; `main` `:259-266` re-raises `InputError`)
- Modify: `baitUtils/evaluate.py`, `baitUtils/report_generator.py` (constructor `:56-99` takes `background: Optional[Dict] = None`; one section)
- Modify: `tests/conftest.py` (fixture `fake_pblat_background`)
- Test: `tests/test_background.py`

**Interfaces:**
- Consumes: `run_mapper` (`mapping_utils.py:310-323`), `parse_alignments` (`:279-283`), `filter_hits` (`:363-377`).
- Produces:
  - `screen_background(baits: Path, background: Path, mapper: str, out_dir: Path, threads: int = 1, min_identity: float = 80.0, min_length: int = 60, minimap2_preset: str = "sr") -> pd.DataFrame` with columns `oligo_id, background_hits, background_best_identity, background_best_target` for every bait in the FASTA, in FASTA order (0 hits and NaN for baits without hits). The mapper is run with `min_identity`. An empty output file from a mapper that exited 0 means no hits (as `evaluate.perform_mapping`, `evaluate.py:400-402`).
  - `map --background FASTA --background-min-identity 80 --background-min-length 60` (`percent`, `non_negative_int`): writes `<prefix>-background.tsv` and `<prefix>-offtarget-ids.txt` (baits with at least one passing background hit); with `--exclude-offtarget`, those baits are treated as unmapped in the mapped FASTA and ID lists. `--exclude-offtarget` without `--background` is an `InputError`.
  - `evaluate --background FASTA` (same two thresholds): `background.tsv` in the output directory; `evaluation.json['background']` = `{baits_with_hits, fraction_with_hits, min_identity, min_length, mapper}`; a report table of the 20 baits with the highest background identity.
  - Help and README note that pblat needs much memory for large backgrounds and recommend `--mapper minimap2` for them.
  - Fixture `fake_pblat_background`: a fake pblat that writes `bg.psl` when its reference argument (`${@: -3:1}`) is the fixture's `bg.fa`, and the fixture rows otherwise (as `fake_pblat`, `conftest.py:180-201`). `bg.psl`: A_00 two rows with (matches, mismatches) (119, 1) and (102, 18), identities 99.2 % and 85.0 %; B_00 one row (84, 36), 70.0 %.

- [ ] **Step 1: Write the failing tests** in `tests/test_background.py`:

```python
def test_screen_counts_hits_per_bait(dataset, tmp_path, fake_pblat_background):
    df = screen_background(dataset["baits"], bg_fa, "pblat", tmp_path)
    assert len(df) == 43 and list(df["oligo_id"])[:2] == ["A_00", "A_01"]
    assert df.set_index("oligo_id").loc["A_00", "background_hits"] == 2
    assert df.set_index("oligo_id").loc["B_00", "background_hits"] == 0   # 70 % < 80 %

def test_empty_background_output_is_not_an_error(...):
    # fake pblat writes a psLayout header only, and fake minimap2 an empty PAF
    # -> 43 rows with 0 hits in both cases

def test_map_exclude_offtarget(dataset, tmp_path, run_cli, fake_pblat_background):
    # --prefix run: A_00 listed in run-offtarget-ids.txt and absent from run-mapped-sequence-ids.txt

def test_exclude_offtarget_needs_background(dataset, tmp_path, run_cli):
    # SystemExit code 1, one error line naming --background

def test_evaluate_background_block(dataset, tmp_path, run_cli, fake_pblat_background):
    assert data["background"]["baits_with_hits"] == 1
    assert data["background"]["fraction_with_hits"] == pytest.approx(1 / 43)
```

- [ ] **Step 2: Run** `python -m pytest tests/test_background.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement** `screen_background`, the options and the report table.
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "Background genome screen for off-target baits in map and evaluate"`

### Task 4: duplicate baits (stats) - open (S16)

**Files:**
- Modify: `baitUtils/sequence_statistics.py` (`process_sequences` `:134-170`; `_export_summary` `:279-315`; `add_arguments` `:317-377`)
- Test: `tests/test_duplicates.py`

**Interfaces:**
- Produces:
  - `find_duplicates(records: Iterable[Tuple[str, str]]) -> Dict[str, str]` in `sequence_statistics.py`: maps each duplicate bait ID to the ID of the first earlier bait with the same sequence or reverse complement, compared in upper case (key `min(seq, revcomp(seq))`, with `sequence_analysis.reverse_complement`, `sequence_analysis.py:325`).
  - Column `duplicate_of` in `sequence_statistics.tsv` (empty string when unique); `summary.txt` line "Duplicate baits (identical or reverse complement): N".
  - `stats --remove-duplicates` (`store_true`): duplicates get `kept = False` and are left out of `filtered_sequences.fasta`; it implies nothing else, so without `-f/--filter` only the column and the summary line change.

- [ ] **Step 1: Write the failing tests:**

```python
def test_identical_and_revcomp_and_case():
    d = find_duplicates([("a", "ACGTTG"), ("b", "acgttg"), ("c", "CAACGT"), ("d", "GGGGGG")])
    assert d == {"b": "a", "c": "a"}

def test_stats_column_and_filter(tmp_path, run_cli):
    # FASTA with x, x_copy (same), y -> duplicate_of column ["", "x", ""] in input order;
    # with -f --remove-duplicates, filtered FASTA IDs == ["x", "y"];
    # summary.txt contains "Duplicate baits (identical or reverse complement): 1"
```

- [ ] **Step 2: Run** `python -m pytest tests/test_duplicates.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "stats: report and optionally remove duplicate baits"`

### Task 5: group summaries (evaluate, compare) - open (S19)

**Files:**
- Modify: `baitUtils/coverage_stats.py` (two functions; per-reference statistics are built near `:340-376`), `baitUtils/evaluate.py`, `baitUtils/compare.py`, `baitUtils/comparative_analyzer.py`, `baitUtils/report_generator.py`, `baitUtils/comparative_report_generator.py`
- Test: `tests/test_groups.py`

**Interfaces:**
- Consumes: `stats['per_reference'][ref]` keys `length`, `n_bases`, `covered_bases`, `coverage_breadth_non_n`.
- Produces:
  - `read_groups(path: Path, reference_ids: Iterable[str]) -> Dict[str, str]` in `coverage_stats.py`: tab-separated `reference_id<TAB>group`, `#` lines ignored; references not listed map to `"ungrouped"`; unknown IDs ignored with one warning giving the count; a line without a tab is an `InputError` naming the line number.
  - `group_summary(per_reference: Dict[str, Dict], groups: Dict[str, str]) -> Dict[str, Dict[str, float]]`: per group `n_references`, `total_bases`, `coverage_breadth` (pooled covered / total), `coverage_breadth_non_n` (pooled), `min_breadth`, `median_breadth`, `max_breadth`.
  - `--groups TSV` (`type=Path`) on `evaluate` and `compare`; result in `stats['groups']` (`None` without the option), an evaluate report table, and in the compare report one table of pooled breadth per group (rows) and set (columns).

- [ ] **Step 1: Write the failing tests:**

```python
def test_group_summary_on_fixture(dataset, tmp_path):
    # groups file: chrA -> g1; chrB not listed
    s = group_summary(per_ref, read_groups(path, ["chrA", "chrB"]))
    assert s["g1"]["coverage_breadth"] == pytest.approx(88.0)        # 2640 / 3000
    assert s["ungrouped"]["n_references"] == 1
    assert s["ungrouped"]["coverage_breadth"] == pytest.approx(96.0)  # 1920 / 2000

def test_unknown_group_ids_warned_once(tmp_path, caplog):
    # chrZ<TAB>g2 with references chrA, chrB -> one warning mentioning "1"

def test_compare_group_table(dataset, tmp_path, run_cli, fake_pblat):
    # compare --groups ... -> comparison.json sets[i].coverage_stats.groups["g1"] present for both sets
```

- [ ] **Step 2: Run** `python -m pytest tests/test_groups.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement** the two functions, the option and the two tables.
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "Per-group coverage summaries for strain panels"`

### Task 6: tile command - open (S14)

**Files:**
- Create: `baitUtils/tiling.py`
- Modify: `baitUtils/__main__.py` (one entry in `COMMANDS`, `:23-31`), `.github/actions/test-suite/action.yml` (add `tile` to the CLI help loop, `:60`)
- Test: `tests/test_tiling.py`

**Interfaces:**
- Produces:
  - `tile_positions(length: int, bait_length: int, step: int) -> List[Tuple[int, int]]`: starts 0, step, 2*step, ...; when the last tile does not reach the end, one more tile anchored at `length - bait_length`; empty when `length < bait_length`.
  - `tile_fasta(input_fasta: Path, output_fasta: Path, bait_length: int = 120, step: int = 60, allow_n: bool = False) -> Dict[str, int]` returning `{"sequences", "tiles", "skipped_short", "skipped_n"}`. Tile IDs are `<record.id>_<start>_<end>` (0-based half-open, relative to the input record). Tiles containing N or n are skipped unless `allow_n`. The sequence case is kept. A missing input is an `InputError`; an output path equal to the input is an `InputError` before anything is written.
  - `baitUtils tile -i FASTA -o FASTA --length 120 --step 60 --allow-n` (`positive_int` for length and step), with `add_arguments(parser)` and `main(args)` (re-raises `InputError`) as in `coverage_evaluation.py`. The README workflow becomes `check --uncovered-fasta unc.fa --extend-region 60`, then `tile -i unc.fa -o candidates.fa`, then `map`, then `fill`.

- [ ] **Step 1: Write the failing tests:**

```python
def test_positions_end_anchored():
    p = tile_positions(1000, 120, 60)
    assert p[0] == (0, 120) and p[-1] == (880, 1000) and len(p) == 16

def test_positions_exact_fit():
    assert tile_positions(240, 120, 120) == [(0, 120), (120, 240)]

def test_short_sequence_skipped(tmp_path):
    assert tile_fasta(fa_with_100bp, out)["skipped_short"] == 1

def test_n_tiles_skipped_case_insensitive(tmp_path):
    # 240 bp record with an "n" at position 10; tiles (0,120), (60,180), (120,240)
    stats = tile_fasta(fa, out, step=60)
    assert stats["skipped_n"] == 1 and stats["tiles"] == 2

def test_ids_and_case_kept(tmp_path):
    # lowercase input -> output sequences lowercase; first ID "seq1_0_120"

def test_cli_tile(tmp_path, run_cli):
    # fa: one 240 bp record without N
    run_cli(["tile", "-i", fa, "-o", out, "--length", "120", "--step", "60"])
    assert out.read_text().count(">") == 3

def test_cli_tile_output_equals_input(tmp_path, run_cli, capsys):
    # SystemExit 1, input unchanged
```

- [ ] **Step 2: Run** `python -m pytest tests/test_tiling.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement** `tiling.py` and register the command.
- [ ] **Step 4: Run** `python -m pytest tests/ -q && python -m baitUtils tile --help`. Expected: PASS; help lists `--length`, `--step`, `--allow-n`, `-i`, `-o`.
- [ ] **Step 5: Commit** `git commit -m "Add tile command for candidate baits"`

### Task 7: documentation and release 0.8.0 - open

**Files:** `README.md` (one subsection per feature; `tile` in "Commands" and "Workflow"; the N-base change for check and fill), `CHANGELOG.md` (0.8.0: Added for the six features; Changed for N bases in check and fill), `CLAUDE.md` (commands and modules: `tile` -> `tiling.py`, `background.py`; `coverage_engine.py` description with masks), `baitUtils/_version.py` (`0.8.0`).

- [ ] **Step 1:** Make the edits.
- [ ] **Step 2: Run** `python -m pytest tests/ -q && ruff check baitUtils/ --select=E9,F63,F7,F82,F401,F811,F841 && LC_ALL=C grep -nP '[^\x00-\x7F]' README.md CHANGELOG.md CLAUDE.md baitUtils/*.py`. Expected: tests pass, ruff clean, no non-ASCII output.
- [ ] **Step 3: Commit** `git commit -m "Release 0.8.0"`; ask the user before pushing and opening the PR. Release as in CLAUDE.md, "Releasing" (draft GitHub release; not on PyPI).
