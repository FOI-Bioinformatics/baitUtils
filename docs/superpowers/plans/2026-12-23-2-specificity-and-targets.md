# 0.7.0: Identity Tiers, Target Regions, Background Screen, Duplicates, Groups and tile - Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add the design checks that a bait-design toolkit is expected to provide and baitUtils lacks: coverage at several identity levels, restriction to target regions, an off-target screen against a background genome, duplicate detection, per-group summaries and candidate tiling.

**Architecture:** Each feature is a small function in an existing or new module, exposed through options on existing commands, plus one new command (`tile`). Tiers, target masks and groups build on `baitUtils/coverage_engine.py` from plan 1. All new results appear in `evaluation.json` and the text reports; the HTML report gets one table per feature.

**Tech Stack:** Python 3.10+, numpy, pandas, biopython, pytest.

**Spec:** `docs/superpowers/specs/2026-12-23-baitutils-audit.md` (findings S14-S19)

**Prerequisite:** plan 1 (0.6.0) merged. **Branch:** `specificity-targets` from `main`; one PR; version 0.7.0.

## Global Constraints

- ASCII only in source, reports, console output and docs.
- Modest scientific language; state what each number measures and what it does not (for example, in-silico identity is not capture efficiency).
- No new runtime dependencies.
- New options use kebab-case; all new options are opt-in, so default output of 0.6.0 runs is unchanged apart from added empty sections.
- Coordinates are 0-based half-open; BED input follows the same convention.
- Every new result is written to `evaluation.json` under the key named in its task.

## Review Focus

- BED or groups file naming references that are not in the reference FASTA: ignore those rows with one warning giving the count. Tests in Tasks 2 and 5.
- BED intervals that extend past the reference end or overlap each other: clip and merge, with no double counting of target bases. Test in Task 2.
- A background mapping with no hits at all (empty PSL or PAF): every bait is reported as without background hits, not as an error. Test in Task 3.
- Soft-masked (lowercase) input in `tile` and in duplicate detection: N detection and sequence comparison are case-insensitive, and output keeps the input case. Tests in Tasks 4 and 6.
- Identity tiers below what the mapper reports (for example 80 % with minimap2 `sr`): the tier is still reported, and the report states that it is a lower bound limited by mapper sensitivity. Test in Task 1.

---

### Task 1: coverage at several identity levels (evaluate)

**Files:**
- Modify: `baitUtils/coverage_engine.py` (add function)
- Modify: `baitUtils/coverage_stats.py` (keep all parsed hits that pass length and strand, filter by identity per tier)
- Modify: `baitUtils/evaluate.py` (option, mapper identity, text output), `baitUtils/report_generator.py` (table)
- Test: `tests/test_identity_tiers.py`

**Interfaces:**
- Consumes: `mappings_from_hits`, `depth_arrays`, `read_reference` (plan 1).
- Produces:
  - `breadth_by_identity(hits: Sequence[PSLHit], lengths: Dict[str, int], n_masks: Dict[str, np.ndarray], tiers: Sequence[float], min_coverage: float = 1.0) -> List[Dict[str, float]]`; one row per tier in descending order with keys `min_identity`, `hits`, `baits`, `coverage_breadth`, `coverage_breadth_non_n`, `mean_depth`.
  - `CoverageAnalyzer(..., identity_tiers: Optional[Sequence[float]] = None)`; `stats['coverage_by_identity']` holds the rows (empty list without tiers).
  - `evaluate --identity-tiers T [T ...]` (default none). With tiers, the mapper is run with `min_identity = min(args.min_identity, min(tiers))`; all other statistics still use `--min-identity`.
  - `coverage_statistics.txt` gains a section "Coverage by minimum identity" with a note: "Tiers below the mapper's sensitivity are lower bounds."

- [ ] **Step 1: Write the failing tests:**

```python
def test_tiers_on_fixture(dataset):
    # tiers 95 and 80 with min_length 100: L_00 (83.3 %) counts only at 80
    rows = breadth_by_identity(hits, lengths, n_masks, [95, 80])
    assert [r["min_identity"] for r in rows] == [95, 80]
    assert rows[0]["baits"] == 39 and rows[1]["baits"] == 40
    assert rows[0]["coverage_breadth"] == pytest.approx(100 * 4560 / 5000)

def test_main_statistics_unchanged_by_tiers(dataset, tmp_path, run_cli, fake_pblat):
    # evaluate with and without --identity-tiers 95 80: coverage_breadth and mean_depth equal
    # in evaluation.json; coverage_by_identity has 2 rows only in the second run

def test_text_report_states_lower_bound(...):
    assert "lower bounds" in (out / "coverage_statistics.txt").read_text()
```

- [ ] **Step 2: Run** `python -m pytest tests/test_identity_tiers.py -v`. Expected: FAIL (ImportError).
- [ ] **Step 3: Implement** the function, the analyzer parameter, the option and the report table (columns: minimum identity, baits, breadth %, breadth over non-N %, mean depth).
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "evaluate: coverage at several identity levels"`

### Task 2: target regions (evaluate, compare, check, fill)

**Files:**
- Modify: `baitUtils/coverage_engine.py`, `baitUtils/gap_filling_algorithm.py` (`select_baits` mask), `baitUtils/coverage_stats.py`, `baitUtils/coverage_evaluation.py`, `baitUtils/gap_filling.py`, `baitUtils/evaluate.py`, `baitUtils/compare.py`, `baitUtils/comparative_analyzer.py`
- Test: `tests/test_targets.py`

**Interfaces:**
- Consumes: plan 1 engine and `select_baits`.
- Produces:
  - `read_target_mask(bed: Path, lengths: Dict[str, int]) -> Dict[str, np.ndarray]` (bool per reference; references absent from the BED are all False; unknown references warned once with a count; intervals clipped; overlaps merged by construction)
  - `uncovered_regions(depth, min_coverage, mask: Optional[Dict[str, np.ndarray]] = None)`: positions outside the mask are not reported or counted
  - `select_baits(..., mask: Optional[Dict[str, np.ndarray]] = None)`: gain counts only positions inside the mask
  - `CoverageAnalyzer(..., target_mask=None)`; `stats['targets']` = `{target_bases, coverage_breadth, coverage_breadth_non_n, mean_depth, gap_count, gap_bases}` or `None` without targets. The quality score stays computed over whole references; the README says so.
  - Option `--targets BED` on `evaluate`, `compare`, `check`, `fill`. In `check` and `fill` it restricts uncovered regions (and therefore selection) to target bases.

- [ ] **Step 1: Write the failing tests:**

```python
def test_mask_clips_and_merges(tmp_path):
    # BED: r 0 50, r 40 120, r 180 260 (r length 200), chrZ 0 10
    m = read_target_mask(bed, {"r": 200})
    assert m["r"].sum() == 120 + 20 and "chrZ" not in m      # warning mentions 1 row

def test_targets_block_on_fixture(dataset, tmp_path):
    # target = the hole plus 100 covered bases: chrA 980 1380
    t = analyzer_with_targets.stats["targets"]
    assert t["target_bases"] == 400 and t["coverage_breadth"] == pytest.approx(25.0)
    assert t["gap_count"] == 1 and t["gap_bases"] == 300

def test_check_with_targets_reports_only_target_gaps(dataset, tmp_path, run_cli):
    # --targets chrA 0 2000 -> regions == {("chrA", 1080, 1380)}; tails not reported

def test_fill_ignores_gaps_outside_targets(...):
    # 1000 bp gap, target covers 0-500 -> selected baits all overlap 0-500
```

- [ ] **Step 2: Run** `python -m pytest tests/test_targets.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement** the mask, the analyzer block, the option on the four commands and a "Target regions" table in the evaluate report.
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "Target regions from BED for evaluate, compare, check and fill"`

### Task 3: background (off-target) screen (map, evaluate)

**Files:**
- Create: `baitUtils/background.py`
- Modify: `baitUtils/sequence_mapping.py`, `baitUtils/evaluate.py`, `baitUtils/report_generator.py`
- Test: `tests/test_background.py` (add a `fake_background_pblat` fixture in `tests/conftest.py` that writes a given PSL)

**Interfaces:**
- Consumes: `run_mapper`, `parse_alignments`, `filter_hits` from `mapping_utils`.
- Produces:
  - `screen_background(baits: Path, background: Path, mapper: str, out_dir: Path, threads: int = 1, min_identity: float = 80.0, min_length: int = 60, minimap2_preset: str = "sr") -> pd.DataFrame` with columns `oligo_id, background_hits, background_best_identity, background_best_target` for every bait in the FASTA (0 hits and NaN for baits without hits). The mapper is run with `min_identity`.
  - `map --background FASTA --background-min-identity 80 --background-min-length 60`: writes `<prefix>-background.tsv` and `<prefix>-offtarget-ids.txt` (baits with at least one passing background hit); with `--exclude-offtarget`, those baits are treated as unmapped in the mapped FASTA and ID lists.
  - `evaluate --background FASTA` (same two thresholds): `evaluation.json['background']` = `{baits_with_hits, fraction_with_hits, min_identity, min_length, mapper}` and a report table of the 20 baits with the highest background identity.
  - Help and README note that pblat needs much memory for large backgrounds and recommend `--mapper minimap2` for them.

- [ ] **Step 1: Write the failing tests:**

```python
def test_screen_counts_hits_per_bait(dataset, tmp_path, fake_background_pblat):
    # fake background PSL: A_00 two hits (99 %, 85 %), B_00 one hit 70 % (below 80)
    df = screen_background(dataset["baits"], bg, "pblat", tmp_path)
    assert len(df) == 43
    assert df.set_index("oligo_id").loc["A_00", "background_hits"] == 2
    assert df.set_index("oligo_id").loc["B_00", "background_hits"] == 0

def test_empty_background_output_is_not_an_error(...):
    # fake pblat writes a PSL header only -> all 43 rows with 0 hits

def test_map_exclude_offtarget(dataset, tmp_path, run_cli, ...):
    # A_00 listed in run-offtarget-ids.txt and absent from run-mapped-sequence-ids.txt

def test_evaluate_background_block(...):
    assert data["background"]["baits_with_hits"] == 1
    assert data["background"]["fraction_with_hits"] == pytest.approx(1 / 43)
```

- [ ] **Step 2: Run** `python -m pytest tests/test_background.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement** `screen_background` and the options.
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "Background genome screen for off-target baits in map and evaluate"`

### Task 4: duplicate baits (stats)

**Files:**
- Modify: `baitUtils/sequence_statistics.py`
- Test: `tests/test_duplicates.py`

**Interfaces:**
- Produces:
  - `find_duplicates(records: Iterable[Tuple[str, str]]) -> Dict[str, str]` in `sequence_statistics.py`: maps each duplicate bait ID to the ID of the first earlier bait with the same sequence or reverse complement, compared in upper case.
  - Column `duplicate_of` in `sequence_statistics.tsv` (empty string when unique); `summary.txt` line "Duplicate baits (identical or reverse complement): N".
  - `--remove-duplicates`: duplicates get `kept = False` and are left out of `filtered_sequences.fasta`.

- [ ] **Step 1: Write the failing tests:**

```python
def test_identical_and_revcomp_and_case():
    d = find_duplicates([("a", "ACGTTG"), ("b", "acgttg"), ("c", "CAACGT"), ("d", "GGGGGG")])
    assert d == {"b": "a", "c": "a"}

def test_stats_column_and_filter(tmp_path, run_cli):
    # FASTA with x, x_copy (same), y -> duplicate_of column ["", "x", ""];
    # with --filter --remove-duplicates, filtered FASTA IDs == ["x", "y"]
```

- [ ] **Step 2: Run** `python -m pytest tests/test_duplicates.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement** with a dict keyed by `min(seq, revcomp(seq))`.
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "stats: report and optionally remove duplicate baits"`

### Task 5: group summaries (evaluate, compare)

**Files:**
- Modify: `baitUtils/coverage_stats.py`, `baitUtils/evaluate.py`, `baitUtils/compare.py`, `baitUtils/comparative_analyzer.py`, `baitUtils/report_generator.py`
- Test: `tests/test_groups.py`

**Interfaces:**
- Produces:
  - `read_groups(path: Path, reference_ids: Iterable[str]) -> Dict[str, str]` in `coverage_stats.py`: tab-separated `reference_id<TAB>group`, `#` lines ignored; references not listed map to `"ungrouped"`; unknown IDs warned once with a count.
  - `group_summary(per_reference: Dict[str, Dict], groups: Dict[str, str]) -> Dict[str, Dict[str, float]]`: per group `n_references`, `total_bases`, `coverage_breadth` (pooled covered / total), `min_breadth`, `median_breadth`, `max_breadth`.
  - `--groups TSV` on `evaluate` and `compare`; result in `stats['groups']` and a report table.

- [ ] **Step 1: Write the failing test:**

```python
def test_group_summary_on_fixture(dataset, tmp_path):
    # groups file: chrA -> g1; chrB not listed
    s = group_summary(per_ref, read_groups(path, ["chrA", "chrB"]))
    assert s["g1"]["coverage_breadth"] == pytest.approx(88.0)        # 2640 / 3000
    assert s["ungrouped"]["n_references"] == 1
    assert s["ungrouped"]["coverage_breadth"] == pytest.approx(96.0)  # 1920 / 2000
```

- [ ] **Step 2: Run** `python -m pytest tests/test_groups.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement** the two functions and the option.
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "Per-group coverage summaries for strain panels"`

### Task 6: tile command

**Files:**
- Create: `baitUtils/tiling.py`
- Modify: `baitUtils/__main__.py` (register `tile`)
- Test: `tests/test_tiling.py`

**Interfaces:**
- Produces:
  - `tile_positions(length: int, bait_length: int, step: int) -> List[Tuple[int, int]]`: starts 0, step, 2*step, ...; when the last tile does not reach the end, one more tile anchored at `length - bait_length`; empty when `length < bait_length`.
  - `tile_fasta(input_fasta: Path, output_fasta: Path, bait_length: int = 120, step: int = 60, allow_n: bool = False) -> Dict[str, int]` returning `{"sequences", "tiles", "skipped_short", "skipped_n"}`. Tile IDs are `<record.id>_<start>_<end>` (0-based half-open, relative to the input record). Tiles containing N or n are skipped unless `allow_n`. The sequence case is kept.
  - `baitUtils tile -i FASTA -o FASTA --length 120 --step 60 --allow-n`, with `add_arguments(parser)` and `main(args)` as in the other commands. The README workflow becomes `check --uncovered_fasta ... --n_split_fasta split.fa` then `tile -i split.fa`, then `map`, then `fill`.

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
    # 240 bp record with an "n" at position 10 -> tile (0,120) skipped, (60,180)... kept
    stats = tile_fasta(fa, out, step=60)
    assert stats["skipped_n"] == 1

def test_ids_and_case_kept(tmp_path):
    # lowercase input -> output sequences lowercase; first ID "seq1_0_120"

def test_cli_tile(tmp_path, run_cli):
    run_cli(["tile", "-i", fa, "-o", out, "--length", "120", "--step", "60"])
    assert out.exists()
```

- [ ] **Step 2: Run** `python -m pytest tests/test_tiling.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement** `tiling.py` and register the command.
- [ ] **Step 4: Run** `python -m pytest tests/ -q && python -m baitUtils tile --help`. Expected: PASS; help lists the four options.
- [ ] **Step 5: Commit** `git commit -m "Add tile command for candidate baits"`

### Task 7: documentation and release 0.7.0

**Files:** `README.md` (one subsection per feature; workflow with `tile`), `CHANGELOG.md` (0.7.0, Added), `CLAUDE.md` (commands and modules: `tile`, `tiling.py`, `background.py`), `baitUtils/_version.py` (`0.7.0`).

- [ ] **Step 1:** Make the edits.
- [ ] **Step 2: Run** `python -m pytest tests/ -q && ruff check baitUtils/ && LC_ALL=C grep -nP '[^\x00-\x7F]' README.md CHANGELOG.md baitUtils/*.py`. Expected: tests pass, ruff clean, no non-ASCII output.
- [ ] **Step 3: Commit** `git commit -m "Release 0.7.0"`; ask the user before pushing and opening the PR.
