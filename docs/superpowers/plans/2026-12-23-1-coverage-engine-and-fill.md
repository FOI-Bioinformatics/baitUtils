# 0.6.0: One Coverage Engine and Marginal-Gain fill - Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace the bedtools coverage path in `check` and `fill` with the numpy engine used by `evaluate`, and replace the per-pass greedy selection with a lazy marginal-gain selection that credits every locus of a bait.

**Architecture:** A new module `baitUtils/coverage_engine.py` holds reference loading, hit-to-mapping conversion, depth arrays and uncovered intervals. `check`, `fill`, `CoverageAnalyzer`, `GapAnalyzer` and `ReferenceAnalyzer` all use it. `gap_filling_algorithm.select_baits` updates the per-base depth after each choice, so gains are always marginal. pybedtools and `bedtools_support.py` are removed.

**Tech Stack:** Python 3.10+, numpy, biopython, pytest. No new dependencies.

**Spec:** `docs/superpowers/specs/2026-12-23-baitutils-audit.md` (findings S1-S8)

**Branch:** `coverage-engine-fill` from `main`; one PR; version 0.6.0.

## Global Constraints

- ASCII only in source, reports, console output and docs (no emoji, use ">=").
- Modest scientific language in docs, help strings and comments.
- Python >= 3.10; no new runtime dependencies; pybedtools is removed from `setup.py` extras.
- Coordinates are 0-based half-open (BED convention) everywhere.
- New options use kebab-case (`--max-baits`, `--baits`); existing option spellings and `dest` names stay unchanged in this release (renaming is plan 4).
- Output file names and column headers of `check` and `fill` stay as in 0.5.1 unless a task says otherwise.
- Tests use pytest and the `dataset` fixture in `tests/conftest.py`; tests needing a real external binary skip when it is absent.

## Review Focus

- Alignment target names that are not in the reference FASTA (mixed assemblies): skip those hits, log one warning with the count, do not crash. Test in Task 1.
- Aligned blocks that extend past the reference length (PAF from another assembly version): clip to the reference. Test in Task 1.
- Every hit removed by the filters (identity, length, strand): `check` and `fill` exit with status 1 and a message naming the filters. Tests in Tasks 2 and 4.
- Forced oligo IDs partly or wholly absent from the alignments: some missing gives a warning with the count; none matched gives exit 1. Tests in Tasks 2 and 3.
- Non-integer `--min_coverage` (for example 1.5): a base counts as uncovered when depth < 1.5, the same in check, fill and evaluate. Test in Task 3.

---

### Task 1: coverage_engine module

**Files:**
- Create: `baitUtils/coverage_engine.py`
- Modify: `baitUtils/coverage_stats.py` (move `find_gap_intervals` out, re-export it by import so `gap_analysis.py` keeps working)
- Test: `tests/test_coverage_engine.py`

**Interfaces:**
- Consumes: `PSLHit` (`t_name`, `q_name`, `target_blocks`) from `baitUtils.mapping_utils`; `OligoMapping(oligo_id, ref_id, start, end, score=1.0, hit_id="0", blocks=None)` from `baitUtils.gap_filling_algorithm`.
- Produces:
  - `Mappings = Dict[str, List[OligoMapping]]` (ref_id to mappings sorted by start)
  - `read_reference(path: Path) -> Dict[str, str]` (one SeqIO pass; record.id to sequence)
  - `mappings_from_hits(hits: Iterable[PSLHit], lengths: Dict[str, int]) -> Mappings` (one mapping per hit; `hit_id` is the running index of the hit as a string; blocks clipped to `[0, length)`; hits whose target is not in `lengths` are skipped with one warning giving the count)
  - `depth_arrays(mappings: Iterable[OligoMapping], lengths: Dict[str, int]) -> Dict[str, np.ndarray]` (int32, one array per reference including references with no hits; built with a difference array and `np.cumsum`, not a slice loop)
  - `find_gap_intervals(coverage_array, min_coverage=1.0) -> List[Tuple[int, int]]` (moved unchanged)
  - `uncovered_regions(depth: Dict[str, np.ndarray], min_coverage: float) -> Tuple[Dict[str, List[Tuple[int, int]]], int]` (intervals with depth < min_coverage per reference, and the total base count)
  - `depth_runs(depth: np.ndarray) -> List[Tuple[int, int, int]]` (run-length `(start, end, depth)`, the same rows as `bedtools genomecov -bga` for one reference)

- [ ] **Step 1: Write the failing tests** in `tests/test_coverage_engine.py`:

```python
def test_fixture_depth_matches_hand_counts(dataset):
    lengths = {k: len(v) for k, v in read_reference(dataset["reference"]).items()}
    hits = filter_hits(parse_alignments(dataset["psl"]), min_identity=90, min_length=100)
    depth = depth_arrays(chain.from_iterable(mappings_from_hits(hits, lengths).values()), lengths)
    assert {k: int((v > 0).sum()) for k, v in depth.items()} == dataset["expected"]["covered"]
    unc, total = uncovered_regions(depth, 1)
    assert dataset["expected"]["hole"][1:] in unc["chrA"]
    assert (2940, 3000) in unc["chrA"] and (1920, 2000) in unc["chrB"]
    assert total == 3000 + 2000 - 2640 - 1920

def test_gapped_hit_leaves_target_insert_uncovered():
    # one hit with blocks (0,60) and (70,130) on a 200 bp reference
    assert depth[60:70].sum() == 0 and depth[0:60].min() == 1 and depth[70:130].min() == 1

def test_unknown_target_skipped_with_one_warning(caplog):
    # two hits on "chrZ", absent from lengths
    assert mappings == {} and "2 hits" in caplog.text
    assert len([r for r in caplog.records if r.levelname == "WARNING"]) == 1

def test_blocks_clipped_to_reference_length():
    # hit with t_end 260 on a 200 bp reference
    assert m.end == 200 and depth["r"][150:200].min() == 1

def test_depth_runs_round_trip():
    arr = np.array([0, 0, 2, 2, 1, 0], dtype=np.int32)
    assert depth_runs(arr) == [(0, 2, 0), (2, 4, 2), (4, 5, 1), (5, 6, 0)]

def test_reference_with_no_hits_is_fully_uncovered():
    assert unc["empty"] == [(0, 500)]

@pytest.mark.skipif(shutil.which("bedtools") is None, reason="requires bedtools")
def test_depth_runs_equal_bedtools_genomecov(dataset, tmp_path):
    # write a BED of all blocks and a genome file, run `bedtools genomecov -bga`,
    # compare its rows to depth_runs for chrA and chrB
```

- [ ] **Step 2: Run** `python -m pytest tests/test_coverage_engine.py -v`. Expected: FAIL with `ModuleNotFoundError: baitUtils.coverage_engine`.
- [ ] **Step 3: Implement** the interfaces above in `baitUtils/coverage_engine.py`; in `coverage_stats.py` replace the function body with `from baitUtils.coverage_engine import find_gap_intervals`.
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: all pass (the bedtools comparison skips without bedtools).
- [ ] **Step 5: Commit** `git commit -m "Add numpy coverage engine shared by all coverage commands"`

### Task 2: check on the engine

**Files:**
- Modify: `baitUtils/coverage_evaluation.py` (replace `CoverageEvaluationProcessor` body)
- Modify: `baitUtils/coverage_analysis.py` (delete `merge_uncovered_intervals`, `PSLParser`, `GenomeFileHandler`, `MappingBuilder`, `CoverageCalculator`, `CoverageAnalysisOrchestrator`, `CoverageChecker`, `ForcedOligoHandler.filter_bed_for_forced_oligos`, `SequenceLoader`; keep `write_uncovered_regions`, `SequenceProcessor`, `ForcedOligoHandler.read_forced_oligos`)
- Test: `tests/test_e2e_cli.py` (`TestCheckAndFill`: remove the `skipif` for bedtools on the check tests), `tests/test_coverage_real.py` (delete tests of removed classes; keep tests of kept functions)

**Interfaces:**
- Consumes: Task 1 functions.
- Produces: `run_check(args) -> None` in `coverage_evaluation.py`; `main(args)` calls it. Behaviour: filter hits with `filter_hits(parse_alignments(args.psl), args.min_similarity, args.min_length, strand=args.strand)`; restrict to `args.forced_oligos` when given; compute depth and uncovered regions; write `--coverage_out` from `depth_runs` with header `Reference\tStart\tEnd\tCoverage`; write `--longest_uncovered_out` with `write_uncovered_regions`; export FASTA with `SequenceProcessor.export_uncovered_fasta`, passing the sequences already loaded (add an optional `reference_seqs: Optional[Dict[str, str]] = None` parameter to it so the FASTA is not parsed twice).
- `--temp_dir` stays accepted, has no effect, and its help says "No effect since 0.6.0; removed in 1.0".

- [ ] **Step 1: Write the failing tests** in `tests/test_e2e_cli.py`:

```python
def test_check_runs_without_bedtools(dataset, tmp_path, run_cli, monkeypatch):
    monkeypatch.setitem(sys.modules, "pybedtools", None)   # import fails
    # run check as in test_check_reports_hole; same regions asserted

def test_check_coverage_out_rows(dataset, tmp_path, run_cli):
    # --coverage_out cov.tsv; first row after header is "chrA\t0\t...", depth column integer
    # sum of (end - start) over rows of each reference equals its length

def test_check_all_hits_filtered_exits(dataset, tmp_path, run_cli):
    with pytest.raises(SystemExit) as exc:
        run_cli([... "--min_similarity", "100.1" ...])   # nothing passes
    assert exc.value.code == 1

def test_check_forced_partly_missing_warns(dataset, tmp_path, run_cli, caplog):
    # forced file with A_00 and NOT_THERE -> warning "1 forced oligo(s) not found"
def test_check_forced_none_matched_exits(...):
    # forced file with only NOT_THERE -> SystemExit code 1
```

- [ ] **Step 2: Run** `python -m pytest tests/test_e2e_cli.py -k check -v`. Expected: the new tests FAIL (bedtools required or messages missing).
- [ ] **Step 3: Implement** `run_check` and delete the classes listed under Files; delete tests in `tests/test_coverage_real.py` that import removed names (`grep -n "merge_uncovered_intervals\|CoverageCalculator\|MappingBuilder\|GenomeFileHandler\|CoverageAnalysisOrchestrator\|parse_psl_to_bed" tests/`).
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: all pass with no bedtools installed (`fill` tests still skip until Task 4).
- [ ] **Step 5: Commit** `git commit -m "check: compute coverage with the numpy engine"`

### Task 3: marginal-gain selection

**Files:**
- Modify: `baitUtils/gap_filling_algorithm.py` (keep `OligoMapping`; delete `CoveragePatternAnalyzer`, `OligoScorer`, `SpacingConstraintChecker`, `GreedySelector`, `MultiPassSelector`; add `SelectionResult` and `select_baits`)
- Test: `tests/test_selection.py`

**Interfaces:**
- Consumes: `OligoMapping`, `Mappings` and `depth_arrays` from Task 1.
- Produces:

```python
@dataclass
class SelectionResult:
    selected: List[str]             # bait IDs, forced first (sorted), then in selection order
    gains: Dict[str, int]           # bait ID -> uncovered bases it closed when chosen
    forced: Set[str]
    depth: Dict[str, np.ndarray]    # final depth with all selected baits
    uncovered_bases: int
    stop_reason: str                # "complete" | "budget" | "no_gain"

def select_baits(mappings: Mappings, lengths: Dict[str, int], min_coverage: float = 1.0,
                 spacing: int = 0, min_contribution: int = 1,
                 max_baits: Optional[int] = None, forced: Iterable[str] = (),
                 sequences: Optional[Dict[str, str]] = None) -> SelectionResult
```

Definitions (document them in the docstring):
- The unit of selection is a bait (oligo ID). Choosing a bait adds depth 1 on every block of every one of its mappings.
- Gain of a bait = number of block positions, summed over its mappings, with current depth < `min_coverage`.
- Spacing: for each mapping of the bait with positive gain, the nearest selected mapping start on the same reference (forced included) must be at least `spacing` bp away; otherwise the bait is discarded for the rest of the run.
- Tie-break: larger gain, then smaller |GC - 0.5| of the first mapping's reference sequence (0 when `sequences` is None), then bait ID.
- `max_baits` counts non-forced baits only. Stop when no bait has gain >= `min_contribution` ("no_gain" or "complete" when uncovered_bases is 0) or when the budget is reached ("budget").

Lazy evaluation is valid because a bait's gain can only decrease as depth grows:

```python
heap = [(-gain0[b], gc_dist[b], b) for b in candidates if gain0[b] >= min_contribution]
heapq.heapify(heap)
while heap and (max_baits is None or n_new < max_baits):
    neg, gcd, b = heapq.heappop(heap)
    g = current_gain(b)                       # recompute from depth
    if g < min_contribution:
        continue
    if heap and g < -heap[0][0]:              # stale: push back with the fresh gain
        heapq.heappush(heap, (-g, gcd, b)); continue
    if not spacing_ok(b):
        continue
    add_depth(b); record(b, g)
```

- [ ] **Step 1: Write the failing tests** in `tests/test_selection.py` (helper `tiles(start, stop, step, length=120, ref="chr")` builds one mapping per start with IDs `o000`, `o001`, ... so that ID order equals start order and the expected picks are fixed: starts 0, 120, ..., 840, then 880):

```python
def test_single_gap_needs_nine_baits():
    m = {"chr": tiles(0, 881, 10)}                          # 89 candidates
    r = select_baits(m, {"chr": 1000}, spacing=0)
    assert len(r.selected) == 9 and r.uncovered_bases == 0 and r.stop_reason == "complete"

def test_depth_two_reaches_two_everywhere():
    r = select_baits(m, {"chr": 1000}, min_coverage=2, spacing=0)
    assert r.depth["chr"].min() >= 2 and len(r.selected) <= 19

def test_fractional_min_coverage_counts_depth_one_as_uncovered():
    r = select_baits(m, {"chr": 1000}, min_coverage=1.5, spacing=0)
    assert r.depth["chr"].min() >= 2

def test_spacing_respected():
    r = select_baits(m, {"chr": 1000}, spacing=200)
    starts = sorted(start_of(r, b) for b in r.selected)
    assert all(b - a >= 200 for a, b in zip(starts, starts[1:]))

def test_budget_stops_selection():
    r = select_baits(m, {"chr": 1000}, spacing=0, max_baits=3)
    assert len(r.selected) == 3 and r.stop_reason == "budget"
    assert all(g == 120 for g in r.gains.values())

def test_forced_baits_first_and_not_duplicated():
    r = select_baits(m, {"chr": 1000}, spacing=0, forced=["o000"])
    assert r.selected[0] == "o000" and "o000" in r.forced
    assert r.gains[r.selected[1]] == 120                    # next pick is not redundant with o0

def test_forced_ids_missing_are_reported(caplog):
    select_baits(m, {"chr": 1000}, forced=["o000", "absent"])
    assert "1 forced" in caplog.text

def test_multi_locus_bait_preferred():
    # X maps to chrA 0-120 and chrB 0-120, Y maps to chrA 0-120 only
    assert select_baits(m2, {"chrA": 120, "chrB": 120}).selected[0] == "X"

def test_min_contribution_threshold():
    # only candidate overlaps the 4 uncovered bases left
    assert select_baits(m3, lengths, min_contribution=5).selected == []

def test_input_order_does_not_change_result():
    assert select_baits(m, L).selected == select_baits(shuffled(m), L).selected

def test_scaling_audit_case_under_five_seconds():
    # 2 Mb reference, 20k random 120 bp candidates (seed 1), lengths {"chr": 2_000_000}
    t = time.perf_counter(); select_baits(m_big, {"chr": 2_000_000}, spacing=30)
    assert time.perf_counter() - t < 5.0
```

- [ ] **Step 2: Run** `python -m pytest tests/test_selection.py -v`. Expected: FAIL with `ImportError: cannot import name 'select_baits'`.
- [ ] **Step 3: Implement** `SelectionResult` and `select_baits` per the definitions; keep starts per reference in sorted lists with `bisect` for the spacing check.
- [ ] **Step 4: Run** `python -m pytest tests/test_selection.py -v`. Expected: PASS.
- [ ] **Step 5: Commit** `git commit -m "fill: lazy marginal-gain selection credited on every locus"`

### Task 4: fill on the engine and the new selection

**Files:**
- Modify: `baitUtils/gap_filling.py` (rewrite `GapFillingProcessor`; update `add_arguments`)
- Delete: `baitUtils/bedtools_support.py`
- Modify: `setup.py` (remove the `bedtools` and `all` extras)
- Test: `tests/test_e2e_cli.py` (`TestCheckAndFill`: remove remaining bedtools skips; replace `TestMissingDependencies` bedtools tests)

**Interfaces:**
- Consumes: Task 1 functions, Task 3 `select_baits` and `SelectionResult`.
- Produces, for `--output selected.txt`:
  - `selected.txt`: bait IDs sorted (unchanged)
  - `selected_mappings.tsv`: `oligo_id reference start end` for every mapping of every selected bait (all loci; changed meaning, note in CHANGELOG)
  - `selected_selection.tsv` (new): `rank oligo_id gain forced` in selection order
  - `selected.fasta` (new, only with `--baits FASTA`): sequences of the selected baits, in `selected.txt` order; IDs missing from `--baits` give a warning with the count
  - optional outputs `--coverage_out`, `--longest_uncovered_out`, `--uncovered_fasta`/`--n_split_fasta` as in `check`, from `SelectionResult.depth`
- New options: `--max-baits INT` (default none), `--baits FASTA` (default none).
- `--max_passes`, `--stall_rounds`, `--max_oligos_per_pass`, `--temp_dir`: still accepted; when given, one warning "<option> has no effect since 0.6.0 and will be removed in 1.0".
- Log at the end: selected count, forced count, uncovered bases before and after, stop reason.

- [ ] **Step 1: Write the failing tests** in `tests/test_e2e_cli.py`:

```python
def test_fill_closes_everything_coverable(dataset, tmp_path, run_cli):
    run_cli(["fill", "--alignments", dataset["psl"], "--reference", dataset["reference"],
             "--output", tmp_path / "sel.txt", "--longest_uncovered_out", tmp_path / "unc.tsv"])
    regions = read_regions(tmp_path / "unc.tsv")
    assert regions == {("chrA", 1080, 1380), ("chrA", 2940, 3000), ("chrB", 1920, 2000)}
    assert "L_00" not in ids(tmp_path / "sel.txt")            # identity 83 % < 95 %
    assert len(ids(tmp_path / "sel.txt")) <= 39

def test_fill_writes_selection_table_and_fasta(dataset, tmp_path, run_cli):
    # with --baits dataset["baits"]: sel_selection.tsv columns == ["rank","oligo_id","gain","forced"]
    # sel.fasta record IDs == sel.txt IDs; sequences equal dataset["bait_seqs"][id]

def test_fill_max_baits(dataset, tmp_path, run_cli):
    # --max-baits 5 -> 5 IDs

def test_fill_deprecated_options_warn(dataset, tmp_path, run_cli, caplog):
    # --max_passes 3 -> "has no effect since 0.6.0" in caplog.text; run succeeds

def test_fill_all_hits_filtered_exits(dataset, tmp_path, run_cli):
    # --min_similarity 100.1 -> SystemExit code 1

def test_fill_runs_without_pybedtools(dataset, tmp_path, run_cli, monkeypatch):
    monkeypatch.setitem(sys.modules, "pybedtools", None)
```

- [ ] **Step 2: Run** `python -m pytest tests/test_e2e_cli.py -k fill -v`. Expected: FAIL.
- [ ] **Step 3: Implement** the processor; delete `bedtools_support.py` and the extras; `grep -rn "bedtools" baitUtils/` returns only comments about the bedGraph format.
- [ ] **Step 4: Run** `python -m pytest tests/ -q && ruff check baitUtils/`. Expected: all pass, no skips for bedtools, ruff clean.
- [ ] **Step 5: Commit** `git commit -m "fill: numpy engine, bait budget, selection table and FASTA; drop pybedtools"`

### Task 5: one reference parse in evaluate and compare

**Files:**
- Modify: `baitUtils/coverage_stats.py` (`_compute_coverage_arrays` uses `mappings_from_hits` + `depth_arrays` on the kept hits)
- Modify: `baitUtils/gap_analysis.py`, `baitUtils/reference_analyzer.py` (constructor kwarg)
- Modify: `baitUtils/evaluate.py`, `baitUtils/comparative_analyzer.py` (pass sequences)
- Test: `tests/test_evaluate.py`

**Interfaces:**
- Consumes: Task 1.
- Produces: `GapAnalyzer(..., reference_sequences: Optional[Dict[str, str]] = None)` and `ReferenceAnalyzer(..., reference_sequences: Optional[Dict[str, str]] = None)`; when given, they do not open `reference_file`. `CoverageAnalyzer.sequences() -> Dict[str, str]` returns `{ref_id: sequence}`. `comparative_analyzer` loads the reference once in `__init__` and passes it to every set.

- [ ] **Step 1: Write the failing test** in `tests/test_evaluate.py`:

```python
def test_evaluate_reads_reference_once(dataset, tmp_path, run_cli, fake_pblat, monkeypatch):
    calls = []
    real = Bio.SeqIO.parse
    def counting(handle, fmt, *a, **k):
        calls.append(str(getattr(handle, "name", handle)))
        return real(handle, fmt, *a, **k)
    monkeypatch.setattr(Bio.SeqIO, "parse", counting)
    run_cli(["evaluate", "-i", dataset["baits"], "-r", dataset["reference"], "-o", tmp_path / "e"])
    assert calls.count(str(dataset["reference"])) == 1
```

(Patch `SeqIO.parse` in every module that imported it by name, or have modules call it through `baitUtils.coverage_engine.read_reference`, which is the preferred fix.)

- [ ] **Step 2: Run** `python -m pytest tests/test_evaluate.py -k reference_once -v`. Expected: FAIL (3 calls).
- [ ] **Step 3: Implement** the kwargs and pass `analyzer.sequences()` from `evaluate.main` and `ComparativeAnalyzer`.
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: all pass; evaluation.json numbers in existing tests unchanged.
- [ ] **Step 5: Commit** `git commit -m "Parse the reference once per evaluate and compare run"`

### Task 6: documentation and release 0.6.0

**Files:**
- Modify: `README.md` (Installation: no bedtools/pybedtools; Commands table "Needs" column; `fill` section describes marginal gain, spacing, `--max-baits`, `--baits`, the three outputs and the deprecated options)
- Modify: `CHANGELOG.md` (0.6.0: Changed - fill selection and the meaning of `_mappings.tsv`; Added - `--max-baits`, `--baits`, `_selection.tsv`; Removed - pybedtools dependency; Deprecated - the four no-op options)
- Modify: `CLAUDE.md` (module list: `coverage_engine.py`; remove `bedtools_support.py`; Testing section: pytest only)
- Modify: `.github/workflows/ci.yml` (remove the pybedtools install steps; keep bedtools in the external-tools job for the equivalence test)
- Modify: `baitUtils/_version.py` (`0.6.0`)

- [ ] **Step 1:** Make the edits above.
- [ ] **Step 2: Run** `python -m pytest tests/ -q && ruff check baitUtils/ && python -m baitUtils fill --help`. Expected: pass; help lists `--max-baits` and `--baits`.
- [ ] **Step 3: Run** `LC_ALL=C grep -nP '[^\x00-\x7F]' README.md CHANGELOG.md baitUtils/*.py`. Expected: no output.
- [ ] **Step 4: Commit** `git commit -m "Release 0.6.0: one coverage engine, marginal-gain fill"`; push the branch and open the PR (ask the user before pushing).
