# 0.9.0: Consistent CLI, Packaging and Housekeeping - Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** One option naming style and consistent defaults across commands, an installable package on PyPI with a bioconda recipe ready, and the remaining housekeeping items from the audit.

**Architecture:** A small helper registers each canonical kebab-case option and hidden deprecated spellings that write to the same `dest` and warn once. Packaging moves to `pyproject.toml`. Housekeeping fixes the test configuration, a numpy warning, CI action versions and CLAUDE.md.

**Tech Stack:** Python 3.10+, argparse, setuptools (PEP 621), GitHub Actions, pytest.

**Spec:** `docs/superpowers/specs/2026-12-23-baitutils-audit.md` (findings S20-S24)

**Prerequisite:** plans 1-3 merged (this plan renames options they touch). **Branch:** `cli-packaging` from `main`; one PR; version 0.9.0.

## Global Constraints

- ASCII only; modest scientific language.
- Every old option spelling keeps working until 1.0 and logs one warning: "<old> is deprecated; use <new>".
- `dest` names do not change, so existing `--config` JSON files keep working.
- Publishing to PyPI and opening a bioconda PR are outward-facing: the plan prepares them; the user confirms before anything is published.

## Review Focus

- A config file written for 0.8 (old `dest` names) applied to 0.9: same parsed values. Test in Task 1.
- Old and new spelling of the same option on one command line: the last one wins, as argparse does, with one deprecation warning. Test in Task 1.
- `baitUtils <command> --help`: lists only canonical options; deprecated spellings are hidden. Test in Task 1.
- Installing the built wheel in a clean virtual environment: the HTML report templates are present (`report.css`, `report.js`). Test in Task 3.
- Tests that emit a RuntimeWarning from baitUtils code fail, so the S22 class of warning does not return. Test in Task 4.

---

### Task 1: option helper and renames

**Files:**
- Create: `baitUtils/cli_compat.py`
- Modify: `add_arguments` in `sequence_statistics.py`, `statistical_plots.py`, `sequence_mapping.py`, `coverage_evaluation.py`, `gap_filling.py`, `evaluate.py`, `compare.py`, `tiling.py`
- Test: `tests/test_cli_compat.py`

**Interfaces:**
- Produces: `add_option(parser, *canonical: str, deprecated: Sequence[str] = (), **kwargs) -> argparse.Action`. It adds the canonical option with `kwargs`, and each deprecated spelling as a separate argument with `help=argparse.SUPPRESS`, the same `dest`, the same `type`/`choices`/`nargs`, and an action that logs the deprecation once per process and stores the value (or `store_true` for flags).

Renames (canonical <- deprecated); `dest` unchanged:

| Command | Canonical | Deprecated |
|---|---|---|
| check, fill | `--min-coverage` | `--min_coverage` |
| check, fill | `--min-length` | `--min_length` |
| check, fill | `--min-identity` | `--min_similarity` |
| check, fill | `--forced-oligos` | `--forced_oligos` |
| check, fill | `--uncovered-length-cutoff` | `--uncovered_length_cutoff` |
| check, fill | `--coverage-out` | `--coverage_out` |
| check, fill | `--uncovered-out` | `--longest_uncovered_out` |
| check, fill | `--uncovered-fasta` | `--uncovered_fasta` |
| check, fill | `--n-split-fasta` | `--n_split_fasta` |
| check, fill | `--extend-region` | `--extend_region` |
| check, fill | `--min-oligo-length` | `--min_oligo_length` |
| fill | `--spacing` | `--spacing_distance` |
| fill | `--min-contribution` | `--min_contribution` |
| map | `-r`, `--reference` | `-q`, `--query` |
| map | `-t`, `--threads` | `-X` |
| map | `--mapper-min-identity` | `--minIdentity` |
| map | `--min-identity` | `--filterIdentity` |
| map | `--min-match` / `--min-score` / `--min-match-count` | `--minMatch` / `--minScore` / `--minMatchCount` |
| stats | `--min-gc` / `--max-gc` | `-n`, `--mingc` / `-x`, `--maxgc` |
| stats | `--min-tm` / `--max-tm` | `-q`, `--mint` / `-z`, `--maxt` |
| stats | `--max-mask` / `--no-ns` | `-K`, `--maxmask` / `-N`, `--noNs` |
| plot | `--plot-type` | `--plot_type` |
| plot, map, evaluate, compare | `-v`, `--verbose` | `-l`, `--log` |

Default changes (CHANGELOG "Changed defaults"): `check --min-coverage` 10 -> 1; `check`/`fill --min-identity` 95 -> 90 (as `map` and `evaluate`).

- [ ] **Step 1: Write the failing tests:**

```python
def test_new_and_old_spelling_same_dest(run_parse):
    assert run_parse(["check", "--min-coverage", "3", ...]).min_coverage == 3
    assert run_parse(["check", "--min_coverage", "3", ...]).min_coverage == 3

def test_deprecation_logged_once(caplog):
    run_parse(["fill", "--min_length", "90", "--min_coverage", "2", ...])
    assert caplog.text.count("--min_length is deprecated; use --min-length") == 1

def test_help_hides_deprecated(capsys):
    # baitUtils check --help: "--min-coverage" in out and "--min_coverage" not in out

def test_old_config_file_still_applies(tmp_path):
    # {"check": {"min_similarity": 97}} -> args.min_similarity == 97

def test_last_spelling_wins():
    assert run_parse(["check", "--min_coverage", "2", "--min-coverage", "5", ...]).min_coverage == 5

def test_check_defaults_harmonized():
    a = run_parse(["check", "--alignments", "x.psl", "--reference", "r.fa"])
    assert a.min_coverage == 1.0 and a.min_similarity == 90.0
```

- [ ] **Step 2: Run** `python -m pytest tests/test_cli_compat.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement** `add_option` and apply the table; update every test, README example and CI step that uses an old spelling (`grep -rn -- "--min_\|--minIdentity\|--plot_type\|-X " README.md tests/ .github/`).
- [ ] **Step 4: Run** `python -m pytest tests/ -q`. Expected: PASS with no deprecation warnings from the repository's own tests and docs.
- [ ] **Step 5: Commit** `git commit -m "Consistent kebab-case options with deprecated aliases; harmonized defaults"`

### Task 2: test configuration and the evaluate RuntimeWarning

**Files:**
- Modify: `pytest.ini`
- Modify: the module that raises the warning (found in Step 2)
- Test: `tests/test_e2e_cli.py`

- [ ] **Step 1: Fix `pytest.ini`**: header `[pytest]`; remove `-v` and the invalid `--strict-warnings` from `addopts` (keep `--tb=short --durations=10`); keep the markers; `filterwarnings` keeps the current ignores and adds `error::RuntimeWarning`.
- [ ] **Step 2: Run** `python -m pytest tests/test_e2e_cli.py -k evaluate_runs --tb=long`. Expected: FAIL with the RuntimeWarning and a traceback naming the baitUtils line (use superpowers:systematic-debugging to confirm the cause; the likely cause is a correlation or ratio on a constant or empty array).
- [ ] **Step 3: Write the failing test** that pins the case found, for example:

```python
def test_constant_feature_correlation_not_applicable():
    # all windows have the same GC -> correlation entry has rho None and reason "constant feature"
```

- [ ] **Step 4: Fix** by guarding that case and reporting it as not applicable (no `np.errstate` suppression).
- [ ] **Step 5: Run** `python -m pytest tests/ -q`. Expected: PASS with no RuntimeWarning.
- [ ] **Step 6: Commit** `git commit -m "Apply pytest.ini; fail tests on RuntimeWarning; fix evaluate divide warning"`

### Task 3: pyproject.toml, PyPI publishing and a bioconda recipe

**Files:**
- Create: `pyproject.toml` (PEP 621; setuptools backend; `dynamic = ["version"]` from `baitUtils._version.__version__`; the dependencies now in `setup.py`; `package-data` for `templates/*.css` and `templates/*.js`; entry point `baitUtils = baitUtils.__main__:main`; description "Command-line tools for evaluating and refining oligonucleotide bait sets for hybridization capture")
- Delete: `setup.py`
- Modify: `.github/workflows/release.yml` (job `pypi` after the build job: `pypa/gh-action-pypi-publish@release/v1` with `permissions: id-token: write`, environment `pypi`, runs only on tags `v*`)
- Create: `packaging/bioconda/meta.yaml` (noarch python recipe; source from the PyPI sdist; run requirements as in `pyproject.toml` with `matplotlib-base`; optional tools listed in `about.description`; test command `baitUtils --help`)
- Test: `tests/test_packaging.py`

- [ ] **Step 1: Write the failing test:**

```python
@pytest.mark.slow
def test_wheel_contains_templates(tmp_path):
    subprocess.run([sys.executable, "-m", "build", "--wheel", "--outdir", tmp_path], check=True)
    names = zipfile.ZipFile(next(tmp_path.glob("*.whl"))).namelist()
    assert "baitUtils/templates/report.css" in names and "baitUtils/templates/report.js" in names
```

- [ ] **Step 2: Run** `python -m pytest tests/test_packaging.py -v`. Expected: FAIL only if `build` is missing (add `build` to `requirements-dev.txt`) or templates are missing.
- [ ] **Step 3: Implement** the files above.
- [ ] **Step 4: Run** `python -m pytest tests/test_packaging.py -v` and, in a fresh venv, `pip install dist/*.whl && baitUtils --version`. Expected: PASS; prints `baitUtils 0.9.0`.
- [ ] **Step 5: User action (ask first):** check the PyPI name with `pip index versions baitUtils`, and set up a trusted publisher for the repository on PyPI. Without this the `pypi` job fails on the next tag.
- [ ] **Step 6: Commit** `git commit -m "Package with pyproject.toml; PyPI publishing on tags; bioconda recipe draft"`

### Task 4: CI, CLAUDE.md, README and release 0.9.0

**Files:**
- Modify: `.github/workflows/ci.yml` (`actions/setup-python@v5`, `actions/cache@v4`, `codecov/codecov-action@v5` with `files:`; install with `pip install -e .`; run `pytest -m "not slow"` in the matrix and the slow tests once in the external-tools job)
- Modify: `CLAUDE.md` (Testing: pytest commands only; remove unittest lines and the "intermediate file caching" claim; module list including `coverage_engine.py`, `tiling.py`, `background.py`, `cli_compat.py`; option style rule: kebab-case with `add_option`)
- Modify: `README.md` (all examples in canonical spelling; "Installation" with `pip install baitUtils` once published and the bioconda line marked as pending)
- Modify: `CHANGELOG.md` (0.9.0: Changed options with the full rename table, Changed defaults, Packaging)
- Modify: `baitUtils/_version.py` (`0.9.0`)

- [ ] **Step 1:** Make the edits.
- [ ] **Step 2: Run** `python -m pytest tests/ -q && ruff check baitUtils/ && for c in stats plot map check fill evaluate compare tile; do python -m baitUtils $c --help >/dev/null || echo FAIL $c; done && LC_ALL=C grep -nP '[^\x00-\x7F]' README.md CHANGELOG.md CLAUDE.md baitUtils/*.py`. Expected: tests pass, ruff clean, no FAIL lines, no non-ASCII output.
- [ ] **Step 3: Commit** `git commit -m "Release 0.9.0"`; ask the user before pushing, opening the PR and tagging.
