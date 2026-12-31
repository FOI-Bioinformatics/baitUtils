"""
Regression tests for map, stats, plot and command-line parsing:
pblat identity destination, BLAT milliBad, empty stats outputs, lowercase
self-alignment, numeric bait IDs, the ViennaRNA guard and abbreviations.
"""

import importlib.util
import inspect
import json
import logging
import random
import sys
import types

import numpy as np
import pytest

from baitUtils import sequence_analysis
from baitUtils.coverage_stats import CoverageAnalyzer
from baitUtils.gap_analysis import GapAnalyzer
from baitUtils.json_export import to_jsonable, tool_versions
from baitUtils.reference_analyzer import ReferenceAnalyzer
from baitUtils.report_generator import InteractiveReportGenerator
from baitUtils.mapping_utils import PSLHit, PSLParser, filter_hits
from baitUtils.sequence_analysis import SequenceAnalyzer


def psl_hit(matches, mismatches):
    size = matches + mismatches
    return PSLHit(matches=matches, mismatches=mismatches, rep_matches=0, n_count=0,
                  q_num_insert=0, q_base_insert=0, t_num_insert=0, t_base_insert=0,
                  strand="+", q_name="b", q_size=size, q_start=0, q_end=size,
                  t_name="t", t_size=1000, t_start=0, t_end=size,
                  block_sizes=[size], q_starts=[0], t_starts=[0])


def _record_pblat_args(fake_pblat, tmp_path):
    """Make the fake pblat append its arguments to a file."""
    log = tmp_path / "pblat_args.txt"
    lines = fake_pblat.read_text().split("\n")
    lines.insert(1, f"printf '%s\\n' \"$@\" >> '{log}'")
    fake_pblat.write_text("\n".join(lines))
    return log


def test_common_min_identity_does_not_break_map(dataset, tmp_path, run_cli, fake_pblat):
    log = _record_pblat_args(fake_pblat, tmp_path)
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"common": {"min_identity": 95}}))
    run_cli(["--config", config, "map", "-i", dataset["baits"], "-r", dataset["reference"],
             "-o", tmp_path / "out"])
    assert "-minIdentity=90.0" in log.read_text().split()


@pytest.mark.parametrize("spelling", ["--min-identity", "--minIdentity"])
def test_map_pblat_identity_spellings(dataset, tmp_path, run_cli, fake_pblat, spelling):
    log = _record_pblat_args(fake_pblat, tmp_path)
    run_cli(["map", "-i", dataset["baits"], "-r", dataset["reference"], "-o", tmp_path / "out",
             spelling, "85"])
    assert "-minIdentity=85.0" in log.read_text().split()


def test_map_pblat_identity_config_key(dataset, tmp_path, run_cli, fake_pblat):
    log = _record_pblat_args(fake_pblat, tmp_path)
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"map": {"pblat_min_identity": 95}}))
    run_cli(["--config", config, "map", "-i", dataset["baits"], "-r", dataset["reference"],
             "-o", tmp_path / "out", "--filter-identity", "95"])
    assert "-minIdentity=95.0" in log.read_text().split()


def test_map_identity_above_filter_identity(dataset, tmp_path, run_cli, capsys, fake_pblat):
    with pytest.raises(SystemExit) as exit_info:
        run_cli(["map", "-i", dataset["baits"], "-r", dataset["reference"], "-o", tmp_path / "out",
                 "--min-identity", "95"])
    assert exit_info.value.code == 1
    err = capsys.readouterr().err
    assert "--filter-identity (90) must be >= --min-identity (95) with pblat" in err
    assert "Traceback" not in err and "Sequence mapping failed" not in err
    assert not (tmp_path / "out").exists()


def test_minimap2_warning_names_the_option(dataset, tmp_path, run_cli, fake_minimap2, capsys):
    run_cli(["map", "-i", dataset["baits"], "-r", dataset["reference"], "-o", tmp_path / "out",
             "--mapper", "minimap2", "--min-identity", "85"])
    assert "--min-identity apply to pblat only" in capsys.readouterr().err


def test_milli_bad_truncated():
    hit = psl_hit(matches=107, mismatches=12)      # 1000 * 12 / 119 = 100.84
    assert hit.milli_bad() == 100
    assert hit.identity == pytest.approx(90.0)
    assert list(filter_hits([hit], min_identity=90))


def test_identity_equals_decimal_threshold():
    hit = psl_hit(matches=100, mismatches=20)      # milliBad 166
    assert hit.identity == 83.4
    assert list(filter_hits([hit], min_identity=83.4))


def test_hit_table_is_per_parser(dataset):
    assert not hasattr(PSLParser, "last_hit_table")
    first, second = PSLParser(), PSLParser()
    first.parse_psl_file(str(dataset["psl"]))
    assert len(first.last_hit_table) > 0
    assert second.last_hit_table is None


def _records(fasta):
    return fasta.read_text().count(">")


def test_stats_rewrites_filtered_fasta_when_nothing_passes(dataset, tmp_path, run_cli):
    out = tmp_path / "stats"
    base = ["stats", "-i", dataset["baits"], "-o", out, "-f", "--threads", "1"]
    run_cli(base)
    filtered = out / "filtered_sequences.fasta"
    assert _records(filtered) == 43
    run_cli(base + ["--min-gc", "99"])
    assert filtered.exists()
    assert _records(filtered) == 0


@pytest.mark.parametrize("threads", ["1", "2"])
def test_stats_empty_input_writes_outputs(tmp_path, run_cli, capsys, threads):
    empty = tmp_path / "empty.fa"
    empty.write_text("")
    out = tmp_path / "stats"
    run_cli(["stats", "-i", empty, "-o", out, "-f", "--threads", threads])
    table = (out / "sequence_statistics.tsv").read_text().splitlines()
    assert len(table) == 1
    header = table[0].split("\t")
    assert {"sequence_id", "gc_content", "kept", "duplicate_of"} <= set(header)
    assert "homopolymer_details" not in header
    assert "Total sequences analyzed: 0" in (out / "summary.txt").read_text()
    assert (out / "filtered_sequences.fasta").read_text() == ""
    assert "No sequences" in capsys.readouterr().err


def test_stats_header_is_the_same_with_and_without_records(dataset, tmp_path, run_cli):
    empty = tmp_path / "empty.fa"
    empty.write_text("")
    headers = []
    for name, fasta in (("a", dataset["baits"]), ("b", empty)):
        run_cli(["stats", "-i", fasta, "-o", tmp_path / name, "--threads", "1"])
        headers.append((tmp_path / name / "sequence_statistics.tsv").read_text().splitlines()[0])
    assert headers[0] == headers[1]


def test_self_alignment_case_insensitive():
    a = SequenceAnalyzer()
    s = "ACGTACGTTTGGCCAA" * 4
    assert (a.calculate_self_alignment_score(s[:32] + s[32:].lower())
            == a.calculate_self_alignment_score(s))


def test_numeric_sequence_ids_not_plotted(tmp_path, run_cli):
    table = tmp_path / "stats.tsv"
    table.write_text("sequence_id\tlength\n" + "".join(f"{i}\t{100 + i}\n" for i in range(1, 6)))
    out = tmp_path / "plots"
    run_cli(["plot", "-i", table, "-o", out])
    assert (out / "histogram_length.png").exists()
    assert not (out / "histogram_sequence_id.png").exists()


def test_vienna_loader_error_disables_energies(monkeypatch, caplog):
    def broken():
        raise AttributeError("no DNA parameters")

    fake = types.ModuleType("RNA")
    fake.params_load_DNA_Mathews2004 = broken
    monkeypatch.setitem(sys.modules, "RNA", fake)
    # A separate copy of the module: reloading the imported one would replace
    # SequenceAnalyzer for the rest of the session
    spec = importlib.util.spec_from_file_location("_sequence_analysis_copy", sequence_analysis.__file__)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert module.HAS_VIENNA_RNA is False
    assert module.SequenceAnalyzer().calculate_hairpin_dg("ACGT") == "NA"
    assert len([r for r in caplog.records if "ViennaRNA" in r.getMessage()]) == 1


def test_subcommand_abbreviation_refused(dataset, tmp_path, run_cli, capsys, fake_pblat):
    base = ["map", "-i", dataset["baits"], "-r", dataset["reference"], "-o", tmp_path / "out"]
    with pytest.raises(SystemExit) as error:
        run_cli(base + ["--filter", "95"])
    assert error.value.code == 2
    assert "unrecognized arguments" in capsys.readouterr().err
    run_cli(base + ["--filter-identity", "95"])


# ------------------------------------------- evaluate outputs and dead code


@pytest.mark.parametrize("identity_tiers", [None, [80.0]])
def test_hits_on_unknown_reference_not_counted(dataset, tmp_path, caplog, identity_tiers):
    """N-20: a hit on a reference absent from the FASTA does not make a bait mapped."""
    size = 120
    row = [size, 0, 0, 0, 0, 0, 0, 0, "+", "U_00", size, 0, size,
           "chrZ", 1000, 0, size, 1, f"{size},", "0,", "0,"]
    psl = tmp_path / "off_reference.psl"
    psl.write_text(dataset["psl"].read_text() + "\t".join(str(c) for c in row) + "\n")
    analyzer = CoverageAnalyzer(psl, dataset["reference"], oligos_file=dataset["baits"],
                                identity_tiers=identity_tiers)
    stats = analyzer.analyze()
    assert stats["mapped_oligos"] == 39
    assert stats["total_mappings"] == 39
    assert stats["strand_counts"] == {"+": 39, "-": 0}
    assert "U_00" not in set(analyzer.hit_table["oligo_id"])
    warnings = [r.getMessage() for r in caplog.records
                if r.levelno == logging.WARNING and "not in the reference" in r.getMessage()]
    assert len(warnings) == 1 and warnings[0].startswith("Skipped 1 hit ")


def test_to_jsonable_array_nan():
    assert to_jsonable(np.array([np.nan, np.inf, 1.0])) == [None, None, 1.0]
    assert to_jsonable(np.array([[-np.inf], [2.0]])) == [[None], [2.0]]


def test_tool_versions_without_bedtools():
    assert "bedtools" not in tool_versions()


def test_gap_analysis_has_no_correlation_result(dataset):
    """F-23: the unreachable correlation code and its empty result key are gone."""
    analyzer = CoverageAnalyzer(dataset["psl"], dataset["reference"])
    stats = analyzer.analyze()
    results = GapAnalyzer(stats, dataset["reference"],
                          coverage_arrays=analyzer.coverage_arrays).analyze()
    assert not [key for key in results if "correlation" in key]
    assert "reference_analysis" not in inspect.signature(GapAnalyzer.analyze).parameters


def test_correlations_not_applicable_when_all_rho_nan():
    """F-51: constant depth and breadth on every window give no rank correlation."""
    rng = random.Random(1)
    sequence = "".join(rng.choice("ACGT") for _ in range(4000))
    result = ReferenceAnalyzer("x.fa", {}, window_size=1000,
                               coverage_arrays={"r": np.ones(4000, dtype=int)},
                               reference_sequences={"r": sequence}).analyze()
    corr = result["coverage_correlations"]
    assert corr["windows"] == 4
    assert corr["applicable"] is False
    assert "constant" in corr["reason"]
    assert result["analysis_summary"]["correlations_applicable"] is False

    # the breadth by GC decile does not depend on a correlation and stays reported
    report = InteractiveReportGenerator.__new__(InteractiveReportGenerator)
    report.reference_analysis = result
    report.table_count = 0
    html = report._create_correlation_tables()
    assert "not applicable" in html
    assert "Window breadth and depth by GC decile." in html
