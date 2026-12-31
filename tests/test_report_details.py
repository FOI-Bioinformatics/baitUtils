"""
Details of the reports and figures (N-53 to N-61 of docs/code_audit_2026-11.md)
and the colours of the plot command.
"""

import json
import re
from pathlib import Path
from types import SimpleNamespace

import matplotlib
import numpy as np
import pandas as pd
import pytest

from baitUtils import design, plotting_utils
from baitUtils.comparative_visualizations import ComparativeVisualizer
from baitUtils.coverage_engine import depth_at_least
from baitUtils.coverage_viz import CoverageVisualizer
from baitUtils.design import fmt_bp, fmt_depth
from baitUtils.interactive_plots import InteractivePlotter
from baitUtils.report_generator import InteractiveReportGenerator


CDN_SCRIPT = re.compile(r'<script[^>]*src="https://cdn\.plot\.ly')


def _strings(value):
    """Every string in a JSON-like value."""
    if isinstance(value, str):
        yield value
    elif isinstance(value, dict):
        for item in value.values():
            yield from _strings(item)
    elif isinstance(value, list):
        for item in value:
            yield from _strings(item)


def _gap(ref, start, length):
    return {'chromosome': ref, 'start': start, 'end': start + length, 'length': length}


def _figure_of(visualizer, method, monkeypatch):
    """The matplotlib figure a CoverageVisualizer method would have saved."""
    saved = []
    monkeypatch.setattr(visualizer, "_save", lambda fig, name: saved.append(fig))
    getattr(visualizer, method)()
    return saved[0]


# ------------------------------------------------------------------ N-61

def test_fmt_bp_rounds_before_unit():
    assert fmt_bp(999.5) == "1.0 kb" and fmt_bp(999_500) == "1.0 Mb"
    assert fmt_bp(999_500_000) == "1.0 Gb"
    assert fmt_bp(99_960) == "100 kb"
    assert fmt_bp(850) == "850 bp" and fmt_bp(12_500) == "12.5 kb"
    assert fmt_bp(float("nan")) == "n/a" and fmt_bp(None) == "n/a"


@pytest.fixture
def evaluation_record(dataset, tmp_path, run_cli, fake_pblat):
    out = tmp_path / "eval"
    run_cli(["evaluate", "-i", dataset["baits"], "-r", dataset["reference"], "-o", out])
    return json.loads((out / "evaluation.json").read_text())


def _null_floats(value):
    """The record as it would read if every measured value had been NaN (configuration kept)."""
    if isinstance(value, dict):
        return {k: (v if k in ('parameters', 'targets') else _null_floats(v)) for k, v in value.items()}
    if isinstance(value, list):
        return [_null_floats(v) for v in value]
    return None if isinstance(value, float) else value


def _build_everything(record, out_dir):
    parts = (record['coverage_stats'], record['gap_analysis'])
    quality, reference = record['quality_score'], record['reference_analysis']
    report = InteractiveReportGenerator(*parts, quality, reference, out_dir,
                                        background=record['background']).generate_report()
    visualizer = CoverageVisualizer(*parts, out_dir, dpi=50, quality_scores=quality)
    for name in ("plot_coverage_overview", "plot_depth_distribution", "plot_gap_analysis",
                 "plot_per_reference_coverage", "plot_quality_score"):
        getattr(visualizer, name)()
    plotter = InteractivePlotter(*parts, quality, reference, out_dir)
    for name in ("cumulative_depth_figure", "gap_figure", "quality_figure", "reference_figure"):
        getattr(plotter, name)()
    return report.read_text()


def test_report_from_reloaded_json(evaluation_record, tmp_path):
    out = tmp_path / "rebuilt"
    out.mkdir()
    assert "Coverage evaluation" in _build_everything(evaluation_record, out)


def test_report_from_json_with_null_values(evaluation_record, tmp_path):
    out = tmp_path / "rebuilt"
    out.mkdir()
    html = _build_everything(_null_floats(evaluation_record), out)
    assert "n/a" in html
    assert "None%" not in html and "nan bp" not in html


def test_cumulative_depth_fallback_sorts_reloaded_thresholds(tmp_path):
    """JSON keys are strings: '10' must not sort before '5'."""
    plotter = InteractivePlotter({'depth_distribution': {'1': 90.0, '5': 50.0, '10': 20.0}}, {}, {}, {}, tmp_path)
    assert list(plotter.cumulative_depth_figure().data[0].y) == [90.0, 50.0, 20.0]


# ------------------------------------------------------------------ N-59

def test_depth_at_least_matches_loop():
    rng = np.random.default_rng(1)
    arrays = [rng.integers(0, 151, 60_000), rng.integers(0, 151, 40_000)]
    values = np.concatenate(arrays)
    expected = [100.0 * np.mean(values >= d) for d in range(151)]
    assert depth_at_least(arrays, 150) == pytest.approx(expected)
    # depths above max_depth still count, and a max_depth above the data gives zeros
    assert depth_at_least(arrays, 10) == pytest.approx(expected[:11])
    assert depth_at_least([np.array([0, 2])], 4) == pytest.approx([100, 50, 50, 0, 0])
    assert depth_at_least([], 2) == pytest.approx([0, 0, 0])


@pytest.mark.parametrize("value, label", [(None, "n/a"), (float("nan"), "n/a"), (0, "0.0x"), (12.4, "12x")])
def test_fmt_depth(value, label):
    assert fmt_depth(value) == label


# ------------------------------------------------------------------ N-60

def test_offline_interactive_plots(dataset, tmp_path, run_cli, fake_pblat):
    out = tmp_path / "eval"
    run_cli(["evaluate", "-i", dataset["baits"], "-r", dataset["reference"], "-o", out, "--offline-plots"])
    pages = sorted((out / "interactive_plots").glob("*.html"))
    assert len(pages) == 4
    bundle = out / "interactive_plots" / "plotly.min.js"
    assert bundle.stat().st_size > 1_000_000
    for page in pages:
        html = page.read_text()
        assert not CDN_SCRIPT.search(html), page.name
        assert 'src="plotly.min.js"' in html, page.name
        assert len(html) < bundle.stat().st_size, page.name


def test_interactive_plots_use_the_cdn_by_default(tmp_path):
    path = InteractivePlotter({}, {}, {}, {}, tmp_path).create_detailed_gap_analysis()
    assert CDN_SCRIPT.search(Path(path).read_text())


# ------------------------------------------------------------------ N-58

def test_names_escaped_in_plotly(tmp_path):
    name = "chr<b>A</b>"
    plotter = InteractivePlotter(
        {'per_reference': {name: {'length': 1000, 'coverage_breadth': 50.0}}},
        {'gaps': [_gap(name, 100, 200)],
         'gap_features': [dict(_gap(name, 100, 200), gc_content=50.0)]},
        {},
        {'sequence_features': {name: {'length': 1000, 'gc_content': 50.0, 'repeat_content': 1.0}},
         'challenging_windows': {name: [{'start': 0, 'end': 100, 'breadth': 10.0, 'reasons': ['high GC']}]}},
        tmp_path, coverage_arrays={name: np.ones(1000)})
    for figure in (plotter.coverage_profile_figure(), plotter.gap_figure(), plotter.reference_figure()):
        strings = list(_strings(json.loads(figure.to_json())))
        assert any("chr&lt;b&gt;A&lt;/b&gt;" in s for s in strings)
        assert not any("<b>A</b>" in s for s in strings)


def test_names_escaped_in_compare_figures(tmp_path):
    ref, set_name = "chr<b>A</b>", "set<i>1</i>"
    visualizer = ComparativeVisualizer(tmp_path)
    profiles = visualizer.coverage_profiles_figure(
        [SimpleNamespace(name=set_name, coverage_arrays={ref: np.ones(100)})])
    matrix = pd.DataFrame({'Name': [set_name], 'Coverage_Breadth': [50.0]})
    metrics = visualizer.metric_comparison_figure(SimpleNamespace(generate_comparison_matrix=lambda: matrix))
    for figure in (profiles, metrics):
        strings = list(_strings(json.loads(figure.to_json())))
        assert any("set&lt;i&gt;1&lt;/i&gt;" in s for s in strings)
        assert not any("<i>1</i>" in s or "<b>A</b>" in s for s in strings)


# ------------------------------------------------------------ N-53, N-55

def test_largest_gaps_unique_categories(tmp_path):
    refs = [f"scaffold_number_000{i}" for i in range(3)]
    plotter = InteractivePlotter({}, {'gaps': [_gap(r, 100, 540) for r in refs]}, {}, {}, tmp_path)
    figure = plotter.gap_figure()
    bar = next(t for t in figure.data if t.type == "bar")
    assert len(set(bar.y)) == 3
    axis = figure.layout[figure.get_subplot(1, 2).yaxis.plotly_name]
    assert list(axis.tickvals) == list(bar.y)
    assert all(len(t.split(":")[0]) <= 18 for t in axis.ticktext)
    assert figure.layout.bargap == 0.2


# ------------------------------------------------------------------ N-54

def test_gaps_tile_says_in_gaps(tmp_path):
    report = InteractiveReportGenerator(
        {'uncovered_bases': 440}, {'total_gaps': 1, 'total_gap_length': 300, 'max_gap_size': 300},
        {}, {}, tmp_path)
    report._create_executive_summary()
    html = "".join(report.html_components)
    assert "300 bp in gaps" in html and "300 bp uncovered" not in html


# ------------------------------------------------------------ N-56, N-57

def test_depth_histogram_overflow_bin_and_reference_count(tmp_path, monkeypatch):
    arrays = {f"r{i:02d}": np.ones(1000) for i in range(30)}
    arrays["r00"][:120] = 50                      # 0.4 % of all bases
    stats = {'per_reference': {r: {'length': 1000, 'mean_depth': 1.0} for r in arrays}}
    visualizer = CoverageVisualizer(stats, {}, tmp_path, coverage_arrays=arrays)
    figure = _figure_of(visualizer, "plot_depth_distribution", monkeypatch)
    histogram, spread = figure.axes
    assert sum(p.get_height() for p in histogram.patches) == pytest.approx(100.0)
    labels = [t.get_text() for t in histogram.get_xticklabels()]
    assert labels[-1] == ">= 2"
    assert histogram.patches[-1].get_height() == pytest.approx(0.4)
    assert spread.get_title(loc="left") == "Depth per reference (25 longest of 30)"
    matplotlib.pyplot.close(figure)


# ------------------------------------------------------------------ plot

def test_plot_uses_design_colours():
    src = Path(plotting_utils.__file__).read_text()
    assert "'blue'" not in src and '"Set1"' not in src


def test_plot_histogram_colours(tmp_path, monkeypatch):
    seen = []

    def capture(*args, **kwargs):
        seen.append({matplotlib.colors.to_hex(p.get_facecolor()) for p in matplotlib.pyplot.gca().patches})

    monkeypatch.setattr(plotting_utils.plt, "savefig", capture)
    frame = pd.DataFrame({'gc': [40.0, 45.0, 50.0, 55.0], 'kept': pd.Categorical([0, 0, 1, 1])})
    generator = plotting_utils.PlotGenerator()
    generator.generate_histogram(frame, 'gc', None, str(tmp_path), 'png')
    generator.generate_histogram(frame, 'gc', 'kept', str(tmp_path), 'png')
    assert seen == [{design.series_color(0)}, {design.series_color(0), design.series_color(1)}]


def test_plot_all_types_with_colour_column(tmp_path):
    frame = pd.DataFrame({'gc': [40.0, 45.0, 50.0, 55.0, 60.0, 42.0],
                          'tm': [70.0, 72.0, 71.0, 75.0, 69.0, 73.0],
                          'kept': pd.Categorical([0, 0, 0, 1, 1, 1])})
    types = ['histogram', 'boxplot', 'scatterplot', 'violinplot', 'densityplot', 'heatmap',
             'pairplot', 'swarmplot', 'jointplot', 'boxenplot', 'pca']
    for i, colour in enumerate((None, 'kept')):
        out = tmp_path / str(i)
        out.mkdir()
        plotting_utils.StatisticalPlotter().plot_statistics(frame, ['gc', 'tm'], types, colour, str(out), 'png')
        assert len(list(out.glob("*.png"))) == 18    # 6 x 2 columns, 4 pairwise or joint, 2 PCA
