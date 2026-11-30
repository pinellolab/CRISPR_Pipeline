"""Tests for bin/plot_style.py, the shared matplotlib style module.

Ported from the tests of an internal plotting module (save_figure,
add_top_labels, box_jitter_by_day), generalised from a fixed day axis to an arbitrary
group_col/order, plus new coverage for save_figure's png/pdf transparency
split, gzip threshold, categorical_palette and qq_points.

Uses the Agg backend (no display needed) and tmp_path for all file writes.
"""

import gzip
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
BIN_DIR = REPO_ROOT / "bin"
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))

from plot_style import (
    DAY_COLORS,
    LIGHT_CATEGORY_EDGE_COLOR,
    LIGHT_CATEGORY_EDGE_WIDTH,
    MIN_FONTSIZE,
    TWO_CATEGORY_COLORS,
    add_top_labels,
    assert_min_fontsize,
    bar_edge_kwargs,
    box_jitter,
    categorical_palette,
    draw_violin,
    light_first_order,
    qq_points,
    save_figure,
    scatter_edge_kwargs,
    set_style,
    text_boxes_overlap,
    violin_jitter,
)


@pytest.fixture(autouse=True)
def _reset_rc():
    """Restore default rcParams after each test so set_style() tests don't leak."""
    with matplotlib.rc_context():
        yield


# set_style


def test_set_style_values():
    set_style()
    assert MIN_FONTSIZE == 14
    assert plt.rcParams["font.size"] == MIN_FONTSIZE
    assert plt.rcParams["axes.labelsize"] == MIN_FONTSIZE
    assert plt.rcParams["axes.titlesize"] == MIN_FONTSIZE
    assert plt.rcParams["xtick.labelsize"] == MIN_FONTSIZE
    assert plt.rcParams["ytick.labelsize"] == MIN_FONTSIZE
    assert plt.rcParams["legend.fontsize"] == MIN_FONTSIZE
    assert plt.rcParams["savefig.dpi"] == 300
    assert plt.rcParams["axes.spines.top"] is False


# assert_min_fontsize


def test_assert_min_fontsize_passes_at_14pt():
    fig, ax = plt.subplots()
    ax.set_title("fine", fontsize=14)
    ax.text(0.5, 0.5, "also fine", fontsize=20)

    assert_min_fontsize(fig, 14)  # must not raise


def test_assert_min_fontsize_fails_below_14pt():
    fig, ax = plt.subplots()
    ax.set_title("too small", fontsize=8)

    with pytest.raises(AssertionError):
        assert_min_fontsize(fig, 14)


def test_assert_min_fontsize_ignores_empty_text():
    fig, ax = plt.subplots()
    ax.text(0.5, 0.5, "   ", fontsize=1)  # whitespace-only, size would fail

    assert_min_fontsize(fig, 14)  # must not raise


# text_boxes_overlap


def test_text_boxes_overlap_detects_overlapping_text():
    fig, ax = plt.subplots()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    texts = [
        ax.text(0.5, 0.5, "aaaaaaaaaa", fontsize=14),
        ax.text(0.5, 0.5, "bbbbbbbbbb", fontsize=14),
    ]
    fig.canvas.draw()

    assert text_boxes_overlap(texts) is True


def test_text_boxes_overlap_false_for_separated_text():
    fig, ax = plt.subplots()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    texts = [
        ax.text(0.05, 0.05, "a", fontsize=14),
        ax.text(0.95, 0.95, "b", fontsize=14),
    ]
    fig.canvas.draw()

    assert text_boxes_overlap(texts) is False


def test_text_boxes_overlap_single_text_is_false():
    fig, ax = plt.subplots()
    texts = [ax.text(0.5, 0.5, "solo", fontsize=14)]
    fig.canvas.draw()

    assert text_boxes_overlap(texts) is False


# add_top_labels


def test_add_top_labels_raises_ylim_to_fit_labels():
    _, ax = plt.subplots()
    ax.set_ylim(0, 1)

    texts = add_top_labels(ax, [0, 1], ["2\nn=3", "20\nn=3"], data_top=1.0, fontsize=8)

    assert [t.get_text() for t in texts] == ["2\nn=3", "20\nn=3"]
    assert ax.get_ylim()[1] > 1.0


def test_add_top_labels_default_fontsize_is_min_fontsize():
    _, ax = plt.subplots()
    ax.set_ylim(0, 1)

    texts = add_top_labels(ax, [0], ["only one"], data_top=1.0)

    assert texts[0].get_fontsize() == MIN_FONTSIZE


def test_add_top_labels_rotates_when_labels_would_overlap():
    # Many adjacent, wide labels in a panel too narrow for them side by
    # side (but wide enough once rotated): horizontal placement overlaps,
    # so add_top_labels must switch to rotated labels instead.
    set_style()
    fig, ax = plt.subplots(figsize=(7, 4))
    n = 10
    positions = list(range(n))
    labels = [f"{1740 + i}\nn={560 + i}" for i in range(n)]
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(0, 1)

    texts = add_top_labels(ax, positions, labels, data_top=1.0)

    assert all(text.get_rotation() == 90 for text in texts)
    fig.canvas.draw()
    assert text_boxes_overlap(texts) is False
    assert_min_fontsize(fig, 14)


def test_add_top_labels_does_not_rotate_when_labels_fit():
    _fig, ax = plt.subplots(figsize=(8, 5))
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylim(0, 1)

    texts = add_top_labels(ax, [0, 1], ["2\nn=3", "20\nn=3"], data_top=1.0)

    assert all(text.get_rotation() == 0 for text in texts)


# save_figure


def test_save_figure_writes_three_files(tmp_path):
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1])
    data = pd.DataFrame({"x": [0, 1], "y": [0, 1]})

    save_figure(fig, tmp_path, "s", data)

    assert (tmp_path / "s.png").exists()
    assert (tmp_path / "s.pdf").exists()
    assert (tmp_path / "s_data.tsv").exists()
    written = pd.read_csv(tmp_path / "s_data.tsv", sep="\t")
    pd.testing.assert_frame_equal(written, data)


def test_save_figure_gzips_large_data(tmp_path):
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1])
    data = pd.DataFrame({"x": np.arange(100), "y": np.arange(100)})

    result = save_figure(fig, tmp_path, "s", data, data_max_mb=0.0001)

    assert (tmp_path / "s_data.tsv.gz").exists()
    assert not (tmp_path / "s_data.tsv").exists()
    assert result == tmp_path / "s_data.tsv.gz"
    with gzip.open(tmp_path / "s_data.tsv.gz", "rt") as fh:
        written = pd.read_csv(fh, sep="\t")
    pd.testing.assert_frame_equal(written, data)


def test_save_figure_skip_when_save_false(tmp_path):
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1])
    data = pd.DataFrame({"x": [0, 1], "y": [0, 1]})

    result = save_figure(fig, tmp_path, "s", data, save=False)

    assert result is None
    assert list(tmp_path.iterdir()) == []


def test_save_figure_empty_data_raises(tmp_path):
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1])

    with pytest.raises(ValueError):
        save_figure(fig, tmp_path, "s", pd.DataFrame())

    with pytest.raises(ValueError):
        save_figure(fig, tmp_path, "s", "not a dataframe")


def test_save_figure_save_false_skips_validation(tmp_path):
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1])

    # save=False must be a true no-op, even with invalid data: no exception,
    # no files, matching the docstring ("Does nothing when save is False").
    result = save_figure(fig, tmp_path, "s", pd.DataFrame(), save=False)

    assert result is None
    assert list(tmp_path.iterdir()) == []


def test_save_figure_png_opaque_pdf_transparent(tmp_path, monkeypatch):
    # Deliberately do not call set_style() here: dpi/bbox must be explicit on
    # the fig.savefig calls, not rely on rcParams a caller may never have set.
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1])
    data = pd.DataFrame({"x": [0, 1]})
    calls = {}
    original_savefig = fig.savefig

    def spy(path, **kwargs):
        calls[pathlib.Path(path).suffix] = kwargs
        return original_savefig(path, **kwargs)

    monkeypatch.setattr(fig, "savefig", spy)

    save_figure(fig, tmp_path, "s", data)

    assert calls[".png"]["transparent"] is False
    assert calls[".png"]["facecolor"] == "white"
    assert calls[".png"]["dpi"] == 300
    assert calls[".png"]["bbox_inches"] == "tight"
    assert calls[".pdf"]["transparent"] is True
    assert calls[".pdf"]["dpi"] == 300
    assert calls[".pdf"]["bbox_inches"] == "tight"


def test_save_figure_does_not_close_figure(tmp_path):
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1])
    data = pd.DataFrame({"x": [0, 1]})

    save_figure(fig, tmp_path, "s", data)

    assert plt.fignum_exists(fig.number)


# box_jitter (generalised box_jitter_by_day: day_col -> group_col)


def test_box_jitter_annotates_median_and_n():
    set_style()
    fig, ax = plt.subplots()
    df = pd.DataFrame(
        {
            "day": ["d0", "d0", "d0", "d1", "d1", "d1"],
            "value": [1.0, 2.0, 3.0, 10.0, 20.0, 30.0],
        }
    )

    plotted = box_jitter(
        ax,
        df,
        value_col="value",
        group_col="day",
        order=["d0", "d1"],
        palette=DAY_COLORS,
    )

    texts = [t.get_text() for t in ax.texts]
    assert "2\nn=3" in texts
    assert "20\nn=3" in texts
    assert sorted(plotted["day"].unique()) == ["d0", "d1"]
    assert len(plotted) == 6
    fig.canvas.draw()
    assert_min_fontsize(fig, 14)


def test_box_jitter_handles_missing_group():
    df = pd.DataFrame(
        {
            "day": ["d0", "d0", "d2"],
            "value": [1.0, 2.0, 5.0],
        }
    )
    order = ["d0", "d1", "d2", "d3"]
    _, ax = plt.subplots()

    plotted = box_jitter(
        ax, df, value_col="value", group_col="day", order=order, palette=DAY_COLORS
    )

    assert sorted(plotted["day"].unique()) == ["d0", "d2"]
    # all four days get a tick even though d1 and d3 have no data
    assert len(ax.get_xticks()) == len(order)
    assert [label.get_text() for label in ax.get_xticklabels()] == order
    # only d0 and d2 have data, so only two annotations are drawn
    texts = [t.get_text() for t in ax.texts]
    assert len(texts) == 2


def test_box_jitter_all_empty_returns_empty_frame():
    df = pd.DataFrame({"day": [], "value": []})
    _, ax = plt.subplots()

    plotted = box_jitter(
        ax,
        df,
        value_col="value",
        group_col="day",
        order=["d0", "d1"],
        palette=DAY_COLORS,
    )

    assert plotted.empty
    assert list(plotted.columns) == ["day", "value"]


# draw_violin (public, so pysceptre_plots.py can share it)


def test_draw_violin_both_sides_is_symmetric_and_returns_median():
    rng = np.random.default_rng(0)
    values = rng.normal(loc=5.0, size=200)
    _, ax = plt.subplots()

    median = draw_violin(ax, values, pos=0, color="gray", side="both")

    assert median == pytest.approx(np.median(values), rel=1e-6)
    # A full violin's fill spans both sides of pos: some vertices left of
    # pos, some right.
    paths = [c.get_paths()[0] for c in ax.collections]
    x_values = np.concatenate([path.vertices[:, 0] for path in paths])
    assert x_values.min() < 0 < x_values.max()


def test_draw_violin_left_side_only_fills_left_of_pos():
    rng = np.random.default_rng(0)
    values = rng.normal(loc=5.0, size=200)
    _, ax = plt.subplots()

    draw_violin(ax, values, pos=0, color="gray", side="left")

    paths = [c.get_paths()[0] for c in ax.collections]
    x_values = np.concatenate([path.vertices[:, 0] for path in paths])
    # The half violin's body never extends to the right of pos (0).
    assert x_values.max() <= 1e-9


# violin_jitter (generalised _violins_by_day / draw_violin)


def test_violin_jitter_returns_tidy_data():
    set_style()
    rng = np.random.default_rng(0)
    df = pd.DataFrame(
        {
            "day": ["d0"] * 20 + ["d1"] * 20,
            "value": np.concatenate([rng.normal(size=20), rng.normal(10, size=20)]),
        }
    )
    fig, ax = plt.subplots()

    plotted = violin_jitter(
        ax,
        df,
        value_col="value",
        group_col="day",
        order=["d0", "d1"],
        palette=DAY_COLORS,
    )

    assert sorted(plotted["day"].unique()) == ["d0", "d1"]
    assert len(plotted) == 40
    assert len(ax.collections) > 0
    texts = [t.get_text() for t in ax.texts]
    assert len(texts) == 2
    fig.canvas.draw()
    assert_min_fontsize(fig, 14)


def test_violin_jitter_annotate_false_skips_labels():
    rng = np.random.default_rng(0)
    df = pd.DataFrame(
        {
            "day": ["d0"] * 20 + ["d1"] * 20,
            "value": np.concatenate([rng.normal(size=20), rng.normal(10, size=20)]),
        }
    )
    _, ax = plt.subplots()

    plotted = violin_jitter(
        ax,
        df,
        value_col="value",
        group_col="day",
        order=["d0", "d1"],
        palette=DAY_COLORS,
        annotate=False,
    )

    assert sorted(plotted["day"].unique()) == ["d0", "d1"]
    assert [t.get_text() for t in ax.texts] == []


def test_violin_jitter_subsamples_points():
    rng = np.random.default_rng(0)
    df = pd.DataFrame({"day": ["d0"] * 5000, "value": rng.normal(size=5000)})
    _, ax = plt.subplots()

    plotted = violin_jitter(
        ax,
        df,
        value_col="value",
        group_col="day",
        order=["d0"],
        palette=DAY_COLORS,
        max_points=3000,
    )

    # all 5000 values are returned (the raw data), but only max_points are drawn
    assert len(plotted) == 5000
    scatter_sizes = [
        c.get_offsets().shape[0] for c in ax.collections if hasattr(c, "get_offsets")
    ]
    assert max(scatter_sizes) <= 3000


def test_violin_jitter_empty_df_no_crash():
    df = pd.DataFrame({"day": [], "value": []})
    _, ax = plt.subplots()

    plotted = violin_jitter(
        ax,
        df,
        value_col="value",
        group_col="day",
        order=["d0", "d1"],
        palette=DAY_COLORS,
    )

    assert plotted.empty
    assert list(plotted.columns) == ["day", "value"]


# categorical_palette


def test_categorical_palette_sizes():
    two = categorical_palette(["a", "b"])
    assert two == {"a": TWO_CATEGORY_COLORS[0], "b": TWO_CATEGORY_COLORS[1]}

    many = categorical_palette([f"g{i}" for i in range(26)])
    assert len(many) == 26
    assert len(set(many.values())) == 26

    with pytest.raises(ValueError):
        categorical_palette([f"g{i}" for i in range(41)])


# scatter_edge_kwargs / light_first_order


def test_scatter_edge_kwargs_only_for_the_light_two_category_color():
    light_kwargs = scatter_edge_kwargs(TWO_CATEGORY_COLORS[0])
    assert light_kwargs["edgecolors"] == LIGHT_CATEGORY_EDGE_COLOR
    assert (
        light_kwargs["edgecolors"] != "#FFFFFF"
        and light_kwargs["edgecolors"] != "white"
    )
    assert light_kwargs["linewidths"] > 0

    assert scatter_edge_kwargs(TWO_CATEGORY_COLORS[1]) == {}
    assert scatter_edge_kwargs("#1f77b4") == {}


def test_bar_edge_kwargs_only_for_the_light_two_category_color():
    light_kwargs = bar_edge_kwargs(TWO_CATEGORY_COLORS[0])
    assert light_kwargs["edgecolor"] == LIGHT_CATEGORY_EDGE_COLOR
    assert light_kwargs["linewidth"] == LIGHT_CATEGORY_EDGE_WIDTH
    assert light_kwargs["linewidth"] > 0

    assert bar_edge_kwargs(TWO_CATEGORY_COLORS[1]) == {}
    assert bar_edge_kwargs("#1f77b4") == {}


def test_light_first_order_puts_the_light_color_first():
    palette = {"False": TWO_CATEGORY_COLORS[0], "True": TWO_CATEGORY_COLORS[1]}

    assert light_first_order(["True", "False"], palette) == ["False", "True"]
    assert light_first_order(["False", "True"], palette) == ["False", "True"]


def test_light_first_order_is_a_no_op_without_the_light_color():
    palette = categorical_palette(["x", "y", "z"])
    assert light_first_order(["z", "y", "x"], palette) == ["z", "y", "x"]


# qq_points


def test_qq_points_uniform():
    p = np.linspace(0.001, 1, 1000)

    result = qq_points(p)

    assert list(result.columns) == ["expected", "observed", "lower", "upper"]
    assert np.all(np.diff(result["expected"]) > 0)
    inside = (result["observed"] >= result["lower"]) & (
        result["observed"] <= result["upper"]
    )
    # near-perfectly uniform p values should fall inside the 95% band almost
    # everywhere; a boundary point or two can sit just outside by construction
    assert inside.mean() >= 0.99
