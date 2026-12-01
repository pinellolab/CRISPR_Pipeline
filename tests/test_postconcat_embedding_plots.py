"""Focused unit tests for the restyled embedding QC plots.

bin/postconcat_embedding_qc.py's own smoke test (tests/smoke_postconcat_embedding_qc.py)
needs the igraph package, which is unavailable in this environment, so it is
not exercised here. Instead these tests call embedding_plots(...) directly on
a small synthetic AnnData, with Leiden disabled (no igraph import needed), and
check the four restyled/new figures (normalization_check, highly_variable_genes,
pca_variance_ratio, umap_qc_panel) plus the colour-palette rules for many-level
categoricals and the two-category palette for True/False keys.

Run with PYTHONPATH=bin so postconcat_embedding_qc.py's own
`from plot_style import ...` resolves.
"""

import importlib.util
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scanpy as sc
import scipy.sparse as sp

ROOT = Path(__file__).parents[1]


def load_script(name):
    path = ROOT / "bin" / name
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


EMBEDDING_QC = load_script("postconcat_embedding_qc.py")

from plot_style import TWO_CATEGORY_COLORS, assert_min_fontsize


class FakeArgs:
    """Just enough of argparse.Namespace for embedding_plots/faceted_measurement_pca."""

    def __init__(self, outdir):
        self.n_pcs = 10
        self.n_neighbors = 10
        self.n_top_genes = 20
        self.hvg_batch_key = ""
        self.max_dense_gb = 16.0
        self.seed = 0
        self.stage = "test_stage"
        self.batch_key = "batch"
        self.outdir = outdir
        self.save_plots = True
        # score_cell_cycle reads these unconditionally before checking cell_cycle == "off".
        self.cell_cycle = "off"
        self.reference = "human"
        self.tapseq_mode = False
        # run_leiden_sweep reads these unconditionally before the enable_leiden check.
        self.enable_leiden = False
        self.leiden_resolutions = [0.5]
        self.leiden_diagnostic_resolution = 0.5
        self.leiden_n_iterations = 2


N_OBS = 80
N_VARS = 60
N_CATEGORY_LEVELS = 26


def _make_synthetic_inputs():
    """A tiny AnnData (raw) plus an obs frame with every required colour key."""
    rng = np.random.default_rng(0)
    counts = rng.poisson(lam=np.linspace(0.5, 6, N_VARS), size=(N_OBS, N_VARS))
    counts = sp.csr_matrix(counts.astype(np.float32))
    barcodes = [f"cell_{i}" for i in range(N_OBS)]
    var = pd.DataFrame(index=[f"gene_{i}" for i in range(N_VARS)])
    raw = ad.AnnData(X=counts, var=var, obs=pd.DataFrame(index=barcodes))

    category_levels = [f"group_{i}" for i in range(N_CATEGORY_LEVELS)]
    # Tile, rather than randomly draw, the 26-level column so every level is
    # guaranteed to appear at least once (a random draw of N_OBS=80 values
    # from 26 categories can, and did, miss a level by chance).
    tiled_levels = np.resize(category_levels, N_OBS)
    obs = pd.DataFrame(
        {
            "batch": rng.choice(["A", "B"], size=N_OBS),
            "total_counts": rng.uniform(100, 500, N_OBS),
            "n_genes_by_counts": rng.integers(20, 60, N_OBS),
            "pct_counts_mt": rng.uniform(0, 20, N_OBS),
            "n_guides_assigned": rng.integers(0, 3, N_OBS),
            "is_clonal": rng.choice([True, False], size=N_OBS),
            "cov_group26": rng.permutation(tiled_levels),
        },
        index=barcodes,
    )
    return raw, obs


@pytest.fixture(scope="module")
def embedding_run(tmp_path_factory):
    """One real embedding_plots() call; returns (outdir, result, figs, palettes)."""
    outdir = tmp_path_factory.mktemp("embedding_qc")
    raw, obs = _make_synthetic_inputs()
    args = FakeArgs(outdir)
    EMBEDDING_QC.set_style()

    captured_figs = {}
    real_save_figure = EMBEDDING_QC.save_figure

    def spy_save_figure(fig, outdir_, stem, data, save=True, data_max_mb=20.0):
        captured_figs[stem] = fig
        return real_save_figure(
            fig, outdir_, stem, data, save=save, data_max_mb=data_max_mb
        )

    captured_palettes = {}
    real_embedding = sc.pl.embedding

    def spy_embedding(adata, **kwargs):
        captured_palettes[kwargs.get("color")] = kwargs.get("palette")
        return real_embedding(adata, **kwargs)

    EMBEDDING_QC.save_figure = spy_save_figure
    EMBEDDING_QC.sc.pl.embedding = spy_embedding
    try:
        result = EMBEDDING_QC.embedding_plots(raw, obs, args)
    finally:
        EMBEDDING_QC.save_figure = real_save_figure
        EMBEDDING_QC.sc.pl.embedding = real_embedding

    return outdir, result, captured_figs, captured_palettes


def _assert_siblings(outdir, stem):
    assert (outdir / f"{stem}.png").exists(), f"missing {stem}.png"
    assert (outdir / f"{stem}.pdf").exists(), f"missing {stem}.pdf"
    data_path = outdir / f"{stem}_data.tsv"
    data_gz_path = outdir / f"{stem}_data.tsv.gz"
    assert data_path.exists() or data_gz_path.exists(), f"missing {stem}_data.tsv[.gz]"


def test_run_completed(embedding_run):
    _outdir, result, _figs, _palettes = embedding_run
    assert result["status"] == "completed"


RESTYLED_STEMS = [
    "normalization_check",
    "highly_variable_genes",
    "pca_variance_ratio",
    "umap_qc_panel",
    "pca_qc_panel",
    "pca_by_measurement_set",
    "pca_measurement_sets_colored",
]


@pytest.mark.parametrize("stem", RESTYLED_STEMS)
def test_restyled_plots_have_png_pdf_and_data_siblings(embedding_run, stem):
    outdir, _result, _figs, _palettes = embedding_run
    _assert_siblings(outdir, stem)


@pytest.mark.parametrize("stem", RESTYLED_STEMS)
def test_restyled_plots_meet_the_minimum_fontsize(embedding_run, stem):
    _outdir, _result, figs, _palettes = embedding_run
    fig = figs[stem]
    fig.canvas.draw()
    assert_min_fontsize(fig, 14)


def test_26_level_categorical_gets_distinct_colours(embedding_run):
    _outdir, _result, _figs, palettes = embedding_run
    palette = palettes["cov_group26"]
    assert palette is not None
    assert len(palette) == N_CATEGORY_LEVELS
    assert len(set(palette.values())) == N_CATEGORY_LEVELS


def test_two_level_panel_draws_light_category_first_with_a_visible_edge(embedding_run):
    """The near-invisible light category must draw first (dark on top) and get
    a non-white edge in the rendered umap_qc_panel, not just in the palette.

    The two-level batch key uses the two-category palette.
    """
    import matplotlib.colors as mcolors
    from plot_style import LIGHT_CATEGORY_EDGE_COLOR

    _outdir, _result, figs, _palettes = embedding_run
    fig = figs["umap_qc_panel"]
    ax = next(a for a in fig.get_axes() if a.get_title() == "batch")
    collections = ax.collections
    assert len(collections) >= 2, "expected one scatter collection per batch level"

    light_collection, dark_collection = collections[0], collections[1]
    assert np.allclose(
        light_collection.get_facecolor()[0], mcolors.to_rgba(TWO_CATEGORY_COLORS[0])
    )
    assert np.allclose(
        dark_collection.get_facecolor()[0], mcolors.to_rgba(TWO_CATEGORY_COLORS[1])
    )

    light_edge = light_collection.get_edgecolor()[0]
    assert not np.allclose(light_edge[:3], [1.0, 1.0, 1.0]), (
        "light category edge must not be white"
    )
    assert np.allclose(light_edge[:3], mcolors.to_rgb(LIGHT_CATEGORY_EDGE_COLOR))


def test_resolve_embedding_palette_overflow_falls_back_without_crashing():
    levels = [f"set_{i}" for i in range(41)]
    series = pd.Series(np.random.default_rng(0).choice(levels, size=200))
    palette, legend_loc, note = EMBEDDING_QC.resolve_embedding_palette(
        "guide_category", series
    )
    assert palette is None
    assert legend_loc == "none"
    assert note is not None and "41" in note


def test_resolve_embedding_palette_numeric_key_gets_no_categorical_palette():
    series = pd.Series(np.linspace(0, 1, 50))
    palette, _legend_loc, note = EMBEDDING_QC.resolve_embedding_palette(
        "total_counts", series
    )
    assert palette is None
    assert note is None


def test_plot_postconcat_qc_flow_meets_min_fontsize(tmp_path):
    """The flow-diagram figure built in main() (extracted as its own
    testable function) renders with every text element >=14pt.
    """
    captured = {}
    real_save = EMBEDDING_QC.save

    def spy_save(fig, _path):
        captured["fig"] = fig
        fig.canvas.draw()

    EMBEDDING_QC.save = spy_save
    try:
        EMBEDDING_QC.plot_postconcat_qc_flow(
            ["Stage 1: 100 qualified raw-count cells", "MT <= 15% -> 90 cells"],
            tmp_path / "postconcat_qc_flow.png",
        )
    finally:
        EMBEDDING_QC.save = real_save

    fig = captured["fig"]
    assert_min_fontsize(fig, 14)


def test_diff_day_uses_day_colors():
    from plot_style import DAY_COLORS

    series = pd.Series(["d0", "d1", "d2", "d3"])
    palette, _legend_loc, _note = EMBEDDING_QC.resolve_embedding_palette(
        "diff_day", series
    )
    assert palette == DAY_COLORS


def test_true_false_key_uses_two_category_colors_with_true_dark():
    series = pd.Series([True, False, True, True])
    palette, _legend_loc, _note = EMBEDDING_QC.resolve_embedding_palette(
        "is_flagged", series
    )
    assert palette == {"False": TWO_CATEGORY_COLORS[0], "True": TWO_CATEGORY_COLORS[1]}


def test_is_clonal_uses_two_category_colors_with_clonal_dark():
    series = pd.Series(["True", "False", "True"])
    palette, _legend_loc, _note = EMBEDDING_QC.resolve_embedding_palette(
        "is_clonal", series
    )
    assert palette == {"False": TWO_CATEGORY_COLORS[0], "True": TWO_CATEGORY_COLORS[1]}
    assert palette["True"] == "#404040"
    assert palette["False"] == "#CCCCCC"


def test_is_clonal_panel_draws_light_category_first_with_a_visible_edge(embedding_run):
    """The near-invisible light category must draw
    first (dark on top) and get a non-white edge, in the actual rendered
    umap_qc_panel figure (not just the resolved palette in isolation).
    """
    import matplotlib.colors as mcolors
    from plot_style import LIGHT_CATEGORY_EDGE_COLOR

    _outdir, _result, figs, _palettes = embedding_run
    fig = figs["umap_qc_panel"]
    ax = next(a for a in fig.get_axes() if a.get_title() == "is_clonal")
    collections = ax.collections
    assert len(collections) >= 2, (
        "expected one scatter collection per is_clonal category"
    )

    light_collection, dark_collection = collections[0], collections[1]
    assert np.allclose(
        light_collection.get_facecolor()[0], mcolors.to_rgba(TWO_CATEGORY_COLORS[0])
    )
    assert np.allclose(
        dark_collection.get_facecolor()[0], mcolors.to_rgba(TWO_CATEGORY_COLORS[1])
    )

    light_edge = light_collection.get_edgecolor()[0]
    assert not np.allclose(light_edge[:3], [1.0, 1.0, 1.0]), (
        "light category edge must not be white"
    )
    assert np.allclose(light_edge[:3], mcolors.to_rgb(LIGHT_CATEGORY_EDGE_COLOR))
