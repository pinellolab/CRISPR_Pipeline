"""Tests for bin/pysceptre_plots.py: pysceptre assignment, calibration and
on-target plots.

Six panels ported from an internal analysis of pysceptre results (calibration
QQ, cells per target, knockdown raincloud, on-target volcano, guides per cell
and the on-target outcomes stacked bar), onto the `bin/plot_style.py`
helpers and the pysceptre pipeline's own table schemas
(`cells_per_target.tsv`, `discovery_results.tsv`, `calibration_matched.tsv`,
`n_guides_assigned.tsv.gz`).

Uses the Agg backend and synthetic tables: a uniform p calibration table
(300 pairs), 50 targets with mixed cells_per_target/discovery statuses, and
2000 cells with assigned gRNA counts.
"""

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

import pysceptre_plots as pp
from matplotlib.colors import to_rgba
from plot_style import (
    LIGHT_CATEGORY_EDGE_COLOR,
    LIGHT_CATEGORY_EDGE_WIDTH,
    TWO_CATEGORY_COLORS,
    assert_min_fontsize,
)

N_TARGETS = 50
MIN_CELLS = 10
ALPHA = 0.1
N_CALIBRATION_PAIRS = 300
N_CELLS_ASSIGNED = 2000

STEMS = [
    "pysceptre_calibration_qq",
    "pysceptre_cells_per_target_hist",
    "pysceptre_on_target_outcomes",
    "pysceptre_on_target_volcano",
    "pysceptre_knockdown_raincloud",
    "pysceptre_guides_per_cell",
]


def _assert_siblings(outdir, stem):
    png = outdir / f"{stem}.png"
    pdf = outdir / f"{stem}.pdf"
    data_path = outdir / f"{stem}_data.tsv"
    data_gz_path = outdir / f"{stem}_data.tsv.gz"
    assert png.exists(), f"missing {stem}.png"
    assert pdf.exists(), f"missing {stem}.pdf"
    assert data_path.exists() or data_gz_path.exists(), f"missing {stem}_data.tsv[.gz]"


def _capture_figs_before_close(monkeypatch):
    """Spy on plt.close so a test can inspect a figure after it is "closed".

    pysceptre_plots functions call plt.close(fig) right after saving (per
    the global constraints); this intercepts that call so fontsize and other
    renderer-dependent checks can still run on the figure.
    """
    captured = []

    def spy_close(*args, **kwargs):
        if args and hasattr(args[0], "savefig"):
            captured.append(args[0])

    monkeypatch.setattr(plt, "close", spy_close)
    return captured


@pytest.fixture()
def calibration_matched():
    rng = np.random.default_rng(0)
    p_value = rng.uniform(0, 1, size=N_CALIBRATION_PAIRS)
    return pd.DataFrame(
        {
            "response_id": [f"gene{i}" for i in range(N_CALIBRATION_PAIRS)],
            "grna_target": [f"synthetic_{i}" for i in range(N_CALIBRATION_PAIRS)],
            "p_value": p_value,
            "n_cells_group": rng.integers(20, 200, size=N_CALIBRATION_PAIRS),
            "p_value_bh": p_value,
        }
    )


@pytest.fixture()
def empty_calibration_matched():
    return pd.DataFrame(
        columns=["response_id", "grna_target", "p_value", "n_cells_group", "p_value_bh"]
    )


@pytest.fixture()
def cells_per_target():
    rng = np.random.default_rng(1)
    n_cells = rng.integers(0, 500, size=N_TARGETS)
    status = np.full(N_TARGETS, "pass", dtype=object)
    status[:5] = "not_testable_gene_filtered"
    status[5:10] = "below_min_cells"
    n_cells[5:10] = rng.integers(0, MIN_CELLS, size=5)
    return pd.DataFrame(
        {
            "intended_target_name": [f"T{i}" for i in range(N_TARGETS)],
            "n_guides": rng.integers(2, 6, size=N_TARGETS),
            "n_cells_target": n_cells,
            "status": status,
        }
    )


@pytest.fixture()
def discovery_results(cells_per_target):
    rng = np.random.default_rng(2)
    df = cells_per_target.rename(columns={"intended_target_name": "grna_target"}).copy()
    df["response_id"] = df["grna_target"]
    df["intended_target_name"] = df["grna_target"]
    df["n_nonzero_trt"] = rng.integers(0, 100, size=N_TARGETS)
    df["n_nonzero_cntrl"] = rng.integers(0, 100, size=N_TARGETS)

    untested = df["status"] != "pass"
    # Of the "pass" targets, mark a few as failing pairwise QC.
    pass_qc = df["status"] == "pass"
    failed_pairwise = pass_qc.copy()
    failed_pairwise[:] = False
    passing_idx = np.flatnonzero(pass_qc.to_numpy())
    failed_pairwise.iloc[passing_idx[:5]] = True
    df["pass_qc"] = pass_qc & ~failed_pairwise

    fold_change = rng.uniform(0.2, 1.8, size=N_TARGETS)
    fold_change[untested.to_numpy()] = np.nan
    df["fold_change"] = fold_change
    df["log_2_fold_change"] = np.log2(df["fold_change"])
    p_value = rng.uniform(0, 1, size=N_TARGETS)
    p_value[untested.to_numpy() | failed_pairwise.to_numpy()] = np.nan
    df["p_value"] = p_value
    df["p_value_bh"] = df["p_value"]
    significant = df["pass_qc"] & (df["p_value_bh"] < ALPHA)
    df["significant"] = significant.fillna(False)

    test_status = np.select(
        [
            df["status"] == "not_testable_gene_filtered",
            df["status"] == "below_min_cells",
            failed_pairwise,
            df["significant"],
        ],
        [
            "not_testable_gene_filtered",
            "below_min_cells",
            "failed_pairwise_qc",
            "significant",
        ],
        default="not_significant",
    )
    df["test_status"] = test_status
    return df[
        [
            "response_id",
            "grna_target",
            "intended_target_name",
            "n_nonzero_trt",
            "n_nonzero_cntrl",
            "pass_qc",
            "n_cells_target",
            "fold_change",
            "log_2_fold_change",
            "p_value",
            "p_value_bh",
            "significant",
            "test_status",
        ]
    ].reset_index(drop=True)


@pytest.fixture()
def n_guides_assigned():
    rng = np.random.default_rng(3)
    n_guides = rng.poisson(1.2, size=N_CELLS_ASSIGNED)
    n_guides = np.clip(n_guides, 0, 6)
    return pd.DataFrame(
        {
            "barcode": [f"BC{i}" for i in range(N_CELLS_ASSIGNED)],
            "measurement_set": rng.choice(["MS1", "MS2"], size=N_CELLS_ASSIGNED),
            "n_guides_assigned": n_guides,
            "nt_only": rng.random(N_CELLS_ASSIGNED) < 0.1,
        }
    )


# Calibration QQ


def test_plot_calibration_qq_writes_siblings_and_row_count(
    tmp_path, calibration_matched
):
    pp.plot_calibration_qq(calibration_matched, tmp_path, alpha=ALPHA)
    _assert_siblings(tmp_path, "pysceptre_calibration_qq")
    data = pd.read_csv(tmp_path / "pysceptre_calibration_qq_data.tsv", sep="\t")
    assert len(data) == N_CALIBRATION_PAIRS


def test_plot_calibration_qq_empty_table_saves_no_data_panel(
    tmp_path, empty_calibration_matched
):
    path = pp.plot_calibration_qq(empty_calibration_matched, tmp_path, alpha=ALPHA)
    assert path is not None
    _assert_siblings(tmp_path, "pysceptre_calibration_qq")
    data = pd.read_csv(tmp_path / "pysceptre_calibration_qq_data.tsv", sep="\t")
    assert "no calibration pairs" in data.to_string()


def test_plot_calibration_qq_meets_min_fontsize(
    tmp_path, calibration_matched, monkeypatch
):
    captured = _capture_figs_before_close(monkeypatch)
    pp.plot_calibration_qq(calibration_matched, tmp_path, alpha=ALPHA)
    assert len(captured) == 1
    captured[0].canvas.draw()
    assert_min_fontsize(captured[0], 14)


# Cells per target histogram


def test_plot_cells_per_target_writes_siblings(tmp_path, cells_per_target):
    pp.plot_cells_per_target(cells_per_target, tmp_path, min_cells=MIN_CELLS)
    _assert_siblings(tmp_path, "pysceptre_cells_per_target_hist")


def test_plot_cells_per_target_meets_min_fontsize(
    tmp_path, cells_per_target, monkeypatch
):
    captured = _capture_figs_before_close(monkeypatch)
    pp.plot_cells_per_target(cells_per_target, tmp_path, min_cells=MIN_CELLS)
    captured[0].canvas.draw()
    assert_min_fontsize(captured[0], 14)


# On-target outcomes stacked bar


def test_plot_on_target_outcomes_writes_siblings(tmp_path, discovery_results):
    pp.plot_on_target_outcomes(discovery_results, tmp_path)
    _assert_siblings(tmp_path, "pysceptre_on_target_outcomes")


def test_plot_on_target_outcomes_counts_sum_to_n_targets(tmp_path, discovery_results):
    pp.plot_on_target_outcomes(discovery_results, tmp_path)
    data = pd.read_csv(tmp_path / "pysceptre_on_target_outcomes_data.tsv", sep="\t")
    assert data["n_targets"].sum() == len(discovery_results)


def test_plot_on_target_outcomes_meets_min_fontsize(
    tmp_path, discovery_results, monkeypatch
):
    captured = _capture_figs_before_close(monkeypatch)
    pp.plot_on_target_outcomes(discovery_results, tmp_path)
    captured[0].canvas.draw()
    assert_min_fontsize(captured[0], 14)


def test_plot_on_target_outcomes_uses_fixed_colours_and_order(
    tmp_path, discovery_results, monkeypatch
):
    """Fixed OUTCOME_COLORS/OUTCOME_ORDER, not categorical_palette.

    discovery_results has all five of pysceptre's own test_status values
    (see the fixture), so this pins both the colour per status and the
    stack order in one go: significant, not_significant, failed_pairwise_qc,
    below_min_cells, not_testable_gene_filtered.
    """
    captured = _capture_figs_before_close(monkeypatch)
    pp.plot_on_target_outcomes(discovery_results, tmp_path)
    ax = captured[0].axes[0]

    expected_order = [
        "significant",
        "not_significant",
        "failed_pairwise_qc",
        "below_min_cells",
        "not_testable_gene_filtered",
    ]
    expected_colors = {
        "significant": TWO_CATEGORY_COLORS[1],
        "not_significant": TWO_CATEGORY_COLORS[0],
        "failed_pairwise_qc": "#8C8C8C",
        "below_min_cells": "#6BAED6",
        "not_testable_gene_filtered": "#F0F0F0",
    }
    containers = ax.containers
    assert [c.get_label() for c in containers] == expected_order
    for status, container in zip(expected_order, containers):
        patch = container.patches[0]
        assert patch.get_facecolor() == pytest.approx(to_rgba(expected_colors[status]))
        if expected_colors[status] in pp.LIGHT_OUTCOME_COLORS:
            assert patch.get_edgecolor() == pytest.approx(
                to_rgba(LIGHT_CATEGORY_EDGE_COLOR)
            )
            assert patch.get_linewidth() == pytest.approx(LIGHT_CATEGORY_EDGE_WIDTH)


def test_outcome_bar_edge_kwargs_light_vs_dark():
    for light_color in ("#CCCCCC", "#F0F0F0", "#FFFFFF"):
        assert pp._outcome_bar_edge_kwargs(light_color) == {
            "edgecolor": LIGHT_CATEGORY_EDGE_COLOR,
            "linewidth": LIGHT_CATEGORY_EDGE_WIDTH,
        }
    for dark_color in ("#404040", "#8C8C8C", "#6BAED6"):
        assert pp._outcome_bar_edge_kwargs(dark_color) == {}


def test_plot_on_target_outcomes_unknown_status_falls_back_with_warning(
    tmp_path, discovery_results, capsys
):
    extra = discovery_results.iloc[[0]].copy()
    extra["test_status"] = "some_future_status"
    mixed = pd.concat([discovery_results, extra], ignore_index=True)

    pp.plot_on_target_outcomes(mixed, tmp_path)

    data = pd.read_csv(tmp_path / "pysceptre_on_target_outcomes_data.tsv", sep="\t")
    assert data["n_targets"].sum() == len(mixed)
    assert "some_future_status" in data["test_status"].to_list()
    captured = capsys.readouterr()
    assert "unknown test_status" in captured.out.lower()
    assert "some_future_status" in captured.out


# On-target volcano


def test_plot_on_target_volcano_writes_siblings(tmp_path, discovery_results):
    pp.plot_on_target_volcano(discovery_results, tmp_path, alpha=ALPHA)
    _assert_siblings(tmp_path, "pysceptre_on_target_volcano")


def test_plot_on_target_volcano_meets_min_fontsize(
    tmp_path, discovery_results, monkeypatch
):
    captured = _capture_figs_before_close(monkeypatch)
    pp.plot_on_target_volcano(discovery_results, tmp_path, alpha=ALPHA)
    captured[0].canvas.draw()
    assert_min_fontsize(captured[0], 14)


# Knockdown raincloud


def test_plot_knockdown_raincloud_writes_siblings(tmp_path, discovery_results):
    pp.plot_knockdown_raincloud(discovery_results, tmp_path)
    _assert_siblings(tmp_path, "pysceptre_knockdown_raincloud")


def test_plot_knockdown_raincloud_meets_min_fontsize(
    tmp_path, discovery_results, monkeypatch
):
    captured = _capture_figs_before_close(monkeypatch)
    pp.plot_knockdown_raincloud(discovery_results, tmp_path)
    captured[0].canvas.draw()
    assert_min_fontsize(captured[0], 14)


# Guides per cell


def test_plot_guides_per_cell_writes_siblings(tmp_path, n_guides_assigned):
    pp.plot_guides_per_cell(n_guides_assigned, tmp_path)
    _assert_siblings(tmp_path, "pysceptre_guides_per_cell")


def test_plot_guides_per_cell_meets_min_fontsize(
    tmp_path, n_guides_assigned, monkeypatch
):
    captured = _capture_figs_before_close(monkeypatch)
    pp.plot_guides_per_cell(n_guides_assigned, tmp_path)
    captured[0].canvas.draw()
    assert_min_fontsize(captured[0], 14)


# plot_all: directory wiring, missing-table skips


def _write_tables(
    results_dir,
    assignment_dir,
    calibration_matched,
    cells_per_target,
    discovery_results,
    n_guides_assigned,
):
    results_dir.mkdir(parents=True, exist_ok=True)
    assignment_dir.mkdir(parents=True, exist_ok=True)
    calibration_matched.to_csv(
        results_dir / "calibration_matched.tsv", sep="\t", index=False
    )
    cells_per_target.to_csv(results_dir / "cells_per_target.tsv", sep="\t", index=False)
    discovery_results.to_csv(
        results_dir / "discovery_results.tsv", sep="\t", index=False
    )
    n_guides_assigned.to_csv(
        assignment_dir / "n_guides_assigned.tsv.gz", sep="\t", index=False
    )


def test_plot_all_produces_all_six_stems(
    tmp_path,
    calibration_matched,
    cells_per_target,
    discovery_results,
    n_guides_assigned,
):
    results_dir = tmp_path / "pysceptre_inference"
    assignment_dir = tmp_path / "pysceptre_assignment"
    outdir = tmp_path / "plots"
    _write_tables(
        results_dir,
        assignment_dir,
        calibration_matched,
        cells_per_target,
        discovery_results,
        n_guides_assigned,
    )
    produced = pp.plot_all(
        results_dir=results_dir,
        outdir=outdir,
        alpha=ALPHA,
        min_cells=MIN_CELLS,
        assignment_dir=assignment_dir,
    )
    assert len(produced) == len(STEMS)
    for stem in STEMS:
        _assert_siblings(outdir, stem)


def test_plot_all_skips_missing_tables(tmp_path, capsys, cells_per_target):
    results_dir = tmp_path / "pysceptre_inference"
    results_dir.mkdir(parents=True)
    cells_per_target.to_csv(results_dir / "cells_per_target.tsv", sep="\t", index=False)
    outdir = tmp_path / "plots"

    produced = pp.plot_all(
        results_dir=results_dir, outdir=outdir, alpha=ALPHA, min_cells=MIN_CELLS
    )

    assert len(produced) == 1
    _assert_siblings(outdir, "pysceptre_cells_per_target_hist")
    for stem in STEMS:
        if stem != "pysceptre_cells_per_target_hist":
            assert not (outdir / f"{stem}.png").exists()
    captured = capsys.readouterr()
    assert "skip" in captured.out.lower()


def test_plot_all_no_save_plots_runs_without_writing(
    tmp_path,
    calibration_matched,
    cells_per_target,
    discovery_results,
    n_guides_assigned,
):
    results_dir = tmp_path / "pysceptre_inference"
    assignment_dir = tmp_path / "pysceptre_assignment"
    outdir = tmp_path / "plots"
    _write_tables(
        results_dir,
        assignment_dir,
        calibration_matched,
        cells_per_target,
        discovery_results,
        n_guides_assigned,
    )
    produced = pp.plot_all(
        results_dir=results_dir,
        outdir=outdir,
        alpha=ALPHA,
        min_cells=MIN_CELLS,
        save=False,
        assignment_dir=assignment_dir,
    )
    assert produced == []
    assert not outdir.exists() or not list(outdir.glob("*"))
