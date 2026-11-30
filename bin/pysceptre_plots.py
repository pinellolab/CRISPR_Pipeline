#!/usr/bin/env python
"""Guide assignment, calibration and on-target plots for pysceptre.

Reads the tables written by ``bin/inference_pysceptre.py``
(``cells_per_target.tsv``, ``discovery_results.tsv``,
``calibration_matched.tsv``) and ``bin/assign_grnas_pysceptre.py``
(``n_guides_assigned.tsv.gz``) and draws six figures, each saved as
``<stem>.png``/``<stem>.pdf``/``<stem>_data.tsv`` via
``plot_style.save_figure``:

- ``pysceptre_calibration_qq`` -- bulk (linear) and tail (-log10) QQ plot of
  the matched negative-control p values.
- ``pysceptre_cells_per_target_hist`` -- log-x histogram of cells per
  target.
- ``pysceptre_on_target_outcomes`` -- stacked bar of ``test_status`` counts,
  with a fixed status colour/order mapping (``OUTCOME_COLORS``).
- ``pysceptre_on_target_volcano`` -- log2 fold change vs -log10 p.
- ``pysceptre_knockdown_raincloud`` -- half violin and jittered points of
  on-target knockdown.
- ``pysceptre_guides_per_cell`` -- bar of gRNAs assigned per cell.

The panels are ported from an internal analysis of pysceptre results and
restyled with ``bin/plot_style.py``.

Each plot is produced only if its input table exists; a missing table is
skipped with a printed note rather than raising. An empty (zero row) input
still saves a figure with an explicit "no data" panel instead of raising
(``plot_style.save_figure`` raises on empty data, so these panels always
pass it a non-empty placeholder frame when there is nothing to plot).
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import plot_style
from plot_style import (
    LIGHT_CATEGORY_EDGE_COLOR,
    LIGHT_CATEGORY_EDGE_WIDTH,
    SINGLE_COLOR,
    TWO_CATEGORY_COLORS,
    add_top_labels,
    categorical_palette,
    draw_violin,
    light_first_order,
    qq_points,
    save_figure,
    scatter_edge_kwargs,
    set_style,
)

# cells_per_target.tsv / discovery_results.tsv status vocabulary, matching
# inference_pysceptre.py's STATUS_*/TEST_STATUS_* constants.
STATUS_NOT_TESTABLE_GENE_FILTERED = "not_testable_gene_filtered"
STATUS_BELOW_MIN_CELLS = "below_min_cells"
TEST_STATUS_FAILED_PAIRWISE_QC = "failed_pairwise_qc"
TEST_STATUS_SIGNIFICANT = "significant"
TEST_STATUS_NOT_SIGNIFICANT = "not_significant"

# Fixed outcome colours and stack order, so the same status always gets the
# same colour and position across runs and plots; ported from the reference
# analysis's own outcome colours/order, with the two significance colours swapped for the user's current
# two-category rule (TWO_CATEGORY_COLORS) so this bar's significant/not
# significant colours match the volcano. "not_testable_gene_filtered_one_rep"
# and "no_ensembl_id" are not part of pysceptre's own test_status vocabulary
# (it has no per-rep gene filtering or Ensembl id lookup step) but keep the
# reference's colour and relative stack position in case either ever
# appears. Any status outside this mapping falls back to categorical_palette
# with a printed warning (see plot_on_target_outcomes).
OUTCOME_COLORS = {
    TEST_STATUS_SIGNIFICANT: TWO_CATEGORY_COLORS[1],
    TEST_STATUS_NOT_SIGNIFICANT: TWO_CATEGORY_COLORS[0],
    TEST_STATUS_FAILED_PAIRWISE_QC: "#8C8C8C",
    STATUS_BELOW_MIN_CELLS: "#6BAED6",
    "not_testable_gene_filtered_one_rep": "#BDD7E7",
    STATUS_NOT_TESTABLE_GENE_FILTERED: "#F0F0F0",
    "no_ensembl_id": "#FFFFFF",
}
OUTCOME_ORDER = list(OUTCOME_COLORS)
# Light colours in OUTCOME_COLORS that need a visible edge to stay legible
# against a white figure background.
LIGHT_OUTCOME_COLORS = {TWO_CATEGORY_COLORS[0], "#F0F0F0", "#FFFFFF"}

# Raincloud layout: offset of the jittered points from the half violin, and
# the width of their jitter, matching kd_by_day_panel.
RAINCLOUD_OFFSET = 0.06
RAINCLOUD_JITTER_WIDTH = 0.3


def _outcome_bar_edge_kwargs(color: str) -> dict:
    """Thin mid-gray edge kwargs for a light outcome-bar segment.

    Reuses plot_style.bar_edge_kwargs when it is present in this checkout
    (it special-cases TWO_CATEGORY_COLORS[0] "#CCCCCC" only); falls back to
    the same LIGHT_CATEGORY_EDGE_COLOR/WIDTH constants directly for the
    other light outcome colours ("#F0F0F0", "#FFFFFF") that are outside its
    scope, rather than adding a second, competing public helper to
    plot_style.py.
    """
    if hasattr(plot_style, "bar_edge_kwargs"):
        kwargs = plot_style.bar_edge_kwargs(color)
        if kwargs:
            return kwargs
    if color in LIGHT_OUTCOME_COLORS:
        return {
            "edgecolor": LIGHT_CATEGORY_EDGE_COLOR,
            "linewidth": LIGHT_CATEGORY_EDGE_WIDTH,
        }
    return {}


def plot_calibration_qq(
    calibration_matched: pd.DataFrame,
    outdir: Path,
    alpha: float = 0.05,
    save: bool = True,
) -> Path | None:
    """Bulk (linear) and tail (-log10) QQ panels of matched calibration p values.

    Points "gray", the Beta 95% band "lightgray", y = x black. An empty
    table (no calibration pairs passed pairwise QC) still saves a figure
    with an explicit "no calibration pairs" panel.
    """
    set_style()
    fig, (bulk_ax, tail_ax) = plt.subplots(1, 2, figsize=(11, 5.5))
    p_value = (
        calibration_matched["p_value"].to_numpy(dtype=float)
        if "p_value" in calibration_matched.columns
        else np.array([])
    )
    qq = qq_points(p_value)

    if qq.empty:
        for ax in (bulk_ax, tail_ax):
            ax.text(
                0.5,
                0.5,
                "no calibration pairs",
                ha="center",
                va="center",
                transform=ax.transAxes,
            )
            ax.set_xticks([])
            ax.set_yticks([])
        bulk_ax.set_title("Calibration QQ, bulk")
        tail_ax.set_title("Calibration QQ, tail")
        data = pd.DataFrame({"note": ["no calibration pairs"]})
    else:
        bulk_ax.fill_between(
            qq["expected"], qq["lower"], qq["upper"], color="lightgray"
        )
        bulk_ax.scatter(qq["expected"], qq["observed"], s=10, color="gray", alpha=0.7)
        bulk_ax.plot([0, 1], [0, 1], color="black", lw=1)
        bulk_ax.set_xlabel("Expected p")
        bulk_ax.set_ylabel("Observed p")
        bulk_ax.set_title("Calibration QQ, bulk")
        bulk_ax.text(
            0.02,
            0.98,
            f"n={len(qq)}",
            transform=bulk_ax.transAxes,
            ha="left",
            va="top",
        )

        neg_expected = -np.log10(qq["expected"])
        neg_observed = -np.log10(qq["observed"].clip(lower=1e-300))
        # lower/upper flip under -log10 (a decreasing transform of p).
        neg_lower = -np.log10(qq["upper"].clip(lower=1e-300))
        neg_upper = -np.log10(qq["lower"].clip(lower=1e-300))
        order = np.argsort(neg_expected.to_numpy())
        tail_ax.fill_between(
            neg_expected.to_numpy()[order],
            neg_lower.to_numpy()[order],
            neg_upper.to_numpy()[order],
            color="lightgray",
        )
        tail_ax.scatter(neg_expected, neg_observed, s=10, color="gray", alpha=0.7)
        axis_max = float(max(neg_expected.max(), neg_observed.max()))
        tail_ax.plot([0, axis_max], [0, axis_max], color="black", lw=1)
        tail_ax.set_xlabel("Expected p (-log10)")
        tail_ax.set_ylabel("Observed p (-log10)")
        tail_ax.set_title("Calibration QQ, tail")

        data = qq.assign(
            neg_log10_expected=neg_expected, neg_log10_observed=neg_observed
        )

    fig.tight_layout()
    path = save_figure(fig, outdir, "pysceptre_calibration_qq", data, save)
    plt.close(fig)
    return path


def plot_cells_per_target(
    cells_per_target: pd.DataFrame,
    outdir: Path,
    min_cells: int,
    save: bool = True,
) -> Path | None:
    """Histogram of cells per target, log x on n + 1; bars "lightgray".

    A black dashed line marks min_cells; n, the count at or above it and
    the count below it are written upper left.
    """
    set_style()
    fig, ax = plt.subplots(1, 1, figsize=(5.5, 5.5))
    n_cells = cells_per_target["n_cells_target"].to_numpy(dtype=float)

    if n_cells.size == 0:
        ax.text(
            0.5, 0.5, "no targets", ha="center", va="center", transform=ax.transAxes
        )
        ax.set_xticks([])
        ax.set_yticks([])
        data = pd.DataFrame(
            columns=["bin_low_n_plus_1", "bin_high_n_plus_1", "n_targets"]
        )
    else:
        n_pass = int((n_cells >= min_cells).sum())
        n_fail = int((n_cells < min_cells).sum())
        bins = np.logspace(0, np.log10(n_cells.max() + 2), 40)
        counts, edges, _ = ax.hist(n_cells + 1, bins=bins, color="lightgray")
        ax.set_xscale("log")
        ax.axvline(min_cells + 1, color="black", ls="--", lw=1.5)
        ax.text(
            0.02,
            0.98,
            f"n={n_cells.size}\n>= {min_cells}: {n_pass}\n< {min_cells}: {n_fail}",
            transform=ax.transAxes,
            ha="left",
            va="top",
        )
        data = pd.DataFrame(
            {
                "bin_low_n_plus_1": edges[:-1],
                "bin_high_n_plus_1": edges[1:],
                "n_targets": counts.astype(int),
            }
        )

    ax.set_xlabel("Cells per target (n + 1)")
    ax.set_ylabel("Targets")
    fig.tight_layout()
    path = save_figure(fig, outdir, "pysceptre_cells_per_target_hist", data, save)
    plt.close(fig)
    return path


def plot_on_target_outcomes(
    discovery_results: pd.DataFrame, outdir: Path, save: bool = True
) -> Path | None:
    """Stacked bar of test_status counts over every target, n= above the bar.

    Colour and stack order are the fixed OUTCOME_COLORS/OUTCOME_ORDER
    mapping, not categorical_palette, so the bar's
    significant/not significant colours always match the volcano and the
    stack order is stable across runs. A status outside that mapping still
    gets a colour (via categorical_palette) and is appended after the known
    statuses, with a printed warning rather than a crash.
    """
    set_style()
    fig, ax = plt.subplots(1, 1, figsize=(4, 5))
    counts_present = discovery_results["test_status"].value_counts()
    order = [status for status in OUTCOME_ORDER if status in counts_present.index]
    unknown = [
        status for status in counts_present.index if status not in OUTCOME_COLORS
    ]
    palette = dict(OUTCOME_COLORS)
    if unknown:
        print(
            "pysceptre_plots: unknown test_status "
            f"{sorted(unknown)}, falling back to categorical_palette colour"
        )
        palette.update(categorical_palette(sorted(unknown)))
        order += sorted(unknown)
    counts = counts_present.reindex(order, fill_value=0)

    bottom = 0.0
    for status in order:
        value = float(counts[status])
        color = palette[status]
        ax.bar(
            [0],
            [value],
            bottom=bottom,
            color=color,
            label=status,
            **{
                "edgecolor": "gray",
                "linewidth": 0.3,
                **_outcome_bar_edge_kwargs(color),
            },
        )
        bottom += value

    if order:
        ax.text(0, bottom, f"n={int(bottom)}", ha="center", va="bottom")
        ax.set_ylim(0, bottom * 1.1 if bottom else 1)
        ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False)
    else:
        ax.text(
            0.5, 0.5, "no targets", ha="center", va="center", transform=ax.transAxes
        )
    ax.set_xticks([])
    ax.set_ylabel("Targets")

    data = counts.rename_axis("test_status").reset_index(name="n_targets")
    if data.empty:
        data = pd.DataFrame({"test_status": ["none"], "n_targets": [0]})
    # Not tight_layout(): the legend sits outside the axes
    # (bbox_to_anchor=(1.0, 1.0)), which tight_layout cannot accommodate;
    # save_figure's bbox_inches="tight" crops around it correctly instead.
    path = save_figure(fig, outdir, "pysceptre_on_target_outcomes", data, save)
    plt.close(fig)
    return path


def plot_on_target_volcano(
    discovery_results: pd.DataFrame,
    outdir: Path,
    alpha: float = 0.05,
    save: bool = True,
) -> Path | None:
    """On-target log2 fold change vs -log10 p, colored by BH significance.

    Significant pairs are TWO_CATEGORY_COLORS[1] ("#404040"), not
    significant TWO_CATEGORY_COLORS[0] ("#CCCCCC"); the light color is drawn
    first and given a thin edge (light_first_order/scatter_edge_kwargs) so
    it stays visible on white.
    """
    set_style()
    fig, ax = plt.subplots(1, 1, figsize=(5.5, 5.5))
    tested = discovery_results[discovery_results["pass_qc"].astype(bool)].copy()
    tested = tested.dropna(subset=["log_2_fold_change", "p_value"])

    if tested.empty:
        ax.text(
            0.5,
            0.5,
            "no tested pairs",
            ha="center",
            va="center",
            transform=ax.transAxes,
        )
        data = pd.DataFrame(
            columns=[
                "response_id",
                "grna_target",
                "log_2_fold_change",
                "neg_log10_p",
                "group",
            ]
        )
    else:
        tested["neg_log10_p"] = -np.log10(tested["p_value"].clip(lower=1e-300))
        sig_label = f"BH<{alpha}"
        tested["group"] = np.where(
            tested["significant"].astype(bool), sig_label, "not significant"
        )
        palette = {
            sig_label: TWO_CATEGORY_COLORS[1],
            "not significant": TWO_CATEGORY_COLORS[0],
        }
        for group in light_first_order(palette.keys(), palette):
            sub = tested[tested["group"] == group]
            if sub.empty:
                continue
            color = palette[group]
            ax.scatter(
                sub["log_2_fold_change"],
                sub["neg_log10_p"],
                s=12,
                color=color,
                alpha=0.7,
                label=group,
                **{"linewidths": 0, **scatter_edge_kwargs(color)},
            )
        ax.axvline(0, color="black", lw=0.8)
        n_sig = int(tested["significant"].astype(bool).sum())
        ax.text(
            0.98,
            0.98,
            f"n={len(tested)}\nsignificant={n_sig}",
            transform=ax.transAxes,
            ha="right",
            va="top",
        )
        ax.legend(loc="lower left", frameon=False, markerscale=2)
        data = tested[
            ["response_id", "grna_target", "log_2_fold_change", "neg_log10_p", "group"]
        ]

    ax.set_xlabel("On-target log2 fold change")
    ax.set_ylabel("p-value (-log10)")
    fig.tight_layout()
    path = save_figure(fig, outdir, "pysceptre_on_target_volcano", data, save)
    plt.close(fig)
    return path


def plot_knockdown_raincloud(
    discovery_results: pd.DataFrame, outdir: Path, save: bool = True
) -> Path | None:
    """Half violin and jittered points of on-target knockdown for tested pairs.

    Knockdown is 100 x (1 - fold_change); tested pairs are those that
    passed pairwise QC (pass_qc True). The label above the violin is
    "{median:.3g}\\nn=N".
    """
    set_style()
    fig, ax = plt.subplots(1, 1, figsize=(3, 5.5))
    tested = discovery_results[discovery_results["pass_qc"].astype(bool)].copy()
    tested = tested.dropna(subset=["fold_change"])

    if tested.empty:
        ax.text(
            0.5,
            0.5,
            "no tested pairs",
            ha="center",
            va="center",
            transform=ax.transAxes,
        )
        ax.set_xticks([])
        data = pd.DataFrame(columns=["response_id", "grna_target", "knockdown_pct"])
    else:
        tested["knockdown_pct"] = 100.0 * (1.0 - tested["fold_change"].astype(float))
        values = tested["knockdown_pct"].to_numpy(dtype=float)
        median = draw_violin(ax, values, 0, SINGLE_COLOR, side="left")
        rng = np.random.default_rng(0)
        jitter = RAINCLOUD_OFFSET + rng.uniform(
            0, RAINCLOUD_JITTER_WIDTH, size=values.size
        )
        ax.scatter(
            jitter, values, s=14, color=SINGLE_COLOR, alpha=0.6, linewidth=0, zorder=3
        )
        ax.axhline(0, color="black", ls="--", lw=1)
        add_top_labels(ax, [0], [f"{median:.3g}\nn={values.size}"], float(values.max()))
        ax.set_xlim(-0.6, 0.4 + RAINCLOUD_OFFSET + RAINCLOUD_JITTER_WIDTH)
        ax.set_xticks([0])
        ax.set_xticklabels(["tested pairs"])
        data = tested[["response_id", "grna_target", "knockdown_pct"]]

    ax.set_ylabel("Knockdown efficiency (%), 100 x (1 - fold change)")
    fig.tight_layout()
    path = save_figure(fig, outdir, "pysceptre_knockdown_raincloud", data, save)
    plt.close(fig)
    return path


def plot_guides_per_cell(
    n_guides_assigned: pd.DataFrame, outdir: Path, save: bool = True
) -> Path | None:
    """Bar of the number of gRNAs assigned per cell (the realised MOI)."""
    set_style()
    fig, ax = plt.subplots(1, 1, figsize=(5.5, 5.5))
    per_cell = n_guides_assigned["n_guides_assigned"].dropna()

    if per_cell.empty:
        ax.text(0.5, 0.5, "no cells", ha="center", va="center", transform=ax.transAxes)
        data = pd.DataFrame(columns=["n_guides_assigned", "n_cells"])
    else:
        counts = per_cell.astype(int).value_counts().sort_index()
        data = pd.DataFrame(
            {"n_guides_assigned": counts.index, "n_cells": counts.to_numpy()}
        )
        ax.bar(
            data["n_guides_assigned"], data["n_cells"], color=SINGLE_COLOR, width=0.9
        )
        ax.text(
            0.98,
            0.98,
            f"n={int(data['n_cells'].sum())}\nmean={per_cell.mean():.2f}",
            transform=ax.transAxes,
            ha="right",
            va="top",
        )

    ax.set_xlabel("gRNAs assigned per cell")
    ax.set_ylabel("Cells")
    fig.tight_layout()
    path = save_figure(fig, outdir, "pysceptre_guides_per_cell", data, save)
    plt.close(fig)
    return path


def _read_table(path: Path, label: str) -> pd.DataFrame | None:
    """Read a tsv (optionally gzipped), or return None with a printed note."""
    if not path.exists():
        print(f"pysceptre_plots: skipping {label}, missing {path}")
        return None
    return pd.read_csv(path, sep="\t")


def plot_all(
    results_dir: Path | None = None,
    outdir: Path = Path("."),
    alpha: float = 0.05,
    min_cells: int = 50,
    save: bool = True,
    assignment_dir: Path | None = None,
) -> list[Path]:
    """Draw every plot whose input table is present; skip the rest.

    results_dir is inference_pysceptre's output directory
    (cells_per_target.tsv, discovery_results.tsv, calibration_matched.tsv);
    assignment_dir is assign_grnas_pysceptre's (n_guides_assigned.tsv.gz).
    Either may be omitted to run only the other side.
    """
    set_style()
    outdir = Path(outdir)
    produced: list[Path | None] = []

    if results_dir is not None:
        results_dir = Path(results_dir)

        calibration_matched = _read_table(
            results_dir / "calibration_matched.tsv", "calibration QQ"
        )
        if calibration_matched is not None:
            produced.append(
                plot_calibration_qq(calibration_matched, outdir, alpha, save)
            )

        cells_per_target = _read_table(
            results_dir / "cells_per_target.tsv", "cells per target histogram"
        )
        if cells_per_target is not None:
            produced.append(
                plot_cells_per_target(cells_per_target, outdir, min_cells, save)
            )

        discovery_results = _read_table(
            results_dir / "discovery_results.tsv",
            "on-target outcomes, volcano and knockdown raincloud",
        )
        if discovery_results is not None:
            produced.append(plot_on_target_outcomes(discovery_results, outdir, save))
            produced.append(
                plot_on_target_volcano(discovery_results, outdir, alpha, save)
            )
            produced.append(plot_knockdown_raincloud(discovery_results, outdir, save))

    if assignment_dir is not None:
        assignment_dir = Path(assignment_dir)
        n_guides_assigned = _read_table(
            assignment_dir / "n_guides_assigned.tsv.gz", "guides per cell"
        )
        if n_guides_assigned is not None:
            produced.append(plot_guides_per_cell(n_guides_assigned, outdir, save))

    return [path for path in produced if path is not None]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=None,
        help="inference_pysceptre output dir (cells_per_target.tsv, discovery_results.tsv, calibration_matched.tsv)",
    )
    parser.add_argument(
        "--assignment-dir",
        type=Path,
        default=None,
        help="assign_grnas_pysceptre output dir (n_guides_assigned.tsv.gz)",
    )
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--min-cells", type=int, default=50)
    parser.add_argument(
        "--no-save-plots",
        dest="save_plots",
        action="store_false",
        default=True,
        help="Skip writing plot png/pdf/data files (plots are saved by default)",
    )
    args = parser.parse_args()

    if args.results_dir is None and args.assignment_dir is None:
        parser.error("at least one of --results-dir or --assignment-dir is required")

    produced = plot_all(
        results_dir=args.results_dir,
        outdir=args.outdir,
        alpha=args.alpha,
        min_cells=args.min_cells,
        save=args.save_plots,
        assignment_dir=args.assignment_dir,
    )
    print(f"pysceptre_plots: wrote {len(produced)} figure(s) to {args.outdir}")


if __name__ == "__main__":
    main()
