#!/usr/bin/env python3
"""Concatenate measurement-set-filtered RNA AnnData and apply global gene QC."""

import argparse
import math
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from count_matrix_utils import normalize_sparse_index_dtypes
from plot_style import SINGLE_COLOR, categorical_palette, save_figure, set_style, violin_jitter


def validate_feature_index(inputs):
    expected = None
    template_var = None
    for path in inputs:
        current = ad.read_h5ad(path, backed="r")
        index = pd.Index(current.var_names.astype(str))
        if template_var is None:
            template_var = current.var.copy()
        current.file.close()
        if expected is None:
            expected = index
        elif not index.equals(expected):
            raise ValueError(
                "QC-filtered measurement sets do not share the same ordered "
                f"RNA feature index: {path} differs from {inputs[0]}"
            )
    return template_var


def recompute_gene_metrics(adata):
    detected_cells = np.asarray((adata.X > 0).sum(axis=0)).ravel()
    total_counts = np.asarray(adata.X.sum(axis=0)).ravel()
    mean_counts = total_counts / adata.n_obs if adata.n_obs else np.zeros(adata.n_vars)
    adata.var["n_cells_by_counts"] = detected_cells
    adata.var["mean_counts"] = mean_counts
    adata.var["log1p_mean_counts"] = np.log1p(mean_counts)
    adata.var["pct_dropout_by_counts"] = (
        100 * (1 - detected_cells / adata.n_obs) if adata.n_obs else np.nan
    )
    adata.var["total_counts"] = total_counts
    adata.var["log1p_total_counts"] = np.log1p(total_counts)
    return detected_cells


def resolve_min_cells(n_obs, fraction):
    """Resolve the strict fractional support rule used by the pipeline."""
    fraction = float(fraction)
    if not 0 <= fraction < 1:
        raise ValueError("Gene cell-support threshold must be a fraction in [0, 1).")
    return max(1, math.floor(n_obs * fraction) + 1)


def plot_mito_filter(before, after, cutoff, outdir, save=True):
    """Before/after mitochondrial-filter histograms plus a paired boxplot.

    Routed through plot_style.save_figure: writes
    post_concat_mito_before_after.{png,pdf} plus its _data.tsv into outdir.
    """
    set_style()
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
    finite = np.asarray(before, dtype=float)
    finite = finite[np.isfinite(finite)]
    bins = np.linspace(0, max(float(np.percentile(finite, 99.5)), cutoff * 1.1, 1), 61)
    for ax, values, title, color in (
        (axes[0], before, f"Before: {len(before):,} cells", "#60a5fa"),
        (axes[1], after, f"After: {len(after):,} cells", "#34d399"),
    ):
        ax.hist(values, bins=bins, color=color, edgecolor="white")
        ax.axvline(cutoff, color="#059669", linestyle=":", label=f"Fixed maximum ({cutoff:g}%)")
        ax.set(title=title, xlabel="Mitochondrial counts (%)", ylabel="Cells")
        ax.legend(frameon=False)
    boxes = axes[2].boxplot(
        [before, after], tick_labels=["Before", "After"], vert=False,
        showfliers=False, patch_artist=True,
    )
    for patch, color in zip(boxes["boxes"], ("#93c5fd", "#6ee7b7")):
        patch.set_facecolor(color)
    axes[2].axvline(cutoff, color="#059669", linestyle=":", label=f"Fixed maximum ({cutoff:g}%)")
    axes[2].set(title="Before/after distribution", xlabel="Mitochondrial counts (%)")
    axes[2].legend(frameon=False)
    fig.suptitle("Post-concatenation mitochondrial filter")
    fig.tight_layout()
    data = pd.concat(
        [
            pd.DataFrame({"stage": "before", "pct_counts_mt": np.asarray(before, dtype=float)}),
            pd.DataFrame({"stage": "after", "pct_counts_mt": np.asarray(after, dtype=float)}),
        ],
        ignore_index=True,
    )
    save_figure(fig, outdir, "post_concat_mito_before_after", data, save=save)
    plt.close(fig)


def plot_gene_support(detected_cells, required_cells, n_obs, outdir, save=True):
    """Absolute and fractional gene-support histograms.

    Routed through plot_style.save_figure: writes
    post_concat_gene_support.{png,pdf} plus its _data.tsv into outdir.
    """
    set_style()
    detected_cells = np.asarray(detected_cells)
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
    axes[0].hist(detected_cells, bins=70, color="#60a5fa", edgecolor="white")
    axes[0].axvline(required_cells, color="#7c3aed", linestyle="--", label=f"Required cells = {required_cells:,}")
    axes[0].set(xlabel="Cells detecting gene", ylabel="Genes", title="Absolute gene support")
    fractions = detected_cells / n_obs if n_obs else np.zeros_like(detected_cells, dtype=float)
    axes[1].hist(fractions, bins=70, color="#34d399", edgecolor="white")
    axes[1].axvline(required_cells / n_obs if n_obs else 0, color="#7c3aed", linestyle="--", label="Resolved fraction")
    axes[1].set(xlabel="Fraction of retained cells", ylabel="Genes", title="Fractional gene support")
    for ax in axes:
        ax.legend(frameon=False)
    fig.suptitle("Post-concatenation gene-support filter")
    fig.tight_layout()
    data = pd.DataFrame({"detected_cells": detected_cells.astype(float), "fraction": fractions})
    save_figure(fig, outdir, "post_concat_gene_support", data, save=save)
    plt.close(fig)


def plot_qc_violins_by_measurement_set(obs, pct_mito, outdir, save_plots=True):
    """Per-measurement-set violins of total_counts, n_genes_by_counts, pct_counts_mt.

    One panel per metric (metrics absent from obs are skipped), violins
    ordered by measurement set (the "batch" column) with jittered points and
    median/n labels (plot_style.violin_jitter draws both). The mitochondrial
    panel also draws the pipeline's QC_pct_mito cutoff as a black dashed
    line; there is no single known threshold for total_counts or
    n_genes_by_counts at this concatenated stage, so those two panels show
    only the distributions. Returns None without plotting when "batch" or
    none of the three metrics are present in obs (for example when QC is
    deferred before per-cell metrics exist), rather than raising.
    """
    all_metrics = [
        ("total_counts", "Total RNA UMIs per cell"),
        ("n_genes_by_counts", "Detected genes per cell"),
        ("pct_counts_mt", "Mitochondrial counts (%)"),
    ]
    metrics = [(column, label) for column, label in all_metrics if column in obs.columns]
    if "batch" not in obs.columns or not metrics:
        print("post_concat_qc_violins: skipped (missing measurement-set or metric columns)")
        return None

    order = sorted(obs["batch"].astype(str).unique())
    n_sets = len(order)
    # categorical_palette has 40 distinct colors; beyond that, color would only
    # repeat, and the x-axis labels already name each set, so use one color.
    palette = categorical_palette(order) if n_sets <= 40 else dict.fromkeys(order, SINGLE_COLOR)
    # One panel per row (not side by side): at dense set counts (e.g. 26
    # measurement sets) a wide single row leaves each violin only a sliver,
    # which crowds the median/n labels above it even after add_top_labels'
    # own overlap-driven rotation.
    panel_width = max(4, 0.6 * n_sets)
    fig, axes = plt.subplots(len(metrics), 1, figsize=(panel_width, 6 * len(metrics)), squeeze=False)
    axes = axes[:, 0]
    rotate_labels = n_sets > 8 or any(len(level) > 10 for level in order)

    # Subsample each measurement set to at most 3000 cells (seed 0) before
    # writing the plotted-data tsv, so the saved table stays small for runs
    # with tens of thousands of cells across dozens of measurement sets; the
    # violin body and median themselves are always drawn from every cell.
    rng = np.random.default_rng(0)
    long_rows = []
    for ax, (column, label) in zip(axes, metrics):
        df = pd.DataFrame({
            "measurement_set": obs["batch"].astype(str),
            column: pd.to_numeric(obs[column], errors="coerce"),
        })
        violin_jitter(ax, df, column, "measurement_set", order, palette, seed=0, annotate=True)
        if column == "pct_counts_mt" and np.isfinite(pct_mito):
            ax.axhline(pct_mito, color="black", linestyle="--", linewidth=1, label=f"QC_pct_mito = {pct_mito:g}%")
            # Lower right: the median/n labels already occupy the top of the panel.
            ax.legend(frameon=False, loc="lower right")
        ax.set_ylabel(label)
        ax.set_xlabel("Measurement set")
        if rotate_labels:
            ax.tick_params(axis="x", rotation=90)
        for group in order:
            values = df.loc[df["measurement_set"] == group, column].dropna().to_numpy(dtype=float)
            if values.size == 0:
                continue
            if values.size > 3000:
                values = rng.choice(values, size=3000, replace=False)
            long_rows.append(pd.DataFrame({"measurement_set": group, "metric": column, "value": values}))
    fig.tight_layout()
    data = (
        pd.concat(long_rows, ignore_index=True)
        if long_rows
        else pd.DataFrame(columns=["measurement_set", "metric", "value"])
    )
    outdir = Path(outdir)
    if save_plots and data.empty:
        outdir.mkdir(parents=True, exist_ok=True)
        fig.savefig(outdir / "post_concat_qc_violins.png", facecolor="white", dpi=300, bbox_inches="tight")
        plt.close(fig)
        return None
    data_path = save_figure(fig, outdir, "post_concat_qc_violins", data, save=save_plots)
    plt.close(fig)
    return data_path


def plot_post_concat_flow(flow, outdir, save=True):
    """Sequential mitochondrial/gene-support filter-flow diagram.

    Routed through plot_style.save_figure: writes
    post_concat_qc_filter_flow.{png,pdf} plus its _data.tsv (the flow table
    itself) into outdir. The caller separately writes the same flow table as
    post_concat_qc_filter_flow.tsv, the stable audit artifact other tooling
    reads; this function's _data.tsv sibling is the plot-transparency copy.
    """
    set_style()
    fig, ax = plt.subplots(figsize=(13, 7.5))
    ax.axis("off")
    y = 0.9
    for index, row in flow.iterrows():
        if index:
            ax.annotate("", xy=(0.5, y + 0.03), xytext=(0.5, y + 0.12), arrowprops={"arrowstyle": "->", "color": "#64748b"})
        ax.text(
            0.5, y,
            f"{row['filter']}\n{row['threshold']}\n{int(row['before']):,} → {int(row['after']):,} {row['unit']} ({int(row['removed']):,} removed)",
            ha="center", va="center",
            bbox={"boxstyle": "round,pad=0.55", "facecolor": "#f8fafc", "edgecolor": "#2563eb"},
        )
        y -= 0.35
    fig.suptitle("Post-concatenation QC flow")
    fig.tight_layout()
    save_figure(fig, outdir, "post_concat_qc_filter_flow", flow, save=save)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", nargs="+")
    parser.add_argument("--output", default="filtered_anndata.h5ad")
    parser.add_argument("--qc-dir", type=Path, default=Path("post_concat_qc"))
    parser.add_argument("--pct-mito", type=float, default=15)
    parser.add_argument("--min-cells-fraction", type=float, default=0.05)
    parser.add_argument("--defer-global-qc", action="store_true",
                        help="Preserve raw counts until guide/HTO intersection and clone QC")
    parser.add_argument(
        "--no-save-plots", dest="save_plots", action="store_false", default=True,
        help="Skip writing QC plot png/pdf/data files (plots are saved by default)",
    )
    args = parser.parse_args()
    set_style()
    inputs = sorted(map(Path, args.inputs), key=lambda path: path.name)
    if not inputs:
        parser.error("At least one filtered measurement-set AnnData is required")
    template_var = validate_feature_index(inputs)
    ad.experimental.concat_on_disk(
        inputs,
        join="outer",
        # AnnData 0.11 cannot write pandas Series from merge="first" in
        # concat_on_disk. Feature indices are validated above, so restore the
        # first measurement set's feature metadata explicitly after concat.
        merge=None,
        index_unique=None,
        out_file=Path(args.output),
    )
    combined = ad.read_h5ad(args.output)
    combined.var = template_var.loc[combined.var_names].copy()
    if not combined.obs_names.is_unique:
        raise ValueError("Per-measurement-set QC produced duplicate qualified cell barcodes")
    if "batch" in combined.obs:
        combined.obs["batch_number"] = combined.obs["batch"].factorize()[0] + 1
    combined.X = normalize_sparse_index_dtypes(combined.X)
    if not 0 <= args.pct_mito <= 100:
        raise ValueError("Mitochondrial percentage cutoff must be in [0, 100]")
    if "pct_counts_mt" not in combined.obs:
        raise ValueError("Per-measurement-set QC did not provide pct_counts_mt")
    args.qc_dir.mkdir(parents=True, exist_ok=True)
    plot_qc_violins_by_measurement_set(
        combined.obs,
        np.nan if args.defer_global_qc else args.pct_mito,
        args.qc_dir,
        save_plots=args.save_plots,
    )
    if args.defer_global_qc:
        combined.write_h5ad(args.output)
        (args.qc_dir / "global_qc_deferred.txt").write_text(
            "MT and fractional gene support are deferred to post-assignment QC.\n")
        return
    cells_before = combined.n_obs
    mito_before = pd.to_numeric(combined.obs["pct_counts_mt"], errors="coerce").to_numpy(dtype=float)
    mito_keep = mito_before < args.pct_mito
    combined = combined[mito_keep].copy()
    mito_after = pd.to_numeric(combined.obs["pct_counts_mt"], errors="coerce").to_numpy(dtype=float)
    plot_mito_filter(
        mito_before, mito_after, args.pct_mito, args.qc_dir, save=args.save_plots,
    )

    detected_cells = recompute_gene_metrics(combined)
    required_cells = resolve_min_cells(combined.n_obs, args.min_cells_fraction)
    genes_before = combined.n_vars
    plot_gene_support(
        detected_cells, required_cells, combined.n_obs, args.qc_dir, save=args.save_plots,
    )
    combined = combined[:, detected_cells >= required_cells].copy()
    recompute_gene_metrics(combined)
    combined.write_h5ad(args.output)
    flow = pd.DataFrame([
        {
            "step_order": 1,
            "filter": "QC_pct_mito",
            "threshold": f"pct_counts_mt < {args.pct_mito:g}%",
            "before": cells_before,
            "after": combined.n_obs,
            "removed": cells_before - combined.n_obs,
            "unit": "cells",
        },
        {
            "step_order": 2,
            "filter": "QC_min_cells_per_gene",
            "threshold": f"detected cells >= {required_cells:,} (strictly > {args.min_cells_fraction:g} of retained cells)",
            "before": genes_before,
            "after": combined.n_vars,
            "removed": genes_before - combined.n_vars,
            "unit": "genes",
        },
    ])
    flow.to_csv(args.qc_dir / "post_concat_qc_filter_flow.tsv", sep="\t", index=False)
    plot_post_concat_flow(flow, args.qc_dir, save=args.save_plots)
    print(
        f"Concatenated {len(inputs)} QC-filtered measurement sets; retained "
        f"{combined.n_obs}/{cells_before} cells after mitochondrial QC and "
        f"{combined.n_vars}/{genes_before} genes after fractional support QC"
    )


if __name__ == "__main__":
    main()
