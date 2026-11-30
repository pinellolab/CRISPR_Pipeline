#!/usr/bin/env python
"""Assign gRNAs to cells on the whole-run MuData with pysceptre's mixture method.

Unlike the CLEANSER/SCEPTRE(R) branches, this runs once on the pooled,
whole-run MuData (no per-measurement-set split via ``prepare_assignment``):
pysceptre's mixture model conditions on covariates (``batch`` by default), so
splitting by measurement set first would only throw that signal away.

Covariates follow sceptre's own covariate frame: per-cell response (gene) UMI
totals and detected-gene counts from ``gene.obs``, per-cell gRNA UMI totals
and nonzero counts computed from the raw guide matrix, plus whichever
categorical columns are requested (``batch`` by default). Categorical columns
are looked up in the top-level ``obs`` first, then in ``gene.obs``.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import mudata as mu
import numpy as np
import pandas as pd
import pysceptre
from count_matrix_utils import describe_matrix, to_sparse_counts
from intended_target_key_utils import _control_mask
from pysceptre_utils import (
    assign_grnas_mixture_parallel,
    build_covariate_frame,
    build_design_matrix,
    check_integer_counts,
)
from scipy import sparse

REQUIRED_GENE_OBS_COLUMNS = ("total_gene_umis", "num_expressed_genes")


def resolve_categorical_covariates(mdata, columns) -> pd.DataFrame:
    """One column per name in ``columns``, read from obs, falling back to gene.obs.

    Raises:
        ValueError: naming the first column found in neither place.
    """
    gene_obs = mdata.mod["gene"].obs
    frame = {}
    for column in columns:
        if column in mdata.obs.columns:
            frame[column] = mdata.obs[column].to_numpy()
        elif column in gene_obs.columns:
            frame[column] = gene_obs[column].to_numpy()
        else:
            raise ValueError(
                f"categorical covariate {column!r} not found in obs or gene.obs"
            )
    return pd.DataFrame(frame, index=mdata.obs_names)


def is_non_targeting_guide(guide_var: pd.DataFrame) -> np.ndarray:
    """Boolean array, True for control guides.

    Uses the pipeline's own control definition
    (``intended_target_key_utils._control_mask``, which
    ``resolve_inference_mode`` and the SCEPTRE(R) branch also use): a guide is
    a control if ``targeting`` parses as false (string values such as
    ``"False"`` included), if its ``type`` is safe-targeting, non-targeting or
    negative control, or if its ``intended_target_name`` is ``non-targeting``
    or starts with ``non-targeting|``. Without a ``targeting`` column only the
    type and name rules apply (``_control_mask`` alone would call every guide
    a control there).
    """
    var = guide_var
    if "targeting" not in var.columns:
        var = var.assign(targeting=True)
    return _control_mask(var).to_numpy(dtype=bool)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "mudata_input", help="whole-run MuData with raw guide.X and gene.obs totals"
    )
    parser.add_argument(
        "mudata_output",
        help="output path; a copy of the input with the assignment layer added",
    )
    parser.add_argument(
        "--outdir",
        default="pysceptre_assignment",
        help="directory for the per-run tables",
    )
    parser.add_argument(
        "--categorical-covariates",
        default="batch",
        help="comma-separated obs columns entered as categorical (treatment-coded) covariates",
    )
    parser.add_argument("--probability-threshold", type=float, default=0.8)
    parser.add_argument("--n-nonzero-cells-cutoff", type=int, default=10)
    parser.add_argument("--backup-threshold", type=float, default=5)
    parser.add_argument("--n-jobs", type=int, default=1)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    categorical_cols = [
        c.strip() for c in args.categorical_covariates.split(",") if c.strip()
    ]
    if not categorical_cols:
        raise ValueError("--categorical-covariates must name at least one column")

    print(f"Reading {args.mudata_input}...", flush=True)
    mdata = mu.read_h5mu(args.mudata_input)
    gene = mdata.mod["gene"]
    guide = mdata.mod["guide"]

    missing_gene_cols = [
        c for c in REQUIRED_GENE_OBS_COLUMNS if c not in gene.obs.columns
    ]
    if missing_gene_cols:
        raise ValueError(f"gene.obs is missing required column(s): {missing_gene_cols}")

    # n_guides_assigned.tsv.gz keys cells by measurement set; check before the
    # mixture fit, the slow step, rather than after it.
    if "batch" not in mdata.obs.columns:
        raise ValueError(
            "obs is missing required column 'batch' (the measurement-set id)"
        )

    grna_matrix = sparse.csr_matrix(guide.X).T.tocsr()  # (n_grnas, n_cells)
    check_integer_counts(grna_matrix, "guide matrix")
    grna_ids = list(guide.var_names)

    extra = resolve_categorical_covariates(mdata, categorical_cols)
    covariate_frame = build_covariate_frame(
        gene.obs["total_gene_umis"].to_numpy(),
        gene.obs["num_expressed_genes"].to_numpy(),
        grna_matrix,
        extra,
        categorical_cols,
    )
    design_matrix, design_names = build_design_matrix(covariate_frame, categorical_cols)
    print(f"design: {' + '.join(design_names)}", flush=True)

    mixture = assign_grnas_mixture_parallel(
        grna_matrix,
        grna_ids,
        design_matrix,
        n_jobs=args.n_jobs,
        probability_threshold=args.probability_threshold,
        n_nonzero_cells_cutoff=args.n_nonzero_cells_cutoff,
        backup_threshold=args.backup_threshold,
    )

    assigned_cells_x_guides = to_sparse_counts(mixture.assigned.T.tocsr())
    print(describe_matrix(assigned_cells_x_guides, "guide_assignment"))
    n_guides_assigned = np.asarray((assigned_cells_x_guides > 0).sum(axis=1)).ravel()

    guide.layers["guide_assignment"] = assigned_cells_x_guides
    guide.obs["n_guides_assigned"] = n_guides_assigned.astype(int)

    n_backup = int((mixture.fits["method"] == "backup").sum())
    is_nt_guide = is_non_targeting_guide(guide.var)
    n_nt_assigned = np.asarray(
        (assigned_cells_x_guides[:, is_nt_guide] > 0).sum(axis=1)
    ).ravel()
    nt_only = (n_guides_assigned > 0) & (n_nt_assigned == n_guides_assigned)

    mdata.uns["pysceptre_assignment"] = {
        "pysceptre_version": pysceptre.__version__,
        "probability_threshold": args.probability_threshold,
        "n_nonzero_cells_cutoff": args.n_nonzero_cells_cutoff,
        "backup_threshold": args.backup_threshold,
        "categorical_covariates": categorical_cols,
        "design": design_names,
        "n_jobs": args.n_jobs,
    }

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    mixture.fits.to_csv(outdir / "mixture_fits.tsv.gz", sep="\t", index=False)

    n_guides_table = pd.DataFrame(
        {
            "barcode": mdata.obs_names.to_numpy(),
            "measurement_set": mdata.obs["batch"].to_numpy(),
            "n_guides_assigned": n_guides_assigned.astype(int),
            "nt_only": nt_only,
        }
    )
    n_guides_table.to_csv(outdir / "n_guides_assigned.tsv.gz", sep="\t", index=False)

    n_cells_assigned = int((n_guides_assigned > 0).sum())
    summary = pd.DataFrame(
        [
            {
                "pysceptre_version": pysceptre.__version__,
                "n_cells": int(mdata.n_obs),
                "n_guides": len(grna_ids),
                "n_cells_assigned": n_cells_assigned,
                "frac_cells_assigned": n_cells_assigned / mdata.n_obs
                if mdata.n_obs
                else 0.0,
                "mean_guides_per_cell": float(n_guides_assigned.mean())
                if len(n_guides_assigned)
                else 0.0,
                "n_cells_nt_only": int(nt_only.sum()),
                "n_guides_backup_rule": n_backup,
                "design": " + ".join(design_names),
            }
        ]
    )
    summary.to_csv(outdir / "guide_assignment_summary.tsv", sep="\t", index=False)

    print(
        f"Writing {args.mudata_output} ({mdata.n_obs:,} cells, {len(grna_ids):,} guides, "
        f"{n_cells_assigned:,} cells with >=1 assigned guide)...",
        flush=True,
    )
    mdata.write(args.mudata_output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
