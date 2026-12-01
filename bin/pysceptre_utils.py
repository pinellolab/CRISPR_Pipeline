#!/usr/bin/env python
"""Shared statistics helpers for pysceptre guide assignment and inference.

pysceptre ports sceptre's statistical engine (mixture assignment, discovery,
calibration) but not sceptre's cell-level QC or formula handling. The
functions here fill those gaps: parallelising mixture assignment over gRNA
chunks, building the covariate/design matrices pysceptre's GLMs expect,
reproducing sceptre's cell-wise QC quantile filters, Benjamini-Hochberg
adjustment and the matched negative-control calibration check.

All thresholds and seeds are passed in by the caller (the pipeline's
nextflow.config / CLI args resolve them); this module holds no project- or
dataset-specific defaults.
"""

from __future__ import annotations

import multiprocessing as mp
from collections.abc import Sequence

import numpy as np
import pandas as pd
from pysceptre import assign_grnas_mixture
from pysceptre.assignment.design import cell_count_covariates
from pysceptre.assignment.mixture import MixtureResult
from scipy import sparse, stats
from threadpoolctl import threadpool_limits

GROUP_NAME_SEPARATOR = "&"
DEFAULT_MAX_TRIES_PER_GENE = 100
DEFAULT_LOG_COLS = (
    "response_n_nonzero",
    "response_n_umis",
    "grna_n_nonzero",
    "grna_n_umis",
)
# Median of the chi-square distribution with 1 degree of freedom, the null
# expectation used to scale lambda_gc.
CHI2_1_MEDIAN = stats.chi2.ppf(0.5, df=1)


def check_integer_counts(matrix, name: str) -> None:
    """Raise unless matrix holds raw, non-negative integer counts.

    pysceptre's Poisson GLM and mixture model assume raw UMI counts; a
    normalized or log-transformed matrix would silently fit nonsense.
    """
    data = matrix.data if sparse.issparse(matrix) else np.asarray(matrix)
    if not (np.all(data >= 0) and np.all(np.mod(data, 1) == 0)):
        raise ValueError(f"{name} is not raw integer counts")


# Set in the parent before forking, so workers read the matrices without
# pickling them through the multiprocessing queue.
_MIXTURE_SHARED: dict = {}


def _mixture_chunk(rows):
    shared = _MIXTURE_SHARED
    with threadpool_limits(limits=1):
        return assign_grnas_mixture(
            shared["grna_matrix"][rows],
            [shared["grna_ids"][i] for i in rows],
            shared["covariate_matrix"],
            **shared["kwargs"],
        )


def assign_grnas_mixture_parallel(
    grna_matrix, grna_ids, covariate_matrix, n_jobs=1, **kwargs
) -> MixtureResult:
    """pysceptre.assign_grnas_mixture split over gRNA chunks in forked workers.

    Each gRNA's Poisson GLM and EM fit are independent of every other gRNA
    (pysceptre fits one model per gRNA), so splitting the rows changes
    nothing but runtime. Results are reassembled in input order.
    """
    grna_matrix = sparse.csr_matrix(grna_matrix)
    n_grnas = grna_matrix.shape[0]
    if n_jobs <= 1 or n_grnas < 2 * n_jobs:
        return assign_grnas_mixture(grna_matrix, grna_ids, covariate_matrix, **kwargs)
    # Several chunks per worker so gRNAs with many nonzero cells do not leave
    # other workers idle while they finish.
    chunks = [c for c in np.array_split(np.arange(n_grnas), n_jobs * 8) if c.size]
    _MIXTURE_SHARED.update(
        grna_matrix=grna_matrix,
        grna_ids=list(grna_ids),
        covariate_matrix=covariate_matrix,
        kwargs=kwargs,
    )
    try:
        with mp.get_context("fork").Pool(n_jobs) as pool:
            parts = pool.map(_mixture_chunk, chunks)
    finally:
        _MIXTURE_SHARED.clear()
    return MixtureResult(
        assigned=sparse.vstack([p.assigned for p in parts], format="csr"),
        posterior=sparse.vstack([p.posterior for p in parts], format="csr"),
        posterior_zero=np.concatenate([p.posterior_zero for p in parts]),
        fits=pd.concat([p.fits for p in parts], ignore_index=True),
        grna_ids=tuple(g for p in parts for g in p.grna_ids),
    )


def build_covariate_frame(
    response_n_umis,
    response_n_nonzero,
    grna_matrix,
    extra: pd.DataFrame,
    categorical_cols: Sequence[str],
) -> pd.DataFrame:
    """sceptre's covariate_data_frame: per-cell count covariates plus extras.

    response_n_umis and response_n_nonzero are precomputed by the caller (the
    pipeline already carries per-cell RNA totals in obs); gRNA n_nonzero/
    n_umis are computed here from grna_matrix. Column order matches sceptre's
    (response_n_nonzero, response_n_umis, grna_n_nonzero, grna_n_umis, then
    extras), which fixes the design matrix's column order.

    Args:
        response_n_umis: per-cell total response (gene) UMIs, matrix column order.
        response_n_nonzero: per-cell number of nonzero response genes, matrix column order.
        grna_matrix: (n_grnas, n_cells) raw gRNA UMI counts.
        extra: DataFrame with one row per cell, in matrix column order.
        categorical_cols: columns of extra converted to categories (as.factor() in the R
            script) so they enter the design matrix as treatment dummies rather than numeric.
    """
    n_cells = grna_matrix.shape[1]
    response_n_umis = np.asarray(response_n_umis)
    response_n_nonzero = np.asarray(response_n_nonzero)
    if response_n_umis.shape[0] != n_cells or response_n_nonzero.shape[0] != n_cells:
        raise ValueError(
            "response_n_umis/response_n_nonzero must have one value per gRNA matrix column"
        )
    if len(extra) != n_cells:
        raise ValueError("extra must have one row per cell")
    grna_n_nonzero, grna_n_umis = cell_count_covariates(grna_matrix)
    frame = pd.DataFrame(
        {
            "response_n_nonzero": response_n_nonzero,
            "response_n_umis": response_n_umis,
            "grna_n_nonzero": grna_n_nonzero,
            "grna_n_umis": grna_n_umis,
        }
    )
    extras = extra.reset_index(drop=True).copy()
    for col in categorical_cols:
        extras[col] = pd.Categorical(extras[col].astype(str))
    return pd.concat([frame, extras], axis=1)


def build_design_matrix(
    frame: pd.DataFrame,
    categorical_cols: Sequence[str],
    log_cols: Sequence[str] = DEFAULT_LOG_COLS,
) -> tuple[np.ndarray, list[str]]:
    """Build a design matrix from frame without pysceptre's auto-formula.

    pysceptre's design_from_covariates auto-formula drops any non-count
    covariate with 15 or more distinct values, which silently drops
    measurement-set/replicate covariates with many levels. This builds the
    matrix directly instead:

    - intercept first;
    - np.log(x) of each log_cols column present in frame, in frame order
      (np.log(x + 1) if any value in that column is 0);
    - every other numeric column, in frame order, entered as-is;
    - every categorical_cols column as treatment dummies, the first level
      (sorted string order) held out as the reference, regardless of how
      many levels it has;
    - constant columns (including a single-level categorical, which yields
      no dummy columns at all) are dropped before the rank check.

    Raises:
        ValueError: if the resulting matrix is rank deficient.

    Returns:
        (X, names): X is float64, names has one entry per column of X in the
        order intercept, log columns, other numeric columns, dummies.
    """
    n_cells = len(frame)
    columns = [np.ones(n_cells, dtype=np.float64)]
    names = ["intercept"]

    log_cols_present = [c for c in log_cols if c in frame.columns]
    for col in log_cols_present:
        values = frame[col].to_numpy(dtype=np.float64)
        if np.any(values == 0):
            columns.append(np.log(values + 1))
        else:
            columns.append(np.log(values))
        names.append(f"log_{col}")

    categorical_set = set(categorical_cols)
    log_set = set(log_cols_present)
    other_numeric_cols = [
        c for c in frame.columns if c not in log_set and c not in categorical_set
    ]
    for col in other_numeric_cols:
        values = frame[col].to_numpy(dtype=np.float64)
        if not np.all(np.isfinite(values)):
            raise ValueError(f"non-finite values in covariate {col!r}")
        columns.append(values)
        names.append(col)

    for col in categorical_cols:
        series = frame[col].astype(str)
        levels = sorted(series.unique())
        for level in levels[1:]:
            columns.append((series == level).to_numpy(dtype=np.float64))
            names.append(f"{col}_{level}")

    X = np.column_stack(columns).astype(np.float64)

    # Drop constant columns (the intercept is always kept).
    keep = [0]
    for i in range(1, X.shape[1]):
        col = X[:, i]
        if not np.all(col == col[0]):
            keep.append(i)
    X = X[:, keep]
    names = [names[i] for i in keep]

    rank = int(np.linalg.matrix_rank(X))
    if rank < X.shape[1]:
        raise ValueError(
            f"design matrix is rank deficient ({rank} < {X.shape[1]}) for columns: {names}"
        )
    return X, names


def cellwise_qc_mask(
    response_n_umis,
    response_n_nonzero,
    n_umis_range=(0.01, 0.99),
    n_nonzero_range=(0.01, 0.99),
) -> np.ndarray:
    """Cells kept by sceptre::run_qc()'s cell-wise filters (sceptre 0.10.2).

    sceptre removes cells strictly below/above the given quantiles (R's
    default type 7, which is numpy's "linear") of response_n_umis and of
    response_n_nonzero.

    Returns:
        Boolean array over cells, True for cells retained.
    """

    def outside(values, prob_range):
        lo, hi = np.quantile(values, prob_range)
        return (values < lo) | (values > hi)

    response_n_umis = np.asarray(response_n_umis)
    response_n_nonzero = np.asarray(response_n_nonzero)
    removed = outside(response_n_umis, n_umis_range) | outside(
        response_n_nonzero, n_nonzero_range
    )
    return ~removed


def subset_cell_sets(cell_sets: dict, keep_mask) -> dict:
    """Re-index {name: 0-based cell indices} onto the cells kept by keep_mask."""
    keep_mask = np.asarray(keep_mask, dtype=bool)
    new_index = np.full(keep_mask.size, -1, dtype=np.int64)
    new_index[keep_mask] = np.arange(int(keep_mask.sum()), dtype=np.int64)
    out = {}
    for name, idx in cell_sets.items():
        remapped = new_index[idx]
        out[name] = remapped[remapped >= 0]
    return out


def add_bh_columns(results: pd.DataFrame, alpha, p_col="p_value") -> pd.DataFrame:
    """Add Benjamini-Hochberg adjusted p-values and a significance call.

    NaN p-values (pairs that failed pairwise QC) are excluded from the
    adjustment and stay NaN, matching sceptre, which adjusts over QC-passing
    pairs only.

    A degenerate GLM fit can also hand back a p-value scipy's
    ``false_discovery_control`` rejects outright: +-inf (a resampling
    approximation blowing up) or a finite value just outside [0, 1] (a
    parametric fit overshooting slightly -- the same thing
    ``merge_sceptre_chunk_results._bh_adjust`` clips for R SCEPTRE). Either
    one would otherwise raise and take down the whole inference run for one
    bad fit among thousands. +-inf is treated as untested, the same as a
    pre-existing NaN (excluded from the family, ``p_value_bh`` stays NaN);
    a finite out-of-range value is clipped into [0, 1] -- a p-value above 1
    or below 0 is non-significant either way, so clipping changes no call,
    it only lets the adjustment run. Both counts are recorded on
    ``results.attrs`` (``n_nonfinite_p``, ``n_clipped_p``) so a caller can
    report them rather than this happening silently.
    """
    results = results.copy()
    p_raw = pd.to_numeric(results[p_col], errors="coerce").to_numpy(dtype=float)

    is_nonfinite = np.isinf(p_raw)
    n_nonfinite_p = int(is_nonfinite.sum())
    if n_nonfinite_p:
        print(
            f"  {n_nonfinite_p} non-finite p-value(s) (+-inf) treated as untested before BH",
            flush=True,
        )
        p_raw = np.where(is_nonfinite, np.nan, p_raw)

    tested = ~np.isnan(p_raw)
    out_of_range = tested & ((p_raw < 0) | (p_raw > 1))
    n_clipped_p = int(out_of_range.sum())
    if n_clipped_p:
        worst = float(
            max(
                float(np.max(p_raw[tested] - 1)),
                float(np.max(-p_raw[tested])),
                0.0,
            )
        )
        print(
            f"  clipping {n_clipped_p} p-value(s) outside [0, 1] into range "
            f"(largest excursion {worst:.3g}) before BH",
            flush=True,
        )
        p_raw = np.clip(p_raw, 0.0, 1.0)

    p_adj = np.full(len(results), np.nan)
    if tested.any():
        p_adj[tested] = stats.false_discovery_control(p_raw[tested], method="bh")
    results["p_value_bh"] = p_adj
    results["significant"] = results["p_value_bh"] < alpha
    if "fold_change" in results.columns:
        results["log_2_fold_change"] = np.log2(results["fold_change"])
    results.attrs["n_nonfinite_p"] = n_nonfinite_p
    results.attrs["n_clipped_p"] = n_clipped_p
    return results


def _group_n_cells(members: list[str], ntc_grna_cells: dict) -> int:
    """Cells carrying at least one guide of the group (union of member cells)."""
    parts = [np.asarray(ntc_grna_cells[g]) for g in members]
    if not parts:
        return 0
    return int(np.unique(np.concatenate(parts)).size)


def build_matched_calibration_pairs(
    responses: Sequence[str],
    ntc_grna_cells: dict,
    group_size: int,
    n_groups_per_gene: int,
    min_cells: int,
    seed: int,
    max_tries_per_gene: int = DEFAULT_MAX_TRIES_PER_GENE,
) -> pd.DataFrame:
    """Pair each response gene with n_groups_per_gene random NTC guide groups.

    Args:
        responses: response genes to calibrate, normally the response genes
            of the discovery pairs that passed QC. Duplicates are tested once.
        ntc_grna_cells: {non-targeting guide id: cell indices} on the cells
            used for testing (after cell-wise QC).
        group_size: NTC guides per synthetic target (median guides per real
            target unit).
        n_groups_per_gene: groups paired with each response gene. The groups
            of one gene are mutually disjoint (no shared guide); groups are
            drawn independently per gene, so a guide or group may repeat
            across genes.
        min_cells: a group is kept only if the union of its guides' cells
            reaches this, the same rule discovery targets must pass.
        seed: seed for numpy's default_rng; the same inputs and seed give the
            same pairs.
        max_tries_per_gene: draws allowed per gene before the missing groups
            are recorded as a shortfall instead of drawing forever.

    Returns:
        DataFrame with columns response_id and grna_target ("&"-joined,
        sorted NTC guide ids). attrs["n_groups_shortfall"] is the number of
        groups that could not be filled (summed over genes),
        attrs["n_genes_with_shortfall"] the number of genes affected.
    """
    if group_size < 1:
        raise ValueError(f"group_size must be >= 1, got {group_size}")
    if n_groups_per_gene < 1:
        raise ValueError(f"n_groups_per_gene must be >= 1, got {n_groups_per_gene}")
    ntc_ids = sorted(ntc_grna_cells)
    bad_ids = [g for g in ntc_ids if GROUP_NAME_SEPARATOR in g]
    if bad_ids:
        raise ValueError(
            f"NTC guide ids may not contain {GROUP_NAME_SEPARATOR!r}: {bad_ids[:3]}"
        )
    if group_size > len(ntc_ids):
        raise ValueError(
            f"group_size ({group_size}) exceeds the number of NTC guides ({len(ntc_ids)})"
        )

    rng = np.random.default_rng(seed)
    unique_responses = list(dict.fromkeys(responses))
    rows = []
    n_shortfall = 0
    n_genes_short = 0
    for response_id in unique_responses:
        used: set[str] = set()
        n_kept = 0
        n_tries = 0
        while n_kept < n_groups_per_gene and n_tries < max_tries_per_gene:
            available = [g for g in ntc_ids if g not in used]
            if len(available) < group_size:
                break
            n_tries += 1
            picked = rng.choice(len(available), size=group_size, replace=False)
            members = sorted(available[i] for i in picked)
            if _group_n_cells(members, ntc_grna_cells) < min_cells:
                continue
            used.update(members)
            rows.append(
                {
                    "response_id": response_id,
                    "grna_target": GROUP_NAME_SEPARATOR.join(members),
                }
            )
            n_kept += 1
        if n_kept < n_groups_per_gene:
            n_shortfall += n_groups_per_gene - n_kept
            n_genes_short += 1

    pairs = pd.DataFrame(rows, columns=["response_id", "grna_target"])
    pairs.attrs["n_groups_shortfall"] = n_shortfall
    pairs.attrs["n_genes_with_shortfall"] = n_genes_short
    return pairs


def _lambda_gc(p: np.ndarray) -> float:
    """Genomic control inflation: median chi-square (1 df) of p over its null median."""
    p = np.asarray(p, dtype=float)
    p = p[np.isfinite(p)]
    if p.size == 0:
        return float("nan")
    chi2 = stats.chi2.isf(np.clip(p, 1e-300, 1.0), df=1)
    return float(np.median(chi2) / CHI2_1_MEDIAN)


def calibration_summary(p_values, alpha) -> dict:
    """Summary of calibration p-values, which should be Uniform(0, 1) under the null.

    NaN p-values (untested pairs) are dropped first.

    Returns:
        dict with n (finite p-values), frac_p_lt_0.05 (fraction below 0.05),
        n_bh_rejections (Benjamini-Hochberg rejections at alpha) and
        lambda_gc (median chi-square 1 df of p divided by its null median).
    """
    p = np.asarray(p_values, dtype=float)
    p = p[np.isfinite(p)]
    if np.any((p < 0) | (p > 1)):
        raise ValueError("p values must lie in [0, 1]")
    n = int(p.size)
    if n == 0:
        return {
            "n": 0,
            "frac_p_lt_0.05": float("nan"),
            "n_bh_rejections": 0,
            "lambda_gc": float("nan"),
        }
    p_bh = stats.false_discovery_control(p, method="bh")
    return {
        "n": n,
        "frac_p_lt_0.05": float(np.mean(p < 0.05)),
        "n_bh_rejections": int(np.sum(p_bh < alpha)),
        "lambda_gc": _lambda_gc(p),
    }
