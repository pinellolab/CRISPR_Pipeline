#!/usr/bin/env python
"""Per-element and per-guide discovery inference with pysceptre 0.6.0.

Ports the cellwise QC, min-cells-per-target gate, pairwise QC and matched
negative-control calibration of the pysceptre guide-assignment reference
pipeline to the generic ``uns['pairs_to_test']`` pairs this pipeline builds
for any inference method (SCEPTRE(R), PerTurbo or, here, pysceptre).

Per-element tests use the union of a target's guides' assigned cells
(``intended_target_key`` as pysceptre's ``grna_target``); per-guide tests
(``--per-guide true``) additionally test each targeting guide on its own
cells, as a singleton target named after the guide. Tests run at pair grain:
every (target, gene) and every (guide, gene) pair in ``pairs_to_test`` is its
own test with its own p-value, so an element paired with several genes (a cis
window, say) is tested against each of them, and Benjamini-Hochberg runs over
the number of pairs actually tested. Both go through the same
cellwise QC -> min-cells-per-target gate -> pairwise QC -> discovery pipeline,
and the per-element pairs that pass pairwise QC feed a matched calibration
check against random groups of non-targeting guides
(``pysceptre.run_calibration_check(negative_control_pairs=...)``).

The MOI and control group are never guessed here: they come from
``resolve_inference_mode``'s JSON (``--mode-json``), which is also what
PerTurbo and SCEPTRE(R) read, so all methods analyse the same design.
"""

from __future__ import annotations

import argparse
import json
import re
import time
from pathlib import Path

import mudata as mu
import numpy as np
import pandas as pd
import pysceptre
from analysis_output_formatting import (
    format_element_output,
    format_guide_output,
    make_h5mu_safe_dataframe,
)
from assign_grnas_pysceptre import is_non_targeting_guide
from pysceptre.assignment import cells_by_grna, cells_by_target
from pysceptre.pipeline.api import nt_cell_pool
from pysceptre.pipeline.calibration import group_cells
from pysceptre.pipeline.power import annotate_pairwise_qc
from pysceptre_utils import (
    add_bh_columns,
    build_design_matrix,
    build_matched_calibration_pairs,
    calibration_summary,
    cellwise_qc_mask,
    check_integer_counts,
    subset_cell_sets,
)
from scipy import sparse

DESIGN_LOG_COLS = ("total_guide_umis", "total_gene_umis", "num_expressed_genes")
DESIGN_CATEGORICAL_COLS = ("batch",)
CELLWISE_TOTAL_COLS = ("total_gene_umis", "num_expressed_genes")

# Status vocabulary of cells_per_target.tsv and of every result row: why a
# target (or pair) was not tested, or that it passed the pre-test gates.
STATUS_NOT_TESTABLE_GENE_FILTERED = "not_testable_gene_filtered"
STATUS_BELOW_MIN_CELLS = "below_min_cells"
STATUS_PASS = "pass"

TEST_STATUS_FAILED_PAIRWISE_QC = "failed_pairwise_qc"
TEST_STATUS_SIGNIFICANT = "significant"
TEST_STATUS_NOT_SIGNIFICANT = "not_significant"

ELEMENT_R_COLUMNS = [
    "gene_id",
    "intended_target_name",
    "intended_target_chr",
    "intended_target_start",
    "intended_target_end",
    "fold_change",
    "se_fold_change",
    "log2_fc",
    "p_value",
    "q_value",
]
ELEMENT_EXTRA_COLUMNS = [
    "n_nonzero_trt",
    "n_nonzero_cntrl",
    "n_cells_target",
    "pass_qc",
    "test_status",
]
GUIDE_R_COLUMNS = [
    "gene_id",
    "guide_id",
    "p_value",
    "q_value",
    "fold_change",
    "se_fold_change",
    "log2_fc",
]
GUIDE_EXTRA_COLUMNS = ELEMENT_EXTRA_COLUMNS

DISCOVERY_COLUMNS = [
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


def _strip_gene_version(gene_id) -> str:
    return re.sub(r"\.\d+$", "", str(gene_id))


def match_gene_ids(gene_var_names, pair_gene_ids) -> dict:
    """Map each pair gene id to the matching response-matrix var name.

    Tries an exact match first; falls back to the Ensembl-version-stripped
    name when the pairs table and the gene matrix disagree on whether the
    version suffix is present. A pair gene id absent either way maps to
    ``None``, which callers turn into ``not_testable_gene_filtered``.
    """
    var_names = list(gene_var_names)
    direct = set(var_names)
    stripped_first_seen: dict[str, str] = {}
    for name in var_names:
        stripped_first_seen.setdefault(_strip_gene_version(name), name)
    mapping = {}
    for gene_id in pd.unique(pd.Series(pair_gene_ids, dtype=object)):
        if gene_id in direct:
            mapping[gene_id] = gene_id
        else:
            mapping[gene_id] = stripped_first_seen.get(_strip_gene_version(gene_id))
    return mapping


def _drop_duplicate_responses(table: pd.DataFrame, unit_col: str, label: str):
    """Keep one row per (unit, response gene) among rows with a response id.

    Two pair gene ids can resolve to the same gene-matrix row (one with and
    one without an Ensembl version suffix); testing that pair twice would
    double-count it in the BH family.
    """
    duplicated = table["response_id"].notna() & table.duplicated(
        [unit_col, "response_id"]
    )
    if duplicated.any():
        print(
            f"{label}: {int(duplicated.sum())} pair(s) resolve to an already "
            "listed (unit, gene matrix row) pair; testing each once",
            flush=True,
        )
    return table.loc[~duplicated].reset_index(drop=True)


def plain_pairs_table(pairs: pd.DataFrame) -> pd.DataFrame:
    """uns['pairs_to_test'] with categorical columns turned back into values.

    MuData can return the stored table with categorical string columns, and
    those keep categories no row uses. Grouped or mapped as categoricals, they
    expand the requested pairs into every target x gene combination.
    """
    out = pairs.copy()
    for col in out.columns:
        if isinstance(out[col].dtype, pd.CategoricalDtype):
            out[col] = out[col].astype(out[col].cat.categories.dtype)
    return out


def build_target_table(
    pairs_to_test: pd.DataFrame, gene_id_map: dict, min_cells: int
) -> pd.DataFrame:
    """One row per (intended target, gene) pair: target metadata, guides, response id.

    ``pairs_to_test`` is at (guide, gene) grain. An element paired with
    several genes yields one row per gene, each tested on its own; nothing is
    collapsed onto a target's first gene.
    """
    table = (
        pairs_to_test.groupby(
            ["intended_target_key", "gene_id"], sort=True, dropna=False, observed=True
        )
        .agg(
            intended_target_name=("intended_target_name", "first"),
            intended_target_chr=("intended_target_chr", "first"),
            intended_target_start=("intended_target_start", "first"),
            intended_target_end=("intended_target_end", "first"),
            n_guides=("guide_id", "nunique"),
        )
        .reset_index()
    )
    table["response_id"] = table["gene_id"].map(gene_id_map)
    return _drop_duplicate_responses(table, "intended_target_key", "per-element")


def summarize_targets(
    pairs_to_test: pd.DataFrame, target_table: pd.DataFrame, min_cells: int
) -> pd.DataFrame:
    """One row per intended target for cells_per_target.tsv.

    A target is ``not_testable_gene_filtered`` only when none of its genes is
    in the gene matrix; otherwise ``below_min_cells`` or ``pass`` by its cell
    count, which does not depend on the gene. Per-pair statuses stay on the
    result tables.
    """
    per_target = target_table.groupby(
        "intended_target_key", sort=True, observed=True
    ).agg(
        intended_target_name=("intended_target_name", "first"),
        n_cells_target=("n_cells_target", "first"),
        has_gene=("response_id", lambda ids: ids.notna().any()),
    )
    per_target["n_guides"] = pairs_to_test.groupby(
        "intended_target_key", observed=True
    )["guide_id"].nunique()
    per_target["status"] = np.select(
        [~per_target["has_gene"], per_target["n_cells_target"] < min_cells],
        [STATUS_NOT_TESTABLE_GENE_FILTERED, STATUS_BELOW_MIN_CELLS],
        default=STATUS_PASS,
    )
    return per_target.reset_index()[
        ["intended_target_name", "n_guides", "n_cells_target", "status"]
    ]


def cellwise_totals_from_obs(mdata) -> tuple[np.ndarray, np.ndarray]:
    """Per-cell gene UMI totals and detected-gene counts for cellwise QC.

    Read from ``gene.obs``, which always carries them, and only then from the
    top-level ``obs``. The top level holds them only when the covariate is in
    the design (``INFERENCE_COV_DETECTED_GENES=false`` leaves
    ``num_expressed_genes`` off it), so reading there alone would crash a
    valid configuration.
    """
    gene_obs = mdata.mod["gene"].obs
    totals = []
    for col in CELLWISE_TOTAL_COLS:
        if col in gene_obs.columns:
            totals.append(gene_obs[col].to_numpy(dtype=float))
        elif col in mdata.obs.columns:
            totals.append(mdata.obs[col].to_numpy(dtype=float))
        else:
            raise ValueError(
                f"--cellwise-source obs_totals needs {col!r} in gene.obs or obs"
            )
    return totals[0], totals[1]


def check_design_rank_after_qc(design_matrix, design_names, keep) -> np.ndarray:
    """Subset the design to the QC-retained cells; raise naming any bad column.

    A column can become constant (e.g. a batch whose cells were all removed)
    or collinear with others once cellwise QC drops cells.
    """
    design_qc = design_matrix[keep]
    n_cols = design_qc.shape[1]
    rank = int(np.linalg.matrix_rank(design_qc))
    if rank == n_cols:
        return design_qc
    constant = [
        name
        for i, name in enumerate(design_names)
        if i > 0 and np.all(design_qc[:, i] == design_qc[0, i])
    ]
    dependent = [
        name
        for i, name in enumerate(design_names)
        if i > 0
        and name not in constant
        and int(np.linalg.matrix_rank(np.delete(design_qc, i, axis=1))) == rank
    ]
    raise ValueError(
        f"design matrix is rank deficient after cellwise QC ({rank} < {n_cols}); "
        f"constant on the retained cells: {constant or 'none'}; "
        f"linearly dependent: {dependent or 'none'}"
    )


def empty_discovery_result() -> pd.DataFrame:
    """An empty frame with the columns ``run_discovery_analysis`` returns."""
    return pd.DataFrame(
        {
            "response_id": pd.Series(dtype=object),
            "grna_target": pd.Series(dtype=object),
            "p_value": pd.Series(dtype=float),
            "fold_change": pd.Series(dtype=float),
            "se_fold_change": pd.Series(dtype=float),
        }
    )


def _calibration_qc_population(
    response_matrix,
    target_cells: dict,
    ntc_grna_cells: dict,
    control_group: str,
    n_cells: int,
):
    """The population the matched-calibration pairwise-QC gate must see.

    ``pysceptre.run_calibration_check`` tests a synthetic NT-guide target
    against the *complement* of its own cells, but under
    ``control_group="nt_cells"`` it first restricts the whole universe to the
    NT-cell pool (``pysceptre.pipeline.api.nt_cell_pool``), so that complement
    is really "the other NT cells", not every cell. The pre-filter gate here
    has to use the same restricted population, or it can pass a pair
    ``run_calibration_check`` would not have accepted (too few real control
    cells) or reject one it would have (too many). Under ``"complement"`` the
    test itself is unrestricted, so this returns the inputs unchanged.

    Returns:
        ``(response_matrix, target_cells, n_cells)`` for ``annotate_pairwise_qc``
        to use, re-indexed onto the NT pool when ``control_group == "nt_cells"``.
    """
    if control_group != "nt_cells":
        return response_matrix, target_cells, n_cells
    with_cells = {
        guide_id: np.asarray(cells, dtype=np.int64)
        for guide_id, cells in ntc_grna_cells.items()
        if len(cells)
    }
    pool = nt_cell_pool(with_cells, n_cells)
    position = np.full(n_cells, -1, dtype=np.int64)
    position[pool] = np.arange(pool.size)
    restricted_matrix = response_matrix[:, pool]
    restricted_targets = {
        name: position[np.asarray(cells, dtype=np.int64)]
        for name, cells in target_cells.items()
    }
    return restricted_matrix, restricted_targets, pool.size


def run_discovery(
    *,
    response_matrix,
    gene_ids,
    design_matrix,
    target_cells: dict,
    pairs: pd.DataFrame,
    n_cells: int,
    moi: str,
    control_group: str,
    ntc_grna_cells: dict | None,
    control_cells,
    n_nonzero_trt_thresh: int,
    n_nonzero_cntrl_thresh: int,
    side: str,
    resampling_approximation: str,
    alpha: float,
    seed: int,
    n_jobs: int,
) -> pd.DataFrame:
    """Pairwise QC, then discovery on the pairs that pass it.

    Returns every row of ``pairs`` with ``n_nonzero_trt``, ``n_nonzero_cntrl``,
    ``pass_qc`` and, for the pairs that passed, the discovery statistics.
    ``run_discovery_analysis`` does no QC filtering of its own, so pairwise QC
    is always run first, here, and only QC-passing pairs are handed to it.
    """
    if pairs.empty:
        return pairs.assign(
            n_nonzero_trt=pd.Series(dtype=float),
            n_nonzero_cntrl=pd.Series(dtype=float),
            pass_qc=pd.Series(dtype=bool),
            p_value=pd.Series(dtype=float),
            fold_change=pd.Series(dtype=float),
            se_fold_change=pd.Series(dtype=float),
        )
    qc = annotate_pairwise_qc(
        pairs,
        response_matrix,
        gene_ids,
        target_cells,
        n_cells,
        n_nonzero_trt_thresh=n_nonzero_trt_thresh,
        n_nonzero_cntrl_thresh=n_nonzero_cntrl_thresh,
        control_cells=control_cells,
    )
    passing = qc.loc[qc["pass_qc"], ["response_id", "grna_target"]]
    if len(passing):
        tested = pysceptre.run_discovery_analysis(
            response_matrix,
            gene_ids,
            design_matrix,
            target_cells,
            passing,
            side=side,
            moi=moi,
            control_group=control_group,
            ntc_grna_cells=ntc_grna_cells if control_group == "nt_cells" else None,
            resampling_approximation=resampling_approximation,
            multiple_testing_alpha=alpha,
            seed=seed,
            n_jobs=n_jobs,
            glm_solver="outer",
        )
    else:
        tested = empty_discovery_result()
    keep_cols = [
        "response_id",
        "grna_target",
        "p_value",
        "fold_change",
        "se_fold_change",
    ]
    return qc.merge(tested[keep_cols], on=["response_id", "grna_target"], how="left")


def run_matched_calibration(
    *,
    response_matrix,
    gene_ids,
    design_matrix,
    responses_to_calibrate: list,
    ntc_grna_cells: dict,
    n_cells: int,
    moi: str,
    control_group: str,
    group_size: int,
    n_groups_per_gene: int,
    min_cells: int,
    n_nonzero_trt_thresh: int,
    n_nonzero_cntrl_thresh: int,
    side: str,
    resampling_approximation: str,
    alpha: float,
    seed: int,
    n_jobs: int,
) -> tuple[pd.DataFrame, pd.DataFrame, int]:
    """Matched-NTC-group calibration, shared by the full run and ``--calibration-only``.

    Regroups non-targeting guides into synthetic targets for each response gene
    in ``responses_to_calibrate``, runs the same pairwise QC gate discovery
    pairs go through, and calls ``pysceptre.run_calibration_check`` on the
    groups that pass. Factored out so the full-run (responses = discovery
    pairs that passed pairwise QC) and calibration-only (responses = every
    ``pairs_to_test`` gene present in the gene matrix) branches cannot drift
    apart.

    Returns:
        ``(matched, calibration_summary, n_groups_shortfall)``: ``matched`` has
        BH columns already applied (``pysceptre_utils.add_bh_columns``) and a
        ``n_cells_group`` column; ``calibration_summary`` is the one-row frame
        written to ``calibration_summary.tsv``.
    """
    matched_pairs = build_matched_calibration_pairs(
        responses_to_calibrate,
        ntc_grna_cells,
        group_size=group_size,
        n_groups_per_gene=n_groups_per_gene,
        min_cells=min_cells,
        seed=seed,
    )
    n_shortfall = int(matched_pairs.attrs.get("n_groups_shortfall", 0))
    synthetic_cells = {
        name: group_cells(name.split("&"), ntc_grna_cells, n_cells)
        for name in matched_pairs["grna_target"].unique()
    }
    if len(matched_pairs):
        qc_matrix, qc_target_cells, qc_n_cells = _calibration_qc_population(
            response_matrix, synthetic_cells, ntc_grna_cells, control_group, n_cells
        )
        matched_qc = annotate_pairwise_qc(
            matched_pairs,
            qc_matrix,
            gene_ids,
            qc_target_cells,
            qc_n_cells,
            n_nonzero_trt_thresh=n_nonzero_trt_thresh,
            n_nonzero_cntrl_thresh=n_nonzero_cntrl_thresh,
        )
    else:
        matched_qc = matched_pairs.assign(
            n_nonzero_trt=pd.Series(dtype=float),
            n_nonzero_cntrl=pd.Series(dtype=float),
            pass_qc=pd.Series(dtype=bool),
        )
    matched_passing = matched_qc[matched_qc["pass_qc"]].reset_index(drop=True)
    calibration_note = ""
    if len(matched_passing):
        matched = pysceptre.run_calibration_check(
            response_matrix,
            gene_ids,
            design_matrix,
            ntc_grna_cells,
            n_calibration_pairs=len(matched_passing),
            calibration_group_size=group_size,
            negative_control_pairs=matched_passing[["response_id", "grna_target"]],
            side=side,
            moi=moi,
            control_group=control_group,
            resampling_approximation=resampling_approximation,
            multiple_testing_alpha=alpha,
            seed=seed,
            n_jobs=n_jobs,
            glm_solver="outer",
        )
    else:
        calibration_note = (
            "no discovery pair passed pairwise QC, so no matched response genes"
            if not responses_to_calibrate
            else "no matched pair passed pairwise QC"
        )
        print(f"matched calibration: {calibration_note}", flush=True)
        matched = pd.DataFrame(
            {
                "response_id": pd.Series(dtype=object),
                "grna_target": pd.Series(dtype=object),
                "p_value": pd.Series(dtype=float),
            }
        )
    matched["n_cells_group"] = matched["grna_target"].map(
        {k: len(v) for k, v in synthetic_cells.items()}
    )
    matched = add_bh_columns(matched, alpha)
    calib_stats = calibration_summary(matched["p_value"].to_numpy(), alpha)
    calibration_summary_df = pd.DataFrame(
        [
            {
                "n_pairs": calib_stats["n"],
                "frac_p_lt_0.05": calib_stats["frac_p_lt_0.05"],
                "n_bh_rejections": calib_stats["n_bh_rejections"],
                "lambda_gc": calib_stats["lambda_gc"],
                "n_pairs_dropped_qc": int((~matched_qc["pass_qc"]).sum())
                if len(matched_qc)
                else 0,
                "n_groups_shortfall": n_shortfall,
                "note": calibration_note,
            }
        ]
    )
    return matched, calibration_summary_df, n_shortfall


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("mudata_input", help="mudata_inference_input.h5mu")
    parser.add_argument(
        "--mode-json",
        required=True,
        help="inference_mode.json from resolve_inference_mode",
    )
    parser.add_argument("--outdir", default="pysceptre_inference")
    parser.add_argument("--n-jobs", type=int, default=1)
    parser.add_argument(
        "--calibration-only",
        default="false",
        choices=("true", "false"),
        help="cellwise QC + matched NTC calibration only, over every pairs_to_test "
        "response gene present in the gene matrix; skips discovery and writes no "
        "per-element/per-guide tables or inference_mudata.h5mu. Used by "
        "sweep_inference_covariates.py to score a covariate design.",
    )
    parser.add_argument("--min-cells-per-target", type=int, default=50)
    parser.add_argument("--n-nonzero-trt", type=int, default=7)
    parser.add_argument("--n-nonzero-cntrl", type=int, default=7)
    parser.add_argument(
        "--cellwise-range", default="0.01,0.99", help="comma-separated quantile pair"
    )
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--seed", type=int, default=4)
    parser.add_argument("--side", default="both", choices=("both", "left", "right"))
    parser.add_argument(
        "--resampling-approximation",
        default="skew_normal",
        choices=("skew_normal", "no_approximation"),
        help="reuses INFERENCE_SCEPTRE_resampling_approximation",
    )
    parser.add_argument("--per-guide", default="true", choices=("true", "false"))
    parser.add_argument("--calibration-group-size", type=int, default=6)
    parser.add_argument("--calibration-groups-per-gene", type=int, default=3)
    parser.add_argument(
        "--cellwise-source",
        default="obs_totals",
        choices=("obs_totals", "response_matrix"),
        help="obs_totals reads total_gene_umis/num_expressed_genes from obs; "
        "response_matrix computes them from the tested-gene response matrix",
    )
    return parser


def _parse_range(text: str) -> tuple[float, float]:
    parts = [float(p) for p in text.split(",")]
    if len(parts) != 2:
        raise ValueError(f"--cellwise-range must be 'low,high', got {text!r}")
    return parts[0], parts[1]


def _nt_union(ntc_grna_cells: dict) -> np.ndarray:
    if not ntc_grna_cells:
        return np.array([], dtype=np.int64)
    parts = [np.asarray(v, dtype=np.int64) for v in ntc_grna_cells.values()]
    return np.unique(np.concatenate(parts)) if parts else np.array([], dtype=np.int64)


def _count_tested_guides(guide_results: pd.DataFrame) -> int:
    """Count each guide once if any reported pair has a valid raw p-value."""
    p = pd.to_numeric(guide_results["p_value"], errors="coerce")
    return int(guide_results.loc[p.between(0, 1), "guide_id"].nunique())


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    t_start = time.time()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    n_umis_range = n_nonzero_range = _parse_range(args.cellwise_range)
    per_guide = args.per_guide == "true"

    mode = json.loads(Path(args.mode_json).read_text())
    moi = mode["analysis_moi"]
    control_group = mode["sceptre_control_group"]

    print(f"pysceptre {pysceptre.__version__}, n_jobs={args.n_jobs}", flush=True)
    print(f"Reading {args.mudata_input}...", flush=True)
    mdata = mu.read_h5mu(args.mudata_input)
    gene = mdata.mod["gene"]
    guide = mdata.mod["guide"]

    pairs_to_test = plain_pairs_table(pd.DataFrame(mdata.uns["pairs_to_test"]))
    for col in ("guide_id", "gene_id", "intended_target_key", "intended_target_name"):
        if col not in pairs_to_test.columns:
            raise ValueError(f"uns['pairs_to_test'] is missing required column {col!r}")

    response_matrix_full = sparse.csr_matrix(gene.X).T.tocsr()  # genes x cells
    check_integer_counts(response_matrix_full, "gene matrix")
    gene_ids = list(gene.var_names)
    n_cells_total = mdata.n_obs

    if "guide_assignment" not in guide.layers:
        raise ValueError(
            "guide modality is missing the 'guide_assignment' layer; treated cells "
            "for pysceptre inference must come from the assignment layer, never raw "
            "guide.X counts"
        )
    assignment = guide.layers["guide_assignment"]
    assignment_t = sparse.csr_matrix(assignment).T.tocsr()  # guides x cells
    grna_ids = list(guide.var_names)

    is_nt = is_non_targeting_guide(guide.var)
    gene_id_map = match_gene_ids(gene_ids, pairs_to_test["gene_id"])
    target_table = build_target_table(
        pairs_to_test, gene_id_map, args.min_cells_per_target
    )

    # --- design matrix, on the top-level obs the pipeline wrote (prepare_inference). ---
    # mudata < 0.4 "pulls" every modality's obs columns onto the top-level
    # frame on read, namespaced "<modality>:<column>", whenever a modality's
    # obs carries a column (e.g. a raw cov_* samplesheet column kept on
    # gene.obs for PCA overlays, alongside its INFERENCE_COV_CUSTOM-encoded
    # dummy at the top level). Those namespaced duplicates are a read-time
    # artifact, not part of the design the pipeline wrote; drop them before
    # building it, or an unrelated raw covariate column crashes the matrix
    # build with a non-numeric value.
    mod_prefixes = tuple(f"{mod}:" for mod in mdata.mod)
    obs_for_design = mdata.obs.loc[
        :, [c for c in mdata.obs.columns if not c.startswith(mod_prefixes)]
    ]
    categorical_cols = [
        c for c in DESIGN_CATEGORICAL_COLS if c in obs_for_design.columns
    ]
    design_matrix, design_names = build_design_matrix(
        obs_for_design, categorical_cols, log_cols=DESIGN_LOG_COLS
    )
    print(f"design: {' + '.join(design_names)}", flush=True)

    # --- cellwise QC. ---
    if args.cellwise_source == "obs_totals":
        response_n_umis, response_n_nonzero = cellwise_totals_from_obs(mdata)
    else:
        tested_genes = [g for g in target_table["response_id"].dropna().unique()]
        gene_mask = pd.Index(gene_ids).isin(tested_genes)
        tested_matrix = response_matrix_full[gene_mask]
        response_n_umis = np.asarray(tested_matrix.sum(axis=0)).ravel()
        response_n_nonzero = np.asarray((tested_matrix > 0).sum(axis=0)).ravel()
    keep = cellwise_qc_mask(
        response_n_umis, response_n_nonzero, n_umis_range, n_nonzero_range
    )
    n_cells_qc = int(keep.sum())
    print(f"cellwise QC: {n_cells_qc} / {keep.size} cells retained", flush=True)
    keep_idx = np.flatnonzero(keep)

    response_qc = response_matrix_full[:, keep_idx]
    design_qc = check_design_rank_after_qc(design_matrix, design_names, keep)

    # --- cell sets, on the QC'd cells. ---
    grna_target_df = pd.DataFrame(
        {
            "grna_id": grna_ids,
            "grna_target": np.where(
                is_nt, "non-targeting", guide.var["intended_target_key"].astype(str)
            ),
        }
    )
    per_grna_cells = cells_by_grna(assignment_t, grna_ids)
    grna_target_cells, ntc_grna_cells = cells_by_target(per_grna_cells, grna_target_df)
    grna_target_cells = subset_cell_sets(grna_target_cells, keep)
    ntc_grna_cells = subset_cell_sets(ntc_grna_cells, keep)
    per_grna_cells_qc = subset_cell_sets(per_grna_cells, keep)

    control_cells = _nt_union(ntc_grna_cells) if control_group == "nt_cells" else None

    if args.calibration_only == "true":
        # Responses are every pairs_to_test gene present in the gene matrix,
        # not the subset of targets that would pass the min-cells-per-target
        # gate and discovery's pairwise QC -- calibration-only never runs
        # discovery, so that gate has nothing to filter against here.
        responses_to_calibrate = sorted(
            {gene_id for gene_id in gene_id_map.values() if gene_id is not None}
        )
        n_pair_genes = pairs_to_test["gene_id"].nunique()
        print(
            f"calibration-only: {len(responses_to_calibrate)} / {n_pair_genes} "
            "pairs_to_test genes found in the gene matrix",
            flush=True,
        )
        t0 = time.time()
        matched, calibration_summary_df, _n_shortfall = run_matched_calibration(
            response_matrix=response_qc,
            gene_ids=gene_ids,
            design_matrix=design_qc,
            responses_to_calibrate=responses_to_calibrate,
            ntc_grna_cells=ntc_grna_cells,
            n_cells=n_cells_qc,
            moi=moi,
            control_group=control_group,
            group_size=args.calibration_group_size,
            n_groups_per_gene=args.calibration_groups_per_gene,
            min_cells=args.min_cells_per_target,
            n_nonzero_trt_thresh=args.n_nonzero_trt,
            n_nonzero_cntrl_thresh=args.n_nonzero_cntrl,
            side=args.side,
            resampling_approximation=args.resampling_approximation,
            alpha=args.alpha,
            seed=args.seed,
            n_jobs=args.n_jobs,
        )
        matched[
            ["response_id", "grna_target", "p_value", "n_cells_group", "p_value_bh"]
        ].to_csv(outdir / "calibration_matched.tsv", sep="\t", index=False)
        calibration_summary_df.to_csv(
            outdir / "calibration_summary.tsv", sep="\t", index=False
        )
        print(
            f"matched calibration: {time.time() - t0:.0f}s, {len(matched)} pairs tested",
            flush=True,
        )
        summary = pd.DataFrame(
            [
                {
                    "pysceptre_version": pysceptre.__version__,
                    "n_cells": int(n_cells_total),
                    "n_cells_after_cellwise_qc": n_cells_qc,
                    "analysis_moi": moi,
                    "control_group": control_group,
                    "design": " + ".join(design_names),
                    "n_calibration_responses": len(responses_to_calibrate),
                    "n_calibration_pairs": len(matched),
                    "n_nonfinite_p": int(matched.attrs.get("n_nonfinite_p", 0)),
                    "n_clipped_p": int(matched.attrs.get("n_clipped_p", 0)),
                    "alpha": args.alpha,
                    "seed": args.seed,
                    "runtime_s": round(time.time() - t_start),
                }
            ]
        )
        summary.to_csv(outdir / "inference_summary.tsv", sep="\t", index=False)
        print(f"done in {round(time.time() - t_start)}s", flush=True)
        return 0

    target_table["n_cells_target"] = (
        target_table["intended_target_key"]
        .map({k: len(v) for k, v in grna_target_cells.items()})
        .fillna(0)
        .astype(int)
    )
    # Per pair: a pair is not testable when its own gene is absent, even if
    # the target's other genes are present.
    target_table["status"] = np.select(
        [
            target_table["response_id"].isna(),
            target_table["n_cells_target"] < args.min_cells_per_target,
        ],
        [STATUS_NOT_TESTABLE_GENE_FILTERED, STATUS_BELOW_MIN_CELLS],
        default=STATUS_PASS,
    )
    cells_per_target = summarize_targets(
        pairs_to_test, target_table, args.min_cells_per_target
    )
    status_counts = cells_per_target["status"].value_counts().to_dict()
    pair_status_counts = target_table["status"].value_counts().to_dict()
    print(f"targets by status: {status_counts}", flush=True)
    print(f"(target, gene) pairs by status: {pair_status_counts}", flush=True)
    cells_per_target.to_csv(outdir / "cells_per_target.tsv", sep="\t", index=False)

    # --- per-element discovery. ---
    t0 = time.time()
    passing_targets = target_table[target_table["status"] == STATUS_PASS]
    element_pairs = pd.DataFrame(
        {
            "response_id": passing_targets["response_id"],
            "grna_target": passing_targets["intended_target_key"],
        }
    )
    element_discovery = run_discovery(
        response_matrix=response_qc,
        gene_ids=gene_ids,
        design_matrix=design_qc,
        target_cells=grna_target_cells,
        pairs=element_pairs,
        n_cells=n_cells_qc,
        moi=moi,
        control_group=control_group,
        ntc_grna_cells=ntc_grna_cells,
        control_cells=control_cells,
        n_nonzero_trt_thresh=args.n_nonzero_trt,
        n_nonzero_cntrl_thresh=args.n_nonzero_cntrl,
        side=args.side,
        resampling_approximation=args.resampling_approximation,
        alpha=args.alpha,
        seed=args.seed,
        n_jobs=args.n_jobs,
    )
    element_results = _finalize_element_table(
        target_table, element_discovery, args.alpha
    )
    n_pass_qc = int(element_results["pass_qc"].sum())
    n_sig = int((element_results["test_status"] == TEST_STATUS_SIGNIFICANT).sum())
    print(
        f"per-element discovery: {time.time() - t0:.0f}s, {len(element_pairs)} (target, gene) pairs tested, "
        f"{n_pass_qc} pass pairwise QC, {n_sig} significant",
        flush=True,
    )
    discovery_path = outdir / "discovery_results.tsv"
    element_results[DISCOVERY_COLUMNS].to_csv(discovery_path, sep="\t", index=False)

    # --- per-guide discovery (singleton targets), optional. ---
    if per_guide:
        t0 = time.time()
        nt_guide_ids = set(np.asarray(grna_ids)[is_nt])
        guide_pairs_meta = pairs_to_test.loc[
            ~pairs_to_test["guide_id"].isin(nt_guide_ids)
        ]
        # One row, one test per (guide, gene): a pair listed twice (e.g. under
        # two pair_type labels) is still a single hypothesis.
        n_listed = len(guide_pairs_meta)
        guide_pairs_meta = guide_pairs_meta.drop_duplicates(["guide_id", "gene_id"])
        if len(guide_pairs_meta) < n_listed:
            print(
                f"per-guide: {n_listed - len(guide_pairs_meta)} duplicate "
                "(guide, gene) row(s) in pairs_to_test tested once",
                flush=True,
            )
        guide_pairs_meta = guide_pairs_meta.assign(
            response_id=guide_pairs_meta["gene_id"].map(gene_id_map),
            n_cells_target=guide_pairs_meta["guide_id"].map(
                {g: len(c) for g, c in per_grna_cells_qc.items()}
            ),
        )
        guide_pairs_meta = _drop_duplicate_responses(
            guide_pairs_meta, "guide_id", "per-guide"
        )
        guide_status = np.select(
            [
                guide_pairs_meta["response_id"].isna(),
                guide_pairs_meta["n_cells_target"].fillna(0)
                < args.min_cells_per_target,
            ],
            [STATUS_NOT_TESTABLE_GENE_FILTERED, STATUS_BELOW_MIN_CELLS],
            default=STATUS_PASS,
        )
        guide_pairs_meta = guide_pairs_meta.assign(status=guide_status)
        tested_guide_ids = set(guide_pairs_meta["guide_id"])
        guide_target_cells = {
            g: c for g, c in per_grna_cells_qc.items() if g in tested_guide_ids
        }
        passing_guides = guide_pairs_meta[guide_pairs_meta["status"] == STATUS_PASS]
        singleton_pairs = pd.DataFrame(
            {
                "response_id": passing_guides["response_id"],
                "grna_target": passing_guides["guide_id"],
            }
        )
        guide_discovery = run_discovery(
            response_matrix=response_qc,
            gene_ids=gene_ids,
            design_matrix=design_qc,
            target_cells=guide_target_cells,
            pairs=singleton_pairs,
            n_cells=n_cells_qc,
            moi=moi,
            control_group=control_group,
            ntc_grna_cells=ntc_grna_cells,
            control_cells=control_cells,
            n_nonzero_trt_thresh=args.n_nonzero_trt,
            n_nonzero_cntrl_thresh=args.n_nonzero_cntrl,
            side=args.side,
            resampling_approximation=args.resampling_approximation,
            alpha=args.alpha,
            seed=args.seed,
            n_jobs=args.n_jobs,
        )
        guide_results = _finalize_guide_table(
            guide_pairs_meta, guide_discovery, args.alpha
        )
        print(
            f"per-guide discovery: {time.time() - t0:.0f}s, {len(singleton_pairs)} (guide, gene) pairs tested",
            flush=True,
        )
    else:
        guide_results = pd.DataFrame(
            columns=["gene_id", "guide_id"]
            + GUIDE_EXTRA_COLUMNS
            + ["p_value", "fold_change", "se_fold_change", "p_value_bh"]
        )

    # --- matched calibration, on the per-element pairs that passed pairwise QC. ---
    t0 = time.time()
    responses_to_calibrate = (
        element_results.loc[element_results["pass_qc"], "response_id"]
        .dropna()
        .unique()
        .tolist()
    )
    matched, calibration_summary_df, _n_shortfall = run_matched_calibration(
        response_matrix=response_qc,
        gene_ids=gene_ids,
        design_matrix=design_qc,
        responses_to_calibrate=responses_to_calibrate,
        ntc_grna_cells=ntc_grna_cells,
        n_cells=n_cells_qc,
        moi=moi,
        control_group=control_group,
        group_size=args.calibration_group_size,
        n_groups_per_gene=args.calibration_groups_per_gene,
        min_cells=args.min_cells_per_target,
        n_nonzero_trt_thresh=args.n_nonzero_trt,
        n_nonzero_cntrl_thresh=args.n_nonzero_cntrl,
        side=args.side,
        resampling_approximation=args.resampling_approximation,
        alpha=args.alpha,
        seed=args.seed,
        n_jobs=args.n_jobs,
    )
    matched_path = outdir / "calibration_matched.tsv"
    matched[
        ["response_id", "grna_target", "p_value", "n_cells_group", "p_value_bh"]
    ].to_csv(matched_path, sep="\t", index=False)
    calibration_summary_df.to_csv(
        outdir / "calibration_summary.tsv", sep="\t", index=False
    )
    print(
        f"matched calibration: {time.time() - t0:.0f}s, {len(matched)} pairs tested",
        flush=True,
    )

    # --- R-schema output tables. ---
    per_element_output = element_results.rename(
        columns={"log_2_fold_change": "log2_fc", "p_value_bh": "q_value"}
    )[ELEMENT_R_COLUMNS + ELEMENT_EXTRA_COLUMNS]
    per_guide_output = guide_results.rename(
        columns={"log_2_fold_change": "log2_fc", "p_value_bh": "q_value"}
    )
    for col in GUIDE_R_COLUMNS + GUIDE_EXTRA_COLUMNS:
        if col not in per_guide_output.columns:
            per_guide_output[col] = pd.Series(
                dtype=float
                if col not in ("gene_id", "guide_id", "pass_qc", "test_status")
                else object
            )
    per_guide_output = per_guide_output[GUIDE_R_COLUMNS + GUIDE_EXTRA_COLUMNS]

    per_element_output.to_csv(
        "pysceptre_per_element_output.tsv.gz", sep="\t", index=False, compression="gzip"
    )
    per_guide_output.to_csv(
        "pysceptre_per_guide_output.tsv.gz", sep="\t", index=False, compression="gzip"
    )

    local_element = format_element_output(per_element_output.copy(), mdata)
    local_guide = format_guide_output(per_guide_output.copy(), mdata)

    mdata.uns["per_element_results"] = make_h5mu_safe_dataframe(per_element_output)
    mdata.uns["per_guide_results"] = make_h5mu_safe_dataframe(per_guide_output)
    mdata.uns["local_analysis_per_element_results"] = make_h5mu_safe_dataframe(
        local_element
    )
    mdata.uns["local_analysis_per_guide_results"] = make_h5mu_safe_dataframe(
        local_guide
    )
    mdata.uns["inference_method"] = "pysceptre"

    print(f"Writing inference_mudata.h5mu ({mdata.n_obs:,} cells)...", flush=True)
    mdata.write("inference_mudata.h5mu")

    # add_bh_columns records, per call, how many p-values it had to treat as
    # untested (+-inf) or clip into [0, 1] rather than let a degenerate GLM
    # fit crash the whole run (bin/pysceptre_utils.py). Summed over the three
    # calls this run made (per-element, per-guide, matched calibration), so a
    # bad fit stays visible in inference_summary.tsv rather than being silent.
    n_nonfinite_p = sum(
        frame.attrs.get("n_nonfinite_p", 0)
        for frame in (element_results, guide_results, matched)
    )
    n_clipped_p = sum(
        frame.attrs.get("n_clipped_p", 0)
        for frame in (element_results, guide_results, matched)
    )

    summary = pd.DataFrame(
        [
            {
                "pysceptre_version": pysceptre.__version__,
                "n_cells": int(n_cells_total),
                "n_cells_after_cellwise_qc": n_cells_qc,
                "analysis_moi": moi,
                "control_group": control_group,
                "design": " + ".join(design_names),
                "n_targets": len(cells_per_target),
                **{f"n_targets_{k}": int(v) for k, v in status_counts.items()},
                "n_element_pairs": len(target_table),
                **{
                    f"n_element_pairs_{k}": int(v)
                    for k, v in pair_status_counts.items()
                },
                "n_discovery_tested": len(element_pairs),
                "n_discovery_pass_qc": n_pass_qc,
                "n_discovery_significant": n_sig,
                "per_guide": per_guide,
                "n_guides_tested": _count_tested_guides(guide_results),
                "n_guide_pairs": len(guide_results),
                "n_nonfinite_p": int(n_nonfinite_p),
                "n_clipped_p": int(n_clipped_p),
                "alpha": args.alpha,
                "seed": args.seed,
                "runtime_s": round(time.time() - t_start),
            }
        ]
    )
    summary.to_csv(outdir / "inference_summary.tsv", sep="\t", index=False)
    print(f"done in {round(time.time() - t_start)}s", flush=True)
    return 0


def _finalize_element_table(
    target_table: pd.DataFrame, discovery: pd.DataFrame, alpha: float
) -> pd.DataFrame:
    """Join pair metadata onto the discovery output; derive test_status over every pair.

    Merged on the full pair key (target and response gene), so each (target,
    gene) row gets its own test result and BH runs over the true pair count.
    """
    merged = target_table.merge(
        discovery.rename(columns={"grna_target": "intended_target_key"}),
        on=["intended_target_key", "response_id"],
        how="left",
        validate="many_to_one",
    )
    merged["grna_target"] = merged["intended_target_key"]
    merged["pass_qc"] = merged["pass_qc"].astype("boolean").fillna(False).astype(bool)
    merged = add_bh_columns(merged, alpha)
    merged["significant"] = merged["significant"].fillna(False)
    merged["test_status"] = np.select(
        [
            merged["status"] == STATUS_NOT_TESTABLE_GENE_FILTERED,
            merged["status"] == STATUS_BELOW_MIN_CELLS,
            ~merged["pass_qc"],
            merged["significant"],
        ],
        [
            STATUS_NOT_TESTABLE_GENE_FILTERED,
            STATUS_BELOW_MIN_CELLS,
            TEST_STATUS_FAILED_PAIRWISE_QC,
            TEST_STATUS_SIGNIFICANT,
        ],
        default=TEST_STATUS_NOT_SIGNIFICANT,
    )
    return merged


def _finalize_guide_table(
    guide_meta: pd.DataFrame, discovery: pd.DataFrame, alpha: float
) -> pd.DataFrame:
    """Per-guide analogue of ``_finalize_element_table``, keyed on (guide, gene)."""
    merged = guide_meta.merge(
        discovery.rename(columns={"grna_target": "guide_id"}),
        on=["guide_id", "response_id"],
        how="left",
        validate="many_to_one",
    )
    merged["pass_qc"] = merged["pass_qc"].astype("boolean").fillna(False).astype(bool)
    merged = add_bh_columns(merged, alpha)
    merged["significant"] = merged["significant"].fillna(False)
    merged["test_status"] = np.select(
        [
            merged["status"] == STATUS_NOT_TESTABLE_GENE_FILTERED,
            merged["status"] == STATUS_BELOW_MIN_CELLS,
            ~merged["pass_qc"],
            merged["significant"],
        ],
        [
            STATUS_NOT_TESTABLE_GENE_FILTERED,
            STATUS_BELOW_MIN_CELLS,
            TEST_STATUS_FAILED_PAIRWISE_QC,
            TEST_STATUS_SIGNIFICANT,
        ],
        default=TEST_STATUS_NOT_SIGNIFICANT,
    )
    return merged


if __name__ == "__main__":
    raise SystemExit(main())
