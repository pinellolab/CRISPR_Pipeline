"""pysceptre discovery inference: cellwise QC, min-cells-per-target, pairwise QC,
per-element/per-guide discovery and matched calibration.

A simulated screen (2000 cells, 30 targets x 3 guides, 12 NT guides, 40 genes)
plants a 60% knockdown of a target's own gene for 5 targets, so this exercises
the whole statistical pipeline rather than mocking pysceptre's calls. One
target is deliberately below the min-cells-per-target gate and one pair names
a gene absent from the gene matrix, pinning the two "reported, not dropped"
statuses the global constraints call out.
"""

from __future__ import annotations

import json
import pathlib
import re
import sys

import numpy as np
import pandas as pd
import pytest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
BIN_DIR = REPO_ROOT / "bin"
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))

anndata = pytest.importorskip("anndata")
mudata = pytest.importorskip("mudata")
pytest.importorskip("pysceptre")

import inference_pysceptre as ip
import qc_mudata_io
from inference_covariates import materialize_shared_covariates
from prepare_inference import covariate_config_from_flags
from scipy import sparse

N_CELLS = 2000
N_TARGETS = 30
N_GUIDES_PER_TARGET = 3
N_NT_GUIDES = 12
N_GENES = 40
TRUE_POSITIVE_TARGETS = [f"target_{i:03d}" for i in range(5)]
LOW_CELL_TARGET = "target_028"
MISSING_GENE_TARGET = "target_029"
KNOCKDOWN_FRACTION = 0.6
MIN_CELLS_PER_TARGET = 50
ALPHA = 0.05
SEED = 20261124


def _simulate_mudata():
    rng = np.random.default_rng(SEED)
    cell_ids = [f"cell{i}" for i in range(N_CELLS)]
    gene_ids = [f"GENE{i:02d}" for i in range(N_GENES)]
    target_names = [f"target_{i:03d}" for i in range(N_TARGETS)]

    # Baseline per-gene mean expression; a handful of low-expressed genes so
    # num_expressed_genes is not constant across cells.
    gene_means = rng.uniform(15, 45, size=N_GENES)
    sparse_genes = rng.choice(N_GENES, size=8, replace=False)
    gene_means[sparse_genes] = 0.4

    # Guides: N_TARGETS * N_GUIDES_PER_TARGET targeting + N_NT_GUIDES controls.
    guide_ids, guide_target_key, guide_targeting = [], [], []
    for t in target_names:
        for g in range(N_GUIDES_PER_TARGET):
            guide_ids.append(f"{t}_g{g}")
            guide_target_key.append(t)
            guide_targeting.append(True)
    nt_ids = [f"NT_g{i}" for i in range(N_NT_GUIDES)]
    for nt in nt_ids:
        guide_ids.append(nt)
        guide_target_key.append("")
        guide_targeting.append(False)
    n_guides = len(guide_ids)

    # Per-guide assigned cells: generous counts for every target except
    # LOW_CELL_TARGET (triggers below_min_cells) and the NT guides (used by
    # matched calibration groups of size 6).
    assignment = np.zeros((N_CELLS, n_guides), dtype=np.int8)
    guide_cells: dict[str, np.ndarray] = {}
    for j, guide_id in enumerate(guide_ids):
        target = guide_target_key[j]
        n_pick = 8 if target == LOW_CELL_TARGET else 90
        picked = rng.choice(N_CELLS, size=n_pick, replace=False)
        assignment[picked, j] = 1
        guide_cells[guide_id] = picked

    # Gene counts: Poisson baseline, 60% knockdown of a planted target's own
    # gene among the cells carrying any of that target's 3 guides.
    gene_counts = np.zeros((N_CELLS, N_GENES), dtype=np.int32)
    target_to_gene = {t: gene_ids[i] for i, t in enumerate(target_names)}
    gene_to_col = {g: i for i, g in enumerate(gene_ids)}
    treated_mask_by_target = {}
    for t in target_names:
        member_guides = [f"{t}_g{g}" for g in range(N_GUIDES_PER_TARGET)]
        union = np.unique(np.concatenate([guide_cells[g] for g in member_guides]))
        mask = np.zeros(N_CELLS, dtype=bool)
        mask[union] = True
        treated_mask_by_target[t] = mask

    for gi, gene in enumerate(gene_ids):
        means = np.full(N_CELLS, gene_means[gi])
        gene_counts[:, gi] = rng.poisson(means)

    for t in TRUE_POSITIVE_TARGETS:
        gene = target_to_gene[t]
        gi = gene_to_col[gene]
        mask = treated_mask_by_target[t]
        reduced_mean = gene_means[gi] * (1 - KNOCKDOWN_FRACTION)
        gene_counts[mask, gi] = rng.poisson(reduced_mean, size=int(mask.sum()))

    total_gene_umis = gene_counts.sum(axis=1).astype(float)
    num_expressed_genes = (gene_counts > 0).sum(axis=1).astype(float)

    # Raw guide UMIs: ~Poisson(40) where assigned, a thin ambient background
    # elsewhere, so total_guide_umis varies and is never exactly zero.
    guide_raw = rng.poisson(0.2, size=(N_CELLS, n_guides)).astype(np.int32)
    guide_raw[assignment.astype(bool)] = rng.poisson(40, size=int(assignment.sum()))
    total_guide_umis = guide_raw.sum(axis=1).astype(float)

    obs = pd.DataFrame(
        {
            "total_gene_umis": total_gene_umis,
            "num_expressed_genes": num_expressed_genes,
            "total_guide_umis": total_guide_umis,
            "batch": "b0",
        },
        index=cell_ids,
    )

    gene = anndata.AnnData(
        X=sparse.csr_matrix(gene_counts),
        obs=pd.DataFrame(index=cell_ids),
        var=pd.DataFrame(index=gene_ids),
    )
    guide_var = pd.DataFrame(
        {
            "guide_id": guide_ids,
            "intended_target_key": guide_target_key,
            "intended_target_name": [
                (t if t else "non-targeting") for t in guide_target_key
            ],
            "targeting": guide_targeting,
        },
        index=guide_ids,
    )
    guide = anndata.AnnData(
        X=sparse.csr_matrix(guide_raw), obs=pd.DataFrame(index=cell_ids), var=guide_var
    )
    guide.layers["guide_assignment"] = sparse.csr_matrix(assignment)

    mdata = mudata.MuData({"gene": gene, "guide": guide})
    mdata.obs = obs

    pairs_rows = []
    for t in target_names:
        gene_id = target_to_gene[t]
        if t == MISSING_GENE_TARGET:
            gene_id = "GENE_NOT_IN_PANEL"
        for g in range(N_GUIDES_PER_TARGET):
            pairs_rows.append(
                {
                    "guide_id": f"{t}_g{g}",
                    "gene_id": gene_id,
                    "intended_target_name": t,
                    "intended_target_chr": "chr1",
                    "intended_target_start": 1000.0,
                    "intended_target_end": 1100.0,
                    "intended_target_key": t,
                    "pair_type": "discovery",
                }
            )
    mdata.uns["pairs_to_test"] = pd.DataFrame(pairs_rows)
    return mdata


@pytest.fixture(scope="module")
def run_dir(tmp_path_factory):
    """Run inference_pysceptre once; every test below reads its outputs."""
    tmp_path = tmp_path_factory.mktemp("pysceptre_inference")
    mdata = _simulate_mudata()
    mudata_path = tmp_path / "mudata_inference_input.h5mu"
    mdata.write(mudata_path)

    mode_path = tmp_path / "inference_mode.json"
    mode_path.write_text(
        json.dumps({"analysis_moi": "high", "sceptre_control_group": "complement"})
    )

    cwd = pathlib.Path.cwd()
    import os

    os.chdir(tmp_path)
    try:
        rc = ip.main(
            [
                str(mudata_path),
                "--mode-json",
                str(mode_path),
                "--outdir",
                "pysceptre_inference",
                "--n-jobs",
                "3",
                "--min-cells-per-target",
                str(MIN_CELLS_PER_TARGET),
                "--n-nonzero-trt",
                "7",
                "--n-nonzero-cntrl",
                "7",
                "--cellwise-range",
                "0.01,0.99",
                "--alpha",
                str(ALPHA),
                "--seed",
                "4",
                "--side",
                "both",
                "--per-guide",
                "true",
                "--calibration-group-size",
                "6",
                "--calibration-groups-per-gene",
                "3",
            ]
        )
    finally:
        os.chdir(cwd)
    assert rc == 0
    return tmp_path


@pytest.fixture(scope="module")
def discovery_results(run_dir):
    return pd.read_csv(
        run_dir / "pysceptre_inference" / "discovery_results.tsv", sep="\t"
    )


@pytest.fixture(scope="module")
def cells_per_target(run_dir):
    return pd.read_csv(
        run_dir / "pysceptre_inference" / "cells_per_target.tsv", sep="\t"
    )


@pytest.fixture(scope="module")
def per_element_output(run_dir):
    return pd.read_csv(run_dir / "pysceptre_per_element_output.tsv.gz", sep="\t")


def test_planted_knockdowns_are_significant(discovery_results):
    sig = set(
        discovery_results.loc[
            discovery_results["test_status"] == "significant", "grna_target"
        ]
    )
    assert set(TRUE_POSITIVE_TARGETS) <= sig


def test_at_most_one_null_target_is_a_false_positive(discovery_results):
    null_targets = (
        set(discovery_results["grna_target"])
        - set(TRUE_POSITIVE_TARGETS)
        - {LOW_CELL_TARGET, MISSING_GENE_TARGET}
    )
    sig = discovery_results.loc[
        discovery_results["grna_target"].isin(null_targets)
        & (discovery_results["test_status"] == "significant")
    ]
    assert len(sig) <= 1, sig


def test_low_cell_target_is_below_min_cells_with_nan_p(
    discovery_results, cells_per_target
):
    row = discovery_results.loc[
        discovery_results["grna_target"] == LOW_CELL_TARGET
    ].iloc[0]
    assert row["test_status"] == "below_min_cells"
    assert pd.isna(row["p_value"])
    ct_row = cells_per_target.loc[
        cells_per_target["intended_target_name"] == LOW_CELL_TARGET
    ].iloc[0]
    assert ct_row["status"] == "below_min_cells"
    assert ct_row["n_cells_target"] < MIN_CELLS_PER_TARGET


def test_missing_gene_target_is_reported_not_dropped(
    discovery_results, cells_per_target
):
    row = discovery_results.loc[
        discovery_results["grna_target"] == MISSING_GENE_TARGET
    ].iloc[0]
    assert row["test_status"] == "not_testable_gene_filtered"
    assert pd.isna(row["p_value"])
    ct_row = cells_per_target.loc[
        cells_per_target["intended_target_name"] == MISSING_GENE_TARGET
    ].iloc[0]
    assert ct_row["status"] == "not_testable_gene_filtered"


def test_discovery_table_has_every_target(discovery_results):
    assert len(discovery_results) == N_TARGETS


def test_bh_is_applied_over_tested_pairs_only(discovery_results):
    tested = discovery_results.dropna(subset=["p_value"])
    assert len(tested) == N_TARGETS - 2  # below_min_cells + not_testable_gene_filtered
    assert tested["p_value_bh"].notna().all()
    untested = discovery_results[discovery_results["p_value"].isna()]
    assert untested["p_value_bh"].isna().all()


def test_r_schema_element_columns_in_order(per_element_output):
    expected = ip.ELEMENT_R_COLUMNS + ip.ELEMENT_EXTRA_COLUMNS
    assert list(per_element_output.columns) == expected


def test_r_schema_guide_columns_in_order(run_dir):
    per_guide = pd.read_csv(run_dir / "pysceptre_per_guide_output.tsv.gz", sep="\t")
    expected = ip.GUIDE_R_COLUMNS + ip.GUIDE_EXTRA_COLUMNS
    assert list(per_guide.columns) == expected
    assert len(per_guide) > 0


def test_summary_separates_tested_guides_from_reported_pairs(run_dir):
    summary = pd.read_csv(
        run_dir / "pysceptre_inference" / "inference_summary.tsv", sep="\t"
    ).iloc[0]
    assert summary["n_guide_pairs"] == 90
    assert summary["n_guides_tested"] == 84


def test_count_tested_guides_ignores_invalid_pairs_and_counts_each_guide_once():
    rows = pd.DataFrame({
        "guide_id": ["a", "a", "a", "b", "c", "d", "e", "f", "g", None],
        "p_value": [0.0, 0.5, np.nan, 1.0, np.nan, np.inf, -np.inf, -0.1, 1.1, 0.2],
    })
    assert ip._count_tested_guides(rows) == 2
    assert ip._count_tested_guides(rows.iloc[4:]) == 0
    assert ip._count_tested_guides(rows.iloc[:0]) == 0


def test_calibration_summary_is_approximately_uniform(run_dir):
    summary = pd.read_csv(
        run_dir / "pysceptre_inference" / "calibration_summary.tsv", sep="\t"
    )
    row = summary.iloc[0]
    assert row["n_pairs"] > 0
    assert row["frac_p_lt_0.05"] < 0.15


def test_uns_keys_are_present(run_dir):
    mdata = mudata.read_h5mu(run_dir / "inference_mudata.h5mu")
    for key in (
        "per_element_results",
        "per_guide_results",
        "local_analysis_per_element_results",
        "local_analysis_per_guide_results",
    ):
        assert key in mdata.uns, key
    assert mdata.uns["inference_method"] == "pysceptre"


def test_local_analysis_per_element_results_found_by_the_shared_lookup_helper(run_dir):
    """The helper igv.py (and friends) use to find per-element result tables."""
    path = run_dir / "inference_mudata.h5mu"
    keys = qc_mudata_io.result_keys(path)
    assert "local_analysis_per_element_results" in keys
    columns = qc_mudata_io.result_table_columns(
        path, "local_analysis_per_element_results"
    )
    assert "log2_fc" in columns
    assert "p_value" in columns


def test_cellwise_source_response_matrix_matches_hand_computed_qc(tmp_path):
    """--cellwise-source response_matrix must use the tested-gene submatrix.

    Regression test for the bin/inference_pysceptre.py:403 fix
    (``pd.Index.isin`` already returns an ndarray, so the chained
    ``.to_numpy()`` raised ``AttributeError`` on every use of this flag).
    Beyond "it no longer crashes", this checks the flag is wired to the
    right data: the number of cells the cellwise QC gate keeps must equal a
    hand-computed quantile filter over the tested genes' own per-cell UMI and
    nonzero counts (never calling cellwise_qc_mask's caller, only the
    already-unit-tested primitive itself on an independently built
    submatrix), and must differ from the obs_totals choice run on the same
    fixture, where the gene sets genuinely disagree (the fixture has 40
    genes; only 29 are ever named by a pair under test).
    """
    import os

    from pysceptre_utils import cellwise_qc_mask

    mdata = _simulate_mudata()

    pairs = mdata.uns["pairs_to_test"]
    gene_var_names = pd.Index(mdata.mod["gene"].var_names)
    tested_genes = sorted(set(pairs["gene_id"]) & set(gene_var_names))
    assert len(tested_genes) == N_TARGETS - 1  # every target but MISSING_GENE_TARGET

    gene_matrix = sparse.csr_matrix(mdata.mod["gene"].X).T.tocsr()  # genes x cells
    gene_mask = gene_var_names.isin(tested_genes)
    tested_matrix = gene_matrix[gene_mask]
    hand_n_umis = np.asarray(tested_matrix.sum(axis=0)).ravel()
    hand_n_nonzero = np.asarray((tested_matrix > 0).sum(axis=0)).ravel()
    hand_keep = cellwise_qc_mask(
        hand_n_umis, hand_n_nonzero, (0.01, 0.99), (0.01, 0.99)
    )
    hand_n_retained = int(hand_keep.sum())

    mudata_path = tmp_path / "mudata_inference_input.h5mu"
    mdata.write(mudata_path)
    mode_path = tmp_path / "inference_mode.json"
    mode_path.write_text(
        json.dumps({"analysis_moi": "high", "sceptre_control_group": "complement"})
    )

    def _run(cellwise_source, outdir_name):
        cwd = pathlib.Path.cwd()
        os.chdir(tmp_path)
        try:
            rc = ip.main(
                [
                    str(mudata_path),
                    "--mode-json",
                    str(mode_path),
                    "--outdir",
                    outdir_name,
                    "--n-jobs",
                    "1",
                    "--min-cells-per-target",
                    str(MIN_CELLS_PER_TARGET),
                    "--n-nonzero-trt",
                    "7",
                    "--n-nonzero-cntrl",
                    "7",
                    "--cellwise-range",
                    "0.01,0.99",
                    "--alpha",
                    str(ALPHA),
                    "--seed",
                    "4",
                    "--side",
                    "both",
                    "--per-guide",
                    "false",
                    "--cellwise-source",
                    cellwise_source,
                ]
            )
        finally:
            os.chdir(cwd)
        assert rc == 0
        return pd.read_csv(tmp_path / outdir_name / "inference_summary.tsv", sep="\t")

    summary_response_matrix = _run(
        "response_matrix", "pysceptre_inference_response_matrix"
    )
    for name in (
        "cells_per_target.tsv",
        "discovery_results.tsv",
        "inference_summary.tsv",
    ):
        assert (tmp_path / "pysceptre_inference_response_matrix" / name).exists(), name
    assert (tmp_path / "pysceptre_per_element_output.tsv.gz").exists()

    summary_obs_totals = _run("obs_totals", "pysceptre_inference_obs_totals")

    n_retained_response_matrix = int(
        summary_response_matrix["n_cells_after_cellwise_qc"].iloc[0]
    )
    n_retained_obs_totals = int(summary_obs_totals["n_cells_after_cellwise_qc"].iloc[0])

    assert n_retained_response_matrix == hand_n_retained
    assert n_retained_response_matrix != n_retained_obs_totals


@pytest.fixture(scope="module")
def no_qc_pass_run(tmp_path_factory):
    """Every pair fails pairwise QC: all outputs must still be written."""
    tmp_path = tmp_path_factory.mktemp("pysceptre_no_qc_pass")
    mdata = _simulate_mudata()
    mudata_path = tmp_path / "mudata_inference_input.h5mu"
    mdata.write(mudata_path)
    mode_path = tmp_path / "inference_mode.json"
    mode_path.write_text(
        json.dumps({"analysis_moi": "high", "sceptre_control_group": "complement"})
    )
    import os

    cwd = pathlib.Path.cwd()
    os.chdir(tmp_path)
    try:
        rc = ip.main(
            [
                str(mudata_path),
                "--mode-json",
                str(mode_path),
                "--outdir",
                "pysceptre_inference",
                "--n-jobs",
                "2",
                "--min-cells-per-target",
                str(MIN_CELLS_PER_TARGET),
                "--n-nonzero-trt",
                "100000",
                "--n-nonzero-cntrl",
                "100000",
                "--per-guide",
                "false",
            ]
        )
    finally:
        os.chdir(cwd)
    assert rc == 0
    return tmp_path


def test_all_files_written_when_no_pair_passes_qc(no_qc_pass_run):
    outdir = no_qc_pass_run / "pysceptre_inference"
    for name in (
        "cells_per_target.tsv",
        "discovery_results.tsv",
        "calibration_matched.tsv",
        "calibration_summary.tsv",
        "inference_summary.tsv",
    ):
        assert (outdir / name).exists(), name
    discovery = pd.read_csv(outdir / "discovery_results.tsv", sep="\t")
    tested_but_failed = discovery[
        discovery["grna_target"].isin(
            [
                t
                for t in [f"target_{i:03d}" for i in range(N_TARGETS)]
                if t not in (LOW_CELL_TARGET, MISSING_GENE_TARGET)
            ]
        )
    ]
    assert (tested_but_failed["test_status"] == "failed_pairwise_qc").all()
    assert tested_but_failed["p_value"].isna().all()
    calibration_summary = pd.read_csv(outdir / "calibration_summary.tsv", sep="\t")
    assert calibration_summary.loc[0, "note"] != ""
    for name in (
        "inference_mudata.h5mu",
        "pysceptre_per_element_output.tsv.gz",
        "pysceptre_per_guide_output.tsv.gz",
    ):
        assert (no_qc_pass_run / name).exists(), name
    per_guide_output = pd.read_csv(
        no_qc_pass_run / "pysceptre_per_guide_output.tsv.gz", sep="\t"
    )
    assert list(per_guide_output.columns) == ip.GUIDE_R_COLUMNS + ip.GUIDE_EXTRA_COLUMNS
    assert len(per_guide_output) == 0
    summary = pd.read_csv(outdir / "inference_summary.tsv", sep="\t").iloc[0]
    assert summary["n_guides_tested"] == summary["n_guide_pairs"] == 0


# --- gene id version normalisation ------------------------------------------


def test_match_gene_ids_falls_back_to_version_stripped_match():
    mapping = ip.match_gene_ids(
        ["ENSG001.3", "ENSG002"], ["ENSG001", "ENSG002.1", "ENSG999"]
    )
    assert mapping["ENSG001"] == "ENSG001.3"
    assert mapping["ENSG002.1"] == "ENSG002"
    assert mapping["ENSG999"] is None


# --- pairs_to_test read back from h5mu with categorical columns -------------


def _categorical_pairs():
    """Two (guide, gene) pairs over a vocabulary with unused categories.

    MuData can return uns['pairs_to_test'] with categorical string columns, and
    a filtered table keeps categories no row uses.
    """
    pairs = pd.DataFrame(
        {
            "guide_id": ["g1", "g2"],
            "gene_id": ["ENSG001", "ENSG002"],
            "intended_target_key": ["T1", "T2"],
            "intended_target_name": ["T1", "T2"],
            "intended_target_chr": ["chr1", "chr2"],
            "intended_target_start": [1, 2],
            "intended_target_end": [10, 20],
        }
    )
    for col, extra in (
        ("gene_id", "ENSG003"),
        ("intended_target_key", "T3"),
        ("guide_id", "g3"),
    ):
        pairs[col] = pd.Categorical(pairs[col], categories=sorted({*pairs[col], extra}))
    return pairs


def test_plain_pairs_table_drops_categorical_dtypes():
    plain = ip.plain_pairs_table(_categorical_pairs())
    assert not any(isinstance(t, pd.CategoricalDtype) for t in plain.dtypes)
    assert plain["gene_id"].tolist() == ["ENSG001", "ENSG002"]


def test_target_table_has_one_row_per_requested_pair_for_categorical_input():
    gene_id_map = {"ENSG001": "ENSG001", "ENSG002": "ENSG002", "ENSG003": "ENSG003"}
    table = ip.build_target_table(_categorical_pairs(), gene_id_map, min_cells=1)
    assert sorted(zip(table["intended_target_key"], table["gene_id"])) == [
        ("T1", "ENSG001"),
        ("T2", "ENSG002"),
    ]


# --- wiring: the pysceptre branch, resolve_inference_mode, and every flag ----


def _read(relative):
    return (REPO_ROOT / relative).read_text()


def _flags(script_text):
    # The module's script block also calls pysceptre_plots.py to draw the
    # result figures; only the inference_pysceptre.py invocation's
    # own flags belong to this script's parser, so stop at the blank line
    # that separates the two commands.
    block = script_text.split("inference_pysceptre.py", 1)[1].split("\n\n", 1)[0]
    return set(re.findall(r"(--[a-z][a-z0-9-]*)", block))


def _parser_flags(module_name):
    module = __import__(module_name)
    return {
        opt
        for action in module.build_parser()._actions
        for opt in action.option_strings
    }


def test_pysceptre_branch_exists_and_uses_resolve_inference_mode():
    workflow = _read("subworkflows/local/inference_pipeline/main.nf")
    assert (
        "include { inference_pysceptre } from '../../../modules/local/inference_pysceptre'"
        in workflow
    )
    assert 'params.INFERENCE_method == "pysceptre"' in workflow
    pysceptre_branch = workflow.split('params.INFERENCE_method == "pysceptre"')[
        1
    ].split("else if")[0]
    assert "resolve_inference_mode(" in pysceptre_branch
    assert "inference_pysceptre(mudata_input, ModeJson.json)" in pysceptre_branch
    assert "calibration_output = calibration_placeholder" in pysceptre_branch


def test_every_flag_the_module_passes_exists_on_the_script():
    module = _read("modules/local/inference_pysceptre/main.nf")
    passed = _flags(module)
    known = _parser_flags("inference_pysceptre")
    unknown = sorted(passed - known)
    assert not unknown, f"module passes flags the script does not define: {unknown}"


def test_module_has_no_container_and_reuses_the_pysceptre_environment():
    module = _read("modules/local/inference_pysceptre/main.nf")
    assert "container" not in module
    assert "guide_assignment_pysceptre/environment.yml" in module
    assert "cache 'lenient'" in module


def test_resampling_approximation_flag_is_wired_everywhere():
    module = _read("modules/local/inference_pysceptre/main.nf")
    assert "--resampling-approximation" in module
    assert "${params.INFERENCE_SCEPTRE_resampling_approximation}" in module
    assert "--resampling-approximation" in _parser_flags("inference_pysceptre")
    docs = _read("docs/inference.md")
    assert "INFERENCE_SCEPTRE_resampling_approximation" in docs


def test_params_declared_in_config_and_schema():
    config = _read("nextflow.config")
    schema = json.loads(_read("nextflow_schema.json"))
    declared = {}
    for group in schema.get("definitions", schema.get("$defs", {})).values():
        declared.update(group.get("properties", {}))
    params = (
        "INFERENCE_PYSCEPTRE_min_cells_per_target",
        "INFERENCE_PYSCEPTRE_n_nonzero_trt_thresh",
        "INFERENCE_PYSCEPTRE_n_nonzero_cntrl_thresh",
        "INFERENCE_PYSCEPTRE_cellwise_qc_range",
        "INFERENCE_PYSCEPTRE_alpha",
        "INFERENCE_PYSCEPTRE_seed",
        "INFERENCE_PYSCEPTRE_per_guide",
        "INFERENCE_PYSCEPTRE_calibration_group_size",
        "INFERENCE_PYSCEPTRE_calibration_groups_per_gene",
    )
    for name in params:
        assert re.search(rf"^\s*{name} = ", config, re.MULTILINE), name
        assert name in declared, name
    assert "pysceptre" in declared["INFERENCE_method"]["enum"]


# =============================================================================
# Calibration population, resampling flag and assignment-layer checks
# =============================================================================
#
# 1. Matched calibration's pairwise-QC gate must count the control population
#    the way run_calibration_check(control_group=...) actually tests it: under
#    "complement" that is every other cell (unchanged); under "nt_cells" it is
#    the *other* non-targeting cells, because run_calibration_check restricts
#    the whole universe to the NT-cell pool first (pysceptre's
#    pipeline.api.nt_cell_pool / nt_cells restriction) before testing a
#    synthetic target's complement.
# 2. INFERENCE_SCEPTRE_resampling_approximation must reach both
#    run_discovery_analysis and run_calibration_check.
# 3. A missing guide_assignment layer must raise, not silently fall back to
#    raw guide.X (treated cells must come from the assignment layer).


def test_calibration_qc_population_restricts_to_the_nt_pool_under_nt_cells():
    """Hand-counted regression for the matched-calibration QC gate under nt_cells.

    14 cells; NT guides nt_a (0-3), nt_b (4,5), nt_c (6-9) cover cells 0-9;
    cells 10-13 belong to a targeting guide (irrelevant to the NT pool). One
    gene, nonzero in cells {0,2,4,6,7,9,11,12}. The synthetic group is
    nt_a&nt_b (cells 0-5).

    Correct (restricted-to-NT-pool) control: the *other* NT cells, 6-9 ->
    nonzero at {6,7,9} -> n_nonzero_cntrl = 3.
    The pre-fix bug (complement over every cell) used cells {6,7,8,9,10,11,12,13}
    -> nonzero at {6,7,9,11,12} -> n_nonzero_cntrl = 5. The two must differ,
    or this regression test is not exercising the fix.
    """
    from pysceptre.pipeline.power import annotate_pairwise_qc

    n_cells = 14
    gene_row = np.array([1, 0, 1, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0], dtype=np.int64)
    response_matrix = sparse.csr_matrix(gene_row[None, :])
    gene_ids = ["GENE0"]
    ntc_grna_cells = {
        "nt_a": np.array([0, 1, 2, 3]),
        "nt_b": np.array([4, 5]),
        "nt_c": np.array([6, 7, 8, 9]),
    }
    target_cells = {"nt_a&nt_b": np.array([0, 1, 2, 3, 4, 5])}
    pairs = pd.DataFrame({"response_id": ["GENE0"], "grna_target": ["nt_a&nt_b"]})

    matrix, cells, pool_n_cells = ip._calibration_qc_population(
        response_matrix, target_cells, ntc_grna_cells, "nt_cells", n_cells
    )
    qc = annotate_pairwise_qc(
        pairs,
        matrix,
        gene_ids,
        cells,
        pool_n_cells,
        n_nonzero_trt_thresh=0,
        n_nonzero_cntrl_thresh=0,
    )
    row = qc.iloc[0]
    assert row["n_nonzero_trt"] == 3
    assert row["n_nonzero_cntrl"] == 3  # the correct, NT-pool-restricted count

    # The pre-fix behaviour (no restriction) would have given 5, not 3: confirm
    # the two populations really do disagree, so this test is not vacuous.
    unrestricted_qc = annotate_pairwise_qc(
        pairs,
        response_matrix,
        gene_ids,
        target_cells,
        n_cells,
        n_nonzero_trt_thresh=0,
        n_nonzero_cntrl_thresh=0,
    )
    assert unrestricted_qc.iloc[0]["n_nonzero_cntrl"] == 5


def test_calibration_qc_population_is_unchanged_under_complement():

    n_cells = 14
    gene_row = np.array([1, 0, 1, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0], dtype=np.int64)
    response_matrix = sparse.csr_matrix(gene_row[None, :])
    target_cells = {"nt_a&nt_b": np.array([0, 1, 2, 3, 4, 5])}
    matrix, cells, pool_n_cells = ip._calibration_qc_population(
        response_matrix, target_cells, {}, "complement", n_cells
    )
    assert pool_n_cells == n_cells
    assert matrix is response_matrix
    assert cells is target_cells


def _partition_cells(rng, n_cells, guide_sizes):
    """Disjoint cell indices per guide (a true low-MOI singleton assignment)."""
    order = rng.permutation(n_cells)
    cells, start = {}, 0
    for guide_id, size in guide_sizes.items():
        cells[guide_id] = np.sort(order[start : start + size])
        start += size
    return cells


def _low_moi_nt_cells_mudata(seed=11):
    """A small low-MOI (singleton) screen with an NT pool, for nt_cells mode.

    3 targets x 3 guides (40 cells each, disjoint) + 6 NT guides (40 cells
    each, disjoint): 600 cells total, every cell under exactly one guide, as
    control_group='nt_cells' (moi='low') requires.
    """
    rng = np.random.default_rng(seed)
    n_targets, n_guides_per_target, n_nt = 3, 3, 6
    per_guide = 40
    target_names = [f"ntc_target_{i}" for i in range(n_targets)]
    gene_ids = [f"NTCGENE{i}" for i in range(n_targets)]

    guide_sizes = {}
    guide_target_key, guide_targeting, guide_ids = [], [], []
    for t in target_names:
        for g in range(n_guides_per_target):
            guide_id = f"{t}_g{g}"
            guide_ids.append(guide_id)
            guide_target_key.append(t)
            guide_targeting.append(True)
            guide_sizes[guide_id] = per_guide
    nt_ids = [f"NT_g{i}" for i in range(n_nt)]
    for nt in nt_ids:
        guide_ids.append(nt)
        guide_target_key.append("")
        guide_targeting.append(False)
        guide_sizes[nt] = per_guide
    n_cells = sum(guide_sizes.values())
    cell_ids = [f"cell{i}" for i in range(n_cells)]

    guide_cells = _partition_cells(rng, n_cells, guide_sizes)
    assignment = np.zeros((n_cells, len(guide_ids)), dtype=np.int8)
    for j, guide_id in enumerate(guide_ids):
        assignment[guide_cells[guide_id], j] = 1

    gene_counts = rng.poisson(20, size=(n_cells, len(gene_ids))).astype(np.int32)
    total_gene_umis = gene_counts.sum(axis=1).astype(float)
    num_expressed_genes = (gene_counts > 0).sum(axis=1).astype(float)

    guide_raw = rng.poisson(0.2, size=(n_cells, len(guide_ids))).astype(np.int32)
    guide_raw[assignment.astype(bool)] = rng.poisson(40, size=int(assignment.sum()))
    total_guide_umis = guide_raw.sum(axis=1).astype(float)

    obs = pd.DataFrame(
        {
            "total_gene_umis": total_gene_umis,
            "num_expressed_genes": num_expressed_genes,
            "total_guide_umis": total_guide_umis,
            "batch": "b0",
        },
        index=cell_ids,
    )
    gene = anndata.AnnData(
        X=sparse.csr_matrix(gene_counts),
        obs=pd.DataFrame(index=cell_ids),
        var=pd.DataFrame(index=gene_ids),
    )
    guide_var = pd.DataFrame(
        {
            "guide_id": guide_ids,
            "intended_target_key": guide_target_key,
            "intended_target_name": [
                (t if t else "non-targeting") for t in guide_target_key
            ],
            "targeting": guide_targeting,
        },
        index=guide_ids,
    )
    guide = anndata.AnnData(
        X=sparse.csr_matrix(guide_raw), obs=pd.DataFrame(index=cell_ids), var=guide_var
    )
    guide.layers["guide_assignment"] = sparse.csr_matrix(assignment)

    mdata = mudata.MuData({"gene": gene, "guide": guide})
    mdata.obs = obs

    pairs_rows = []
    for i, t in enumerate(target_names):
        for g in range(n_guides_per_target):
            pairs_rows.append(
                {
                    "guide_id": f"{t}_g{g}",
                    "gene_id": gene_ids[i],
                    "intended_target_name": t,
                    "intended_target_chr": "chr1",
                    "intended_target_start": 1000.0,
                    "intended_target_end": 1100.0,
                    "intended_target_key": t,
                    "pair_type": "discovery",
                }
            )
    mdata.uns["pairs_to_test"] = pd.DataFrame(pairs_rows)
    return mdata


def test_nt_cells_run_completes_and_writes_every_output(tmp_path):
    mdata = _low_moi_nt_cells_mudata()
    mudata_path = tmp_path / "mudata_inference_input.h5mu"
    mdata.write(mudata_path)
    mode_path = tmp_path / "inference_mode.json"
    mode_path.write_text(
        json.dumps({"analysis_moi": "low", "sceptre_control_group": "nt_cells"})
    )

    import os

    cwd = pathlib.Path.cwd()
    os.chdir(tmp_path)
    try:
        rc = ip.main(
            [
                str(mudata_path),
                "--mode-json",
                str(mode_path),
                "--outdir",
                "pysceptre_inference",
                "--n-jobs",
                "2",
                "--min-cells-per-target",
                "50",
                "--n-nonzero-trt",
                "7",
                "--n-nonzero-cntrl",
                "7",
                "--per-guide",
                "false",
                "--calibration-group-size",
                "2",
                "--calibration-groups-per-gene",
                "1",
            ]
        )
    finally:
        os.chdir(cwd)
    assert rc == 0

    outdir = tmp_path / "pysceptre_inference"
    for name in (
        "cells_per_target.tsv",
        "discovery_results.tsv",
        "calibration_matched.tsv",
        "calibration_summary.tsv",
        "inference_summary.tsv",
    ):
        assert (outdir / name).exists(), name
    for name in (
        "inference_mudata.h5mu",
        "pysceptre_per_element_output.tsv.gz",
        "pysceptre_per_guide_output.tsv.gz",
    ):
        assert (tmp_path / name).exists(), name

    discovery = pd.read_csv(outdir / "discovery_results.tsv", sep="\t")
    assert len(discovery) == 3
    assert discovery["p_value"].notna().any(), "nt_cells discovery tested nothing"

    matched = pd.read_csv(outdir / "calibration_matched.tsv", sep="\t")
    assert len(matched) > 0, "nt_cells matched calibration tested nothing"
    assert matched["p_value"].notna().any()


def _tiny_high_moi_mudata(seed=3, with_assignment_layer=True):
    """A minimal high-MOI screen, for the resampling-approximation and
    guide_assignment-layer tests, where the actual statistics do not matter.
    """
    rng = np.random.default_rng(seed)
    n_cells = 60
    guide_ids = ["T1_g0", "T1_g1", "T1_g2", "NT_g0", "NT_g1", "NT_g2"]
    guide_target_key = ["T1", "T1", "T1", "", "", ""]
    guide_targeting = [True, True, True, False, False, False]
    cell_ids = [f"cell{i}" for i in range(n_cells)]
    gene_ids = ["GENE0", "GENE1"]

    assignment = np.zeros((n_cells, len(guide_ids)), dtype=np.int8)
    for j in range(len(guide_ids)):
        picked = rng.choice(n_cells, size=15, replace=False)
        assignment[picked, j] = 1

    gene_counts = rng.poisson(10, size=(n_cells, len(gene_ids))).astype(np.int32)
    total_gene_umis = gene_counts.sum(axis=1).astype(float)
    num_expressed_genes = (gene_counts > 0).sum(axis=1).astype(float)
    guide_raw = rng.poisson(0.2, size=(n_cells, len(guide_ids))).astype(np.int32)
    guide_raw[assignment.astype(bool)] = rng.poisson(40, size=int(assignment.sum()))
    total_guide_umis = guide_raw.sum(axis=1).astype(float)

    obs = pd.DataFrame(
        {
            "total_gene_umis": total_gene_umis,
            "num_expressed_genes": num_expressed_genes,
            "total_guide_umis": total_guide_umis,
            "batch": "b0",
        },
        index=cell_ids,
    )
    gene = anndata.AnnData(
        X=sparse.csr_matrix(gene_counts),
        obs=pd.DataFrame(index=cell_ids),
        var=pd.DataFrame(index=gene_ids),
    )
    guide_var = pd.DataFrame(
        {
            "guide_id": guide_ids,
            "intended_target_key": guide_target_key,
            "intended_target_name": [
                (t if t else "non-targeting") for t in guide_target_key
            ],
            "targeting": guide_targeting,
        },
        index=guide_ids,
    )
    guide = anndata.AnnData(
        X=sparse.csr_matrix(guide_raw), obs=pd.DataFrame(index=cell_ids), var=guide_var
    )
    if with_assignment_layer:
        guide.layers["guide_assignment"] = sparse.csr_matrix(assignment)

    mdata = mudata.MuData({"gene": gene, "guide": guide})
    mdata.obs = obs
    mdata.uns["pairs_to_test"] = pd.DataFrame(
        [
            {
                "guide_id": f"T1_g{g}",
                "gene_id": "GENE0",
                "intended_target_name": "T1",
                "intended_target_chr": "chr1",
                "intended_target_start": 1000.0,
                "intended_target_end": 1100.0,
                "intended_target_key": "T1",
                "pair_type": "discovery",
            }
            for g in range(3)
        ]
    )
    return mdata


def _write_tiny_run_inputs(tmp_path, mdata, control_group="complement", moi="high"):
    mudata_path = tmp_path / "mudata_inference_input.h5mu"
    mdata.write(mudata_path)
    mode_path = tmp_path / "inference_mode.json"
    mode_path.write_text(
        json.dumps({"analysis_moi": moi, "sceptre_control_group": control_group})
    )
    return mudata_path, mode_path


def test_raises_without_guide_assignment_layer(tmp_path):
    mdata = _tiny_high_moi_mudata(with_assignment_layer=False)
    mudata_path, mode_path = _write_tiny_run_inputs(tmp_path, mdata)
    import os

    cwd = pathlib.Path.cwd()
    os.chdir(tmp_path)
    try:
        with pytest.raises(ValueError, match="guide_assignment"):
            ip.main(
                [
                    str(mudata_path),
                    "--mode-json",
                    str(mode_path),
                    "--outdir",
                    "pysceptre_inference",
                ]
            )
    finally:
        os.chdir(cwd)


def test_resampling_approximation_reaches_both_pysceptre_calls(tmp_path, monkeypatch):
    import pysceptre

    mdata = _tiny_high_moi_mudata()
    mudata_path, mode_path = _write_tiny_run_inputs(tmp_path, mdata)

    calls = []

    def fake_run_discovery_analysis(
        response_matrix, gene_ids, covariate_matrix, grna_target_cells, pairs, **kwargs
    ):
        calls.append(("discovery", kwargs))
        return pd.DataFrame(
            {
                "response_id": pairs["response_id"].to_numpy(),
                "grna_target": pairs["grna_target"].to_numpy(),
                "p_value": 0.5,
                "fold_change": 1.0,
                "se_fold_change": 0.1,
            }
        )

    def fake_run_calibration_check(
        response_matrix, gene_ids, covariate_matrix, ntc_grna_cells, **kwargs
    ):
        calls.append(("calibration", kwargs))
        pairs = kwargs["negative_control_pairs"]
        return pd.DataFrame(
            {
                "response_id": pairs["response_id"].to_numpy(),
                "grna_target": pairs["grna_target"].to_numpy(),
                "p_value": 0.5,
                "fold_change": 1.0,
                "se_fold_change": 0.1,
            }
        )

    monkeypatch.setattr(
        pysceptre, "run_discovery_analysis", fake_run_discovery_analysis
    )
    monkeypatch.setattr(pysceptre, "run_calibration_check", fake_run_calibration_check)

    import os

    cwd = pathlib.Path.cwd()
    os.chdir(tmp_path)
    try:
        rc = ip.main(
            [
                str(mudata_path),
                "--mode-json",
                str(mode_path),
                "--outdir",
                "pysceptre_inference",
                "--min-cells-per-target",
                "3",
                "--n-nonzero-trt",
                "1",
                "--n-nonzero-cntrl",
                "1",
                "--per-guide",
                "false",
                "--calibration-group-size",
                "1",
                "--calibration-groups-per-gene",
                "1",
                "--resampling-approximation",
                "no_approximation",
            ]
        )
    finally:
        os.chdir(cwd)
    assert rc == 0

    discovery_calls = [kwargs for name, kwargs in calls if name == "discovery"]
    calibration_calls = [kwargs for name, kwargs in calls if name == "calibration"]
    assert discovery_calls, "run_discovery_analysis was never called"
    assert calibration_calls, "run_calibration_check was never called"
    assert all(
        kwargs.get("resampling_approximation") == "no_approximation"
        for kwargs in discovery_calls
    )
    assert all(
        kwargs.get("resampling_approximation") == "no_approximation"
        for kwargs in calibration_calls
    )


# --- --calibration-only: cellwise QC + matched calibration only. ---


def _run_calibration_only(tmp_path, mdata, **extra_args):
    import os

    mudata_path, mode_path = _write_tiny_run_inputs(tmp_path, mdata)
    argv = [
        str(mudata_path),
        "--mode-json",
        str(mode_path),
        "--outdir",
        "pysceptre_inference",
        "--calibration-only",
        "true",
        "--calibration-group-size",
        "2",
        "--calibration-groups-per-gene",
        "1",
        "--min-cells-per-target",
        "3",
        "--n-nonzero-trt",
        "1",
        "--n-nonzero-cntrl",
        "1",
    ]
    for key, value in extra_args.items():
        argv += [f"--{key.replace('_', '-')}", str(value)]
    cwd = pathlib.Path.cwd()
    os.chdir(tmp_path)
    try:
        rc = ip.main(argv)
    finally:
        os.chdir(cwd)
    assert rc == 0
    return tmp_path / "pysceptre_inference"


def test_calibration_only_writes_calibration_outputs_and_no_discovery_tables(tmp_path):
    outdir = _run_calibration_only(tmp_path, _tiny_high_moi_mudata())

    assert (outdir / "calibration_matched.tsv").exists()
    assert (outdir / "calibration_summary.tsv").exists()
    assert (outdir / "inference_summary.tsv").exists()

    # No per-element/per-guide tables and no MuData, in the outdir or the cwd
    # inference_pysceptre.py's full run otherwise writes them to.
    assert not (outdir / "discovery_results.tsv").exists()
    assert not (outdir / "cells_per_target.tsv").exists()
    assert not (tmp_path / "pysceptre_per_element_output.tsv.gz").exists()
    assert not (tmp_path / "pysceptre_per_guide_output.tsv.gz").exists()
    assert not (tmp_path / "inference_mudata.h5mu").exists()


def test_calibration_only_summary_has_cells_after_qc_and_design_columns(tmp_path):
    outdir = _run_calibration_only(tmp_path, _tiny_high_moi_mudata())
    summary = pd.read_csv(outdir / "inference_summary.tsv", sep="\t")
    row = summary.iloc[0]
    assert "n_cells_after_cellwise_qc" in summary.columns
    assert row["n_cells_after_cellwise_qc"] > 0
    assert "design" in summary.columns
    assert isinstance(row["design"], str) and "intercept" in row["design"]


def test_calibration_only_responses_are_pairs_to_test_genes_not_discovery_passing(
    tmp_path,
):
    """Responses are every pairs_to_test gene present in the gene matrix, not a
    discovery-passing subset -- calibration-only never runs discovery, so
    there is no pairwise-QC-passing set to restrict to.
    """
    outdir = _run_calibration_only(tmp_path, _tiny_high_moi_mudata())
    matched = pd.read_csv(outdir / "calibration_matched.tsv", sep="\t")
    assert len(matched) > 0
    assert set(matched["response_id"]) == {
        "GENE0"
    }  # the fixture's only pairs_to_test gene


def test_calibration_only_raises_without_guide_assignment_layer(tmp_path):
    import os

    mdata = _tiny_high_moi_mudata(with_assignment_layer=False)
    mudata_path, mode_path = _write_tiny_run_inputs(tmp_path, mdata)
    cwd = pathlib.Path.cwd()
    os.chdir(tmp_path)
    try:
        with pytest.raises(ValueError, match="guide_assignment"):
            ip.main(
                [
                    str(mudata_path),
                    "--mode-json",
                    str(mode_path),
                    "--outdir",
                    "pysceptre_inference",
                    "--calibration-only",
                    "true",
                ]
            )
    finally:
        os.chdir(cwd)


# --- regression: the design-obs-pull filter. ---


def _materialized_full_run_mudata_with_custom_covariate():
    """``_tiny_high_moi_mudata`` plus a raw ``cov_x`` categorical column kept on
    ``gene.obs`` (``mudata_concat.py`` keeps samplesheet ``cov_*`` columns there
    for PCA overlays), materialized with a non-``'none'`` ``INFERENCE_COV_CUSTOM``
    via the same ``prepare_inference.covariate_config_from_flags`` conversion the
    pipeline's CLI uses.

    This is the exact situation that exposed the mudata obs-pull bug: a raw
    source column surviving on ``gene.obs`` next to its encoded dummy at the
    top level. Here it feeds the FULL discovery path (not
    ``--calibration-only``), which shares the same ``obs_for_design`` filter.
    """
    mdata = _tiny_high_moi_mudata()
    # materialize_shared_covariates' validate_positive is stricter than
    # inference_pysceptre.main()'s own log1p fallback; top up any cell this
    # fixture happened to leave at zero raw guide UMIs.
    guide = mdata.mod["guide"]
    guide_x = np.asarray(guide.X.todense())
    zero_cells = np.flatnonzero(guide_x.sum(axis=1) == 0)
    guide_x[zero_cells, 0] += 1
    guide.X = sparse.csr_matrix(guide_x)

    n_cells = mdata.n_obs
    mdata.mod["gene"].obs["cov_x"] = np.where(np.arange(n_cells) % 2 == 0, "A", "B")

    config = covariate_config_from_flags(
        mito="false",
        batch="true",
        ribo="false",
        detected_genes="true",
        guide_count="false",
        guide_umis="true",
        custom="cov_x",
    )
    materialize_shared_covariates(mdata, config=config)
    return mdata


def test_full_discovery_design_excludes_obs_pull_duplicates_and_keeps_custom_dummy(
    tmp_path,
):
    """A raw cov_* categorical column surviving on gene.obs must not leak into
    the design mudata's read-time obs "pull" exposes, on the FULL discovery
    path every production run with INFERENCE_COV_CUSTOM active actually takes
    -- not just --calibration-only.
    """
    import os

    mdata = _materialized_full_run_mudata_with_custom_covariate()
    mudata_path, mode_path = _write_tiny_run_inputs(tmp_path, mdata)

    cwd = pathlib.Path.cwd()
    os.chdir(tmp_path)
    try:
        rc = ip.main(
            [
                str(mudata_path),
                "--mode-json",
                str(mode_path),
                "--outdir",
                "pysceptre_inference",
                "--min-cells-per-target",
                "3",
                "--n-nonzero-trt",
                "1",
                "--n-nonzero-cntrl",
                "1",
                "--per-guide",
                "false",
                "--calibration-group-size",
                "2",
                "--calibration-groups-per-gene",
                "1",
                "--cellwise-source",
                "response_matrix",
            ]
        )
    finally:
        os.chdir(cwd)
    assert rc == 0

    summary = pd.read_csv(
        tmp_path / "pysceptre_inference" / "inference_summary.tsv", sep="\t"
    )
    design = summary.iloc[0]["design"]
    # The encoded custom dummy (B is the non-reference level) must survive...
    assert "cov_x__B" in design, design
    # ...and no mudata-obs-pull-artifact column must leak in alongside it.
    assert "gene:" not in design, design
    assert "guide:" not in design, design


# --- multi-gene pair sets: every (target, gene) / (guide, gene) pair is tested. ---
#
# The default pairing strategy can pair one element (and so each of its guides)
# with several genes, e.g. a cis window. Each pair must be its own row with its
# own p-value; BH must run over the true number of tested pairs.

SNAPSHOT_DIR = REPO_ROOT / "tests" / "fixtures" / "pysceptre_on_target_prefix"
MULTI_GENE_TARGET = TRUE_POSITIVE_TARGETS[0]  # knockdown planted on GENE00
MULTI_GENE_OWN = "GENE00"
MULTI_GENE_NULL = "GENE35"  # expressed, but no target's own gene: a null pair
MULTI_GENE_ABSENT = "GENE_ABSENT_FROM_MATRIX"


def _multi_gene_mudata():
    """``_simulate_mudata`` with MULTI_GENE_TARGET also paired with a null gene
    and with a gene absent from the gene matrix (each guide gets both pairs)."""
    mdata = _simulate_mudata()
    pairs = pd.DataFrame(mdata.uns["pairs_to_test"])
    own = pairs[pairs["intended_target_key"] == MULTI_GENE_TARGET]
    extra = pd.concat(
        [own.assign(gene_id=MULTI_GENE_NULL), own.assign(gene_id=MULTI_GENE_ABSENT)]
    )
    mdata.uns["pairs_to_test"] = pd.concat([pairs, extra], ignore_index=True)
    return mdata


def _run_full(tmp_path, mdata, per_guide="true"):
    import os

    mudata_path, mode_path = _write_tiny_run_inputs(tmp_path, mdata)
    cwd = pathlib.Path.cwd()
    os.chdir(tmp_path)
    try:
        rc = ip.main(
            [
                str(mudata_path),
                "--mode-json",
                str(mode_path),
                "--outdir",
                "pysceptre_inference",
                "--n-jobs",
                "3",
                "--min-cells-per-target",
                str(MIN_CELLS_PER_TARGET),
                "--alpha",
                str(ALPHA),
                "--seed",
                "4",
                "--per-guide",
                per_guide,
            ]
        )
    finally:
        os.chdir(cwd)
    assert rc == 0
    return tmp_path


@pytest.fixture(scope="module")
def multi_gene_run(tmp_path_factory):
    return _run_full(
        tmp_path_factory.mktemp("pysceptre_multi_gene"), _multi_gene_mudata()
    )


def _bh(p):
    from scipy import stats

    return stats.false_discovery_control(np.asarray(p, dtype=float), method="bh")


def test_multi_gene_element_has_one_row_per_target_gene_pair(multi_gene_run):
    discovery = pd.read_csv(
        multi_gene_run / "pysceptre_inference" / "discovery_results.tsv", sep="\t"
    )
    assert len(discovery) == N_TARGETS + 2
    assert not discovery.duplicated(["grna_target", "response_id"]).any()
    rows = discovery[discovery["grna_target"] == MULTI_GENE_TARGET].set_index(
        "response_id", drop=False
    )
    # The absent gene is reported per pair, with no p-value; response_id is
    # NaN there, so look it up by status.
    assert (rows["test_status"] == "not_testable_gene_filtered").sum() == 1
    own = rows.loc[MULTI_GENE_OWN]
    null = rows.loc[MULTI_GENE_NULL]
    assert own["test_status"] == "significant"
    assert own["p_value"] < 1e-20
    # The null gene carries its own p-value, not the knocked-down gene's.
    assert null["p_value"] > 1e-3
    assert null["p_value"] != own["p_value"]
    assert null["fold_change"] != own["fold_change"]


def test_multi_gene_element_bh_runs_over_the_true_pair_count(multi_gene_run):
    discovery = pd.read_csv(
        multi_gene_run / "pysceptre_inference" / "discovery_results.tsv", sep="\t"
    )
    tested = discovery.dropna(subset=["p_value"])
    # 30 on-target pairs - below_min_cells - missing gene + the extra null pair.
    assert len(tested) == N_TARGETS - 2 + 1
    np.testing.assert_allclose(tested["p_value_bh"], _bh(tested["p_value"]))


def test_multi_gene_cells_per_target_stays_one_row_per_target(multi_gene_run):
    cells = pd.read_csv(
        multi_gene_run / "pysceptre_inference" / "cells_per_target.tsv", sep="\t"
    )
    assert len(cells) == N_TARGETS
    assert not cells["intended_target_name"].duplicated().any()
    row = cells.set_index("intended_target_name").loc[MULTI_GENE_TARGET]
    # One of its three genes is absent, but the target itself is testable.
    assert row["status"] == "pass"
    assert row["n_guides"] == N_GUIDES_PER_TARGET


def test_multi_gene_guide_has_one_row_per_guide_gene_pair(multi_gene_run):
    per_guide = pd.read_csv(
        multi_gene_run / "pysceptre_per_guide_output.tsv.gz", sep="\t"
    )
    n_guide_pairs = N_TARGETS * N_GUIDES_PER_TARGET + 2 * N_GUIDES_PER_TARGET
    assert len(per_guide) == n_guide_pairs
    assert not per_guide.duplicated(["guide_id", "gene_id"]).any()
    guide_rows = per_guide[per_guide["guide_id"].str.startswith(MULTI_GENE_TARGET)]
    for _guide_id, rows in guide_rows.groupby("guide_id"):
        by_gene = rows.set_index("gene_id")
        assert by_gene.loc[MULTI_GENE_OWN, "p_value"] < 1e-10
        assert by_gene.loc[MULTI_GENE_NULL, "p_value"] > 1e-3
        assert (
            by_gene.loc[MULTI_GENE_ABSENT, "test_status"]
            == "not_testable_gene_filtered"
        )
        assert pd.isna(by_gene.loc[MULTI_GENE_ABSENT, "p_value"])
    tested = per_guide.dropna(subset=["p_value"])
    np.testing.assert_allclose(tested["q_value"], _bh(tested["p_value"]))
    summary = pd.read_csv(
        multi_gene_run / "pysceptre_inference" / "inference_summary.tsv", sep="\t"
    ).iloc[0]
    assert summary["n_guide_pairs"] == n_guide_pairs
    assert summary["n_guides_tested"] == tested["guide_id"].nunique()
    assert 0 < summary["n_guides_tested"] < per_guide["guide_id"].nunique()


def test_multi_gene_outputs_agree_with_each_other(multi_gene_run):
    """discovery_results.tsv, the R-schema tables and uns local_analysis_* agree."""
    discovery = pd.read_csv(
        multi_gene_run / "pysceptre_inference" / "discovery_results.tsv", sep="\t"
    )
    per_element = pd.read_csv(
        multi_gene_run / "pysceptre_per_element_output.tsv.gz", sep="\t"
    )
    per_guide = pd.read_csv(
        multi_gene_run / "pysceptre_per_guide_output.tsv.gz", sep="\t"
    )
    mdata = mudata.read_h5mu(multi_gene_run / "inference_mudata.h5mu")
    local_element = pd.DataFrame(mdata.uns["local_analysis_per_element_results"])
    local_guide = pd.DataFrame(mdata.uns["local_analysis_per_guide_results"])

    assert len(per_element) == len(discovery) == len(local_element)
    np.testing.assert_allclose(
        per_element["p_value"].to_numpy(dtype=float),
        discovery["p_value"].to_numpy(dtype=float),
    )
    key = ["intended_target_name", "gene_id"]
    joined = per_element.merge(
        local_element[key + ["p_value", "q_value"]],
        on=key,
        suffixes=("", "_local"),
        validate="one_to_one",
    )
    assert len(joined) == len(per_element)
    np.testing.assert_allclose(joined["p_value"], joined["p_value_local"])
    np.testing.assert_allclose(joined["q_value"], joined["q_value_local"])

    joined_guide = per_guide.merge(
        local_guide[["guide_id", "gene_id", "p_value"]],
        on=["guide_id", "gene_id"],
        suffixes=("", "_local"),
        validate="one_to_one",
    )
    assert len(joined_guide) == len(per_guide) == len(local_guide)
    np.testing.assert_allclose(joined_guide["p_value"], joined_guide["p_value_local"])


def test_duplicate_guide_gene_rows_in_pairs_to_test_are_tested_once(tmp_path):
    """A (guide, gene) pair listed twice (e.g. under two pair_type labels) is one test."""
    mdata = _tiny_high_moi_mudata()
    pairs = pd.DataFrame(mdata.uns["pairs_to_test"])
    mdata.uns["pairs_to_test"] = pd.concat(
        [pairs, pairs.assign(pair_type="positive_control")], ignore_index=True
    )
    import os

    mudata_path, mode_path = _write_tiny_run_inputs(tmp_path, mdata)
    cwd = pathlib.Path.cwd()
    os.chdir(tmp_path)
    try:
        rc = ip.main(
            [
                str(mudata_path),
                "--mode-json",
                str(mode_path),
                "--outdir",
                "pysceptre_inference",
                "--min-cells-per-target",
                "3",
                "--n-nonzero-trt",
                "1",
                "--n-nonzero-cntrl",
                "1",
                "--calibration-group-size",
                "2",
                "--calibration-groups-per-gene",
                "1",
            ]
        )
    finally:
        os.chdir(cwd)
    assert rc == 0
    per_guide = pd.read_csv(tmp_path / "pysceptre_per_guide_output.tsv.gz", sep="\t")
    assert len(per_guide) == 3
    assert not per_guide.duplicated(["guide_id", "gene_id"]).any()


# --- regression: on-target pairs (one gene per target) are unchanged. ---
#
# tests/fixtures/pysceptre_on_target_prefix/ holds the outputs the
# ``run_dir`` fixture produced before the multi-gene fix; the one-gene-per-target
# path must reproduce them exactly (up to floating-point noise across BLAS builds).


def _assert_matches_snapshot(actual: pd.DataFrame, name: str):
    expected = pd.read_csv(SNAPSHOT_DIR / name, sep="\t")
    actual = actual.reset_index(drop=True)
    assert list(actual.columns) == list(expected.columns), name
    pd.testing.assert_frame_equal(
        actual, expected, check_dtype=False, check_exact=False, rtol=1e-8, atol=0
    )


def test_on_target_outputs_match_the_pre_fix_snapshot(run_dir):
    outdir = run_dir / "pysceptre_inference"
    for name in (
        "discovery_results.tsv",
        "cells_per_target.tsv",
        "calibration_matched.tsv",
    ):
        _assert_matches_snapshot(pd.read_csv(outdir / name, sep="\t"), name)
    _assert_matches_snapshot(
        pd.read_csv(run_dir / "pysceptre_per_element_output.tsv.gz", sep="\t"),
        "r_schema_per_element.tsv",
    )
    _assert_matches_snapshot(
        pd.read_csv(run_dir / "pysceptre_per_guide_output.tsv.gz", sep="\t"),
        "r_schema_per_guide.tsv",
    )
    mdata = mudata.read_h5mu(run_dir / "inference_mudata.h5mu")
    for key in (
        "local_analysis_per_element_results",
        "local_analysis_per_guide_results",
    ):
        # Round-trip through TSV so dtypes match the snapshot's parsing.
        frame = pd.DataFrame(mdata.uns[key])
        roundtrip = run_dir / f"{key}.tsv"
        frame.to_csv(roundtrip, sep="\t", index=False)
        _assert_matches_snapshot(pd.read_csv(roundtrip, sep="\t"), f"{key}.tsv")


# --- cellwise totals come from gene.obs, whatever the design contains. ---


def _mudata_without_detected_genes_or_guide_umis_in_the_design():
    """The tiny screen as prepare_inference writes it with
    INFERENCE_COV_DETECTED_GENES=false and INFERENCE_COV_GUIDE_UMIS=false: the
    per-cell totals live on gene.obs only, not at the top level."""
    mdata = _tiny_high_moi_mudata()
    guide = mdata.mod["guide"]
    guide_x = np.asarray(guide.X.todense())
    zero_cells = np.flatnonzero(guide_x.sum(axis=1) == 0)
    guide_x[zero_cells, 0] += 1
    guide.X = sparse.csr_matrix(guide_x)
    gene = mdata.mod["gene"]
    for col in ("total_gene_umis", "num_expressed_genes"):
        gene.obs[col] = mdata.obs[col].to_numpy()
    mdata.obs = mdata.obs.drop(
        columns=["total_gene_umis", "num_expressed_genes", "total_guide_umis"]
    )
    gene.obs["batch"] = np.where(np.arange(mdata.n_obs) % 2 == 0, "b0", "b1")
    config = covariate_config_from_flags(
        mito="false",
        batch="true",
        ribo="false",
        detected_genes="false",
        guide_count="false",
        guide_umis="false",
        custom="none",
    )
    materialize_shared_covariates(mdata, config=config)
    return mdata


def test_obs_totals_cellwise_qc_reads_gene_obs_when_not_in_the_design(tmp_path):
    import os

    mdata = _mudata_without_detected_genes_or_guide_umis_in_the_design()
    mudata_path, mode_path = _write_tiny_run_inputs(tmp_path, mdata)
    reread = mudata.read_h5mu(mudata_path)
    # The situation that crashed: no top-level num_expressed_genes column.
    assert "num_expressed_genes" not in reread.obs.columns
    cwd = pathlib.Path.cwd()
    os.chdir(tmp_path)
    try:
        rc = ip.main(
            [
                str(mudata_path),
                "--mode-json",
                str(mode_path),
                "--outdir",
                "pysceptre_inference",
                "--min-cells-per-target",
                "3",
                "--n-nonzero-trt",
                "1",
                "--n-nonzero-cntrl",
                "1",
                "--per-guide",
                "false",
                "--calibration-group-size",
                "2",
                "--calibration-groups-per-gene",
                "1",
            ]
        )
    finally:
        os.chdir(cwd)
    assert rc == 0
    summary = pd.read_csv(
        tmp_path / "pysceptre_inference" / "inference_summary.tsv", sep="\t"
    )
    row = summary.iloc[0]
    assert "num_expressed_genes" not in row["design"]
    assert "total_guide_umis" not in row["design"]
    # Same cells kept as the hand-computed filter over gene.obs totals.
    from pysceptre_utils import cellwise_qc_mask

    gene_obs = reread.mod["gene"].obs
    expected = cellwise_qc_mask(
        gene_obs["total_gene_umis"].to_numpy(),
        gene_obs["num_expressed_genes"].to_numpy(),
    )
    assert row["n_cells_after_cellwise_qc"] == int(expected.sum())


def test_cellwise_totals_fall_back_to_top_level_obs():
    mdata = _tiny_high_moi_mudata()
    n_umis, n_nonzero = ip.cellwise_totals_from_obs(mdata)
    np.testing.assert_array_equal(n_umis, mdata.obs["total_gene_umis"].to_numpy())
    np.testing.assert_array_equal(
        n_nonzero, mdata.obs["num_expressed_genes"].to_numpy()
    )


def test_cellwise_totals_raise_naming_the_missing_column():
    mdata = _tiny_high_moi_mudata()
    mdata.obs = mdata.obs.drop(columns=["num_expressed_genes"])
    with pytest.raises(ValueError, match="num_expressed_genes"):
        ip.cellwise_totals_from_obs(mdata)


def test_rank_deficient_design_after_cellwise_qc_names_the_column():
    design = np.column_stack([np.ones(6), [0, 0, 0, 0, 1, 1], np.arange(6.0)])
    keep = np.array([True, True, True, True, False, False])
    with pytest.raises(ValueError, match="batch_b1"):
        ip.check_design_rank_after_qc(design, ["intercept", "batch_b1", "x"], keep)


def test_module_publishes_the_r_schema_result_tables():
    module = _read("modules/local/inference_pysceptre/main.nf")
    publish = next(line for line in module.splitlines() if "publishDir" in line)
    for name in (
        "pysceptre_inference",
        "pysceptre_per_element_output.tsv.gz",
        "pysceptre_per_guide_output.tsv.gz",
    ):
        assert name in publish, name


def test_docs_list_every_result_table_column():
    docs = _read("docs/inference.md")
    section = docs.split("## pysceptre", 1)[1].split("\n## ", 1)[0]
    for name in (
        "pysceptre_per_element_output.tsv.gz",
        "pysceptre_per_guide_output.tsv.gz",
        "discovery_results.tsv",
        "cells_per_target.tsv",
    ):
        assert name in section, name
    columns = set(
        ip.ELEMENT_R_COLUMNS
        + ip.ELEMENT_EXTRA_COLUMNS
        + ip.GUIDE_R_COLUMNS
        + ip.DISCOVERY_COLUMNS
    )
    missing = sorted(c for c in columns if f"`{c}`" not in section)
    assert not missing, missing
