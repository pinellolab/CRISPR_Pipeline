"""bin/sweep_inference_covariates.py: NTC-calibration-only covariate selection.

The recommendation rule is pure pandas logic, tested on hand-made summary
frames first (including the "nothing qualifies" case) without touching
pysceptre at all. The integration tests reuse the inference synthetic fixture
(``test_inference_pysceptre._simulate_mudata``), adding the mitochondrial,
ribosomal and ``cov_*`` columns the five shipped designs reference, and run
the real sweep end to end: one ``inference_pysceptre.py --calibration-only``
call per design, never discovery.
"""

from __future__ import annotations

import json
import pathlib
import sys

import numpy as np
import pandas as pd
import pytest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
BIN_DIR = REPO_ROOT / "bin"
TESTS_DIR = REPO_ROOT / "tests"
for path in (BIN_DIR, TESTS_DIR):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

anndata = pytest.importorskip("anndata")
mudata = pytest.importorskip("mudata")
pytest.importorskip("pysceptre")

import sweep_inference_covariates as sic
import test_inference_pysceptre as tip
from scipy import sparse

DESIGNS_PATH = REPO_ROOT / "assets" / "covariate_sweep_designs.tsv"
EXPECTED_DESIGN_NAMES = [
    "counts_only",
    "pipeline_default_no_custom",
    "default_plus_mito",
    "default_plus_ribo",
    "counts_sub_rep",
]


def _make_summary(rows) -> pd.DataFrame:
    return pd.DataFrame(rows)


# --- recommendation rule: pure logic, no pysceptre/mudata needed to reason about it. ---


def test_recommend_design_picks_fewest_columns_among_qualifying():
    summary = _make_summary(
        [
            {
                "design": "a",
                "n_design_columns": 4,
                "lambda_gc": 1.02,
                "frac_p_lt_0.05": 0.05,
                "n_bh_rejections": 0,
            },
            {
                "design": "b",
                "n_design_columns": 2,
                "lambda_gc": 1.03,
                "frac_p_lt_0.05": 0.04,
                "n_bh_rejections": 0,
            },
            {
                "design": "c",
                "n_design_columns": 1,
                "lambda_gc": 1.5,
                "frac_p_lt_0.05": 0.2,
                "n_bh_rejections": 3,
            },
        ]
    )
    assert sic.recommend_design(summary) == "b"


def test_recommend_design_breaks_ties_by_lambda_gc_closeness():
    summary = _make_summary(
        [
            {
                "design": "a",
                "n_design_columns": 2,
                "lambda_gc": 1.08,
                "frac_p_lt_0.05": 0.05,
                "n_bh_rejections": 0,
            },
            {
                "design": "b",
                "n_design_columns": 2,
                "lambda_gc": 0.97,
                "frac_p_lt_0.05": 0.05,
                "n_bh_rejections": 0,
            },
        ]
    )
    assert sic.recommend_design(summary) == "b"


def test_recommend_design_returns_none_when_nothing_qualifies():
    summary = _make_summary(
        [
            {
                "design": "a",
                "n_design_columns": 2,
                "lambda_gc": 1.5,
                "frac_p_lt_0.05": 0.3,
                "n_bh_rejections": 5,
            },
            {
                "design": "b",
                "n_design_columns": 3,
                "lambda_gc": 1.2,
                "frac_p_lt_0.05": 0.1,
                "n_bh_rejections": 1,
            },
        ]
    )
    assert sic.recommend_design(summary) is None


def test_recommend_design_rejects_a_design_just_outside_each_bound():
    # One bound violated at a time: n_bh_rejections, lambda_gc, frac_p_lt_0.05.
    summary = _make_summary(
        [
            {
                "design": "bh",
                "n_design_columns": 1,
                "lambda_gc": 1.0,
                "frac_p_lt_0.05": 0.01,
                "n_bh_rejections": 1,
            },
            {
                "design": "lambda",
                "n_design_columns": 1,
                "lambda_gc": 1.2,
                "frac_p_lt_0.05": 0.01,
                "n_bh_rejections": 0,
            },
            {
                "design": "frac",
                "n_design_columns": 1,
                "lambda_gc": 1.0,
                "frac_p_lt_0.05": 0.2,
                "n_bh_rejections": 0,
            },
        ]
    )
    assert sic.recommend_design(summary) is None


# --- designs asset: exact rows, and the config/line conversion round-trips. ---


def test_designs_asset_has_exactly_five_rows_with_required_columns():
    designs = pd.read_csv(DESIGNS_PATH, sep="\t", dtype=str)
    assert list(designs.columns) == sic.REQUIRED_DESIGN_COLUMNS
    assert list(designs["design"]) == EXPECTED_DESIGN_NAMES
    assert len(designs) == 5


def test_covariate_config_from_design_row_matches_prepare_inference_conversion():
    designs = pd.read_csv(DESIGNS_PATH, sep="\t", dtype=str)
    row = designs.loc[designs["design"] == "default_plus_mito"].iloc[0]
    config = sic.covariate_config_from_design_row(row)
    assert config == {
        "mito": True,
        "batch": True,
        "ribo": False,
        "detected_genes": True,
        "guide_count": False,
        "guide_umis": True,
        "custom": "none",
    }


def test_counts_sub_rep_config_uses_custom_columns():
    designs = pd.read_csv(DESIGNS_PATH, sep="\t", dtype=str)
    row = designs.loc[designs["design"] == "counts_sub_rep"].iloc[0]
    config = sic.covariate_config_from_design_row(row)
    assert config["batch"] is False
    assert config["guide_umis"] is True
    assert config["custom"] == "cov_sub,cov_rep"


def test_recommended_config_lines_round_trip_to_design_row():
    designs = pd.read_csv(DESIGNS_PATH, sep="\t", dtype=str)
    row = designs.loc[designs["design"] == "default_plus_mito"].iloc[0]
    lines = sic.recommended_config_lines(row)
    assert lines == [
        "INFERENCE_COV_MITOCHONDRIAL = true",
        "INFERENCE_COV_BATCH = true",
        "INFERENCE_COV_RIBOSOMAL = false",
        "INFERENCE_COV_DETECTED_GENES = true",
        "INFERENCE_COV_GUIDE_COUNT = false",
        "INFERENCE_COV_GUIDE_UMIS = true",
        "INFERENCE_COV_CUSTOM = 'none'",
    ]


# --- QQ figure: every figure text is at least 14 pt. ---


def test_qq_panel_fonts_meet_the_minimum(tmp_path):
    from plot_style import assert_min_fontsize

    rng = np.random.default_rng(0)
    matched_by_design = {
        "design_a": pd.DataFrame({"p_value": rng.uniform(0, 1, size=50)}),
        "design_b": pd.DataFrame({"p_value": rng.uniform(0, 1, size=50)}),
    }
    summary = pd.DataFrame(
        {"design": ["design_a", "design_b"], "lambda_gc": [1.0, 1.1]}
    )
    fig, path = sic.plot_covariate_sweep_qq(
        matched_by_design, summary, tmp_path, save=True
    )
    assert_min_fontsize(fig, 14)
    assert path is not None
    assert (tmp_path / "covariate_sweep_qq.png").exists()
    assert (tmp_path / "covariate_sweep_qq.pdf").exists()


# --- tiny end-to-end sweep (2 designs). ---


def _ensure_positive_guide_umis(mdata):
    """Top up any cell with zero raw guide UMIs so materialize_shared_covariates'
    ``validate_positive`` does not reject it.

    ``test_inference_pysceptre._tiny_high_moi_mudata`` is built for
    ``inference_pysceptre.main()``, which tolerates a zero-UMI cell via
    ``pysceptre_utils.build_design_matrix``'s log1p fallback. Going through
    ``materialize_shared_covariates`` (what a real sweep design does) is
    stricter, matching the production invariant that ``QC_require_assigned_guide``
    already guarantees nonzero guide UMIs for every surviving cell.
    """
    guide = mdata.mod["guide"]
    guide_x = (
        np.asarray(guide.X.todense())
        if sparse.issparse(guide.X)
        else np.asarray(guide.X)
    )
    zero_cells = np.flatnonzero(guide_x.sum(axis=1) == 0)
    guide_x[zero_cells, 0] += 1
    guide.X = sparse.csr_matrix(guide_x)
    return mdata


def _pairs_csv_from_mdata(mdata, path):
    pairs = pd.DataFrame(mdata.uns["pairs_to_test"]).rename(
        columns={"gene_id": "gene_name"}
    )
    pairs[["guide_id", "gene_name", "intended_target_name", "pair_type"]].to_csv(
        path, index=False
    )


@pytest.fixture(scope="module")
def tiny_sweep_dir(tmp_path_factory):
    tmp_path = tmp_path_factory.mktemp("tiny_covariate_sweep")
    mdata = _ensure_positive_guide_umis(tip._tiny_high_moi_mudata())
    mudata_path = tmp_path / "mudata_inference_input.h5mu"
    mdata.write(mudata_path)

    pairs_path = tmp_path / "pairs_to_test.csv"
    _pairs_csv_from_mdata(mdata, pairs_path)

    mode_path = tmp_path / "inference_mode.json"
    mode_path.write_text(
        json.dumps({"analysis_moi": "high", "sceptre_control_group": "complement"})
    )

    designs_path = tmp_path / "designs.tsv"
    full_designs = pd.read_csv(DESIGNS_PATH, sep="\t", dtype=str)
    tiny_designs = full_designs[
        full_designs["design"].isin(["counts_only", "pipeline_default_no_custom"])
    ]
    tiny_designs.to_csv(designs_path, sep="\t", index=False)

    outdir = tmp_path / "sweep"
    rc = sic.main(
        [
            str(mudata_path),
            "--pairs",
            str(pairs_path),
            "--designs",
            str(designs_path),
            "--mode-json",
            str(mode_path),
            "--outdir",
            str(outdir),
            "--n-jobs",
            "1",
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
            # The tiny fixture has only 2 genes, so num_expressed_genes is
            # constant (materialize_shared_covariates drops it); compute
            # cellwise QC from the tested-gene response matrix instead of
            # requiring it in obs.
            "--cellwise-source",
            "response_matrix",
        ]
    )
    assert rc == 0
    return outdir


def test_tiny_sweep_writes_one_summary_row_per_design(tiny_sweep_dir):
    summary = pd.read_csv(tiny_sweep_dir / "covariate_sweep_summary.tsv", sep="\t")
    assert set(summary["design"]) == {"counts_only", "pipeline_default_no_custom"}
    assert len(summary) == 2
    for col in (
        "design",
        "description",
        "n_design_columns",
        "n_calibration_pairs",
        "lambda_gc",
        "frac_p_lt_0.05",
        "n_bh_rejections",
        "ks_statistic",
        "ks_p_value",
        "recommended",
    ):
        assert col in summary.columns


def test_tiny_sweep_design_dirs_have_calibration_outputs_only(tiny_sweep_dir):
    for design in ("counts_only", "pipeline_default_no_custom"):
        design_dir = tiny_sweep_dir / design
        assert (design_dir / "calibration_matched.tsv").exists()
        assert (design_dir / "calibration_summary.tsv").exists()
        assert (design_dir / "inference_summary.tsv").exists()
        assert not (design_dir / "discovery_results.tsv").exists()
        assert not (design_dir / "cells_per_target.tsv").exists()


def test_tiny_sweep_recommended_config_round_trips(tiny_sweep_dir):
    designs = pd.read_csv(DESIGNS_PATH, sep="\t", dtype=str)
    summary = pd.read_csv(tiny_sweep_dir / "covariate_sweep_summary.tsv", sep="\t")
    text = (tiny_sweep_dir / "recommended_config.txt").read_text()
    recommended_rows = summary.loc[summary["recommended"]]
    if recommended_rows.empty:
        assert "No swept design satisfied" in text
        return
    design_name = recommended_rows.iloc[0]["design"]
    row = designs.loc[designs["design"] == design_name].iloc[0]
    for line in sic.recommended_config_lines(row):
        assert line in text


# --- full five-design sweep on the inference synthetic fixture. ---


def _covariate_sweep_mudata():
    """The inference test fixture, plus the columns the five shipped designs reference."""
    mdata = tip._simulate_mudata()
    rng = np.random.default_rng(99)
    n_cells = mdata.n_obs
    gene_obs = mdata.mod["gene"].obs
    gene_obs["percent_mito"] = rng.uniform(1.0, 8.0, size=n_cells)
    gene_obs["percent_ribo"] = rng.uniform(5.0, 20.0, size=n_cells)
    gene_obs["cov_sub"] = np.where(rng.random(n_cells) < 0.5, "subA", "subB")
    gene_obs["cov_rep"] = np.where(np.arange(n_cells) % 2 == 0, "rep1", "rep2")
    return mdata


@pytest.fixture(scope="module")
def sweep_dir(tmp_path_factory):
    tmp_path = tmp_path_factory.mktemp("covariate_sweep")
    mdata = _covariate_sweep_mudata()
    mudata_path = tmp_path / "mudata_inference_input.h5mu"
    mdata.write(mudata_path)

    pairs_path = tmp_path / "pairs_to_test.csv"
    _pairs_csv_from_mdata(mdata, pairs_path)

    mode_path = tmp_path / "inference_mode.json"
    mode_path.write_text(
        json.dumps({"analysis_moi": "high", "sceptre_control_group": "complement"})
    )

    outdir = tmp_path / "covariate_sweep"
    rc = sic.main(
        [
            str(mudata_path),
            "--pairs",
            str(pairs_path),
            "--designs",
            str(DESIGNS_PATH),
            "--mode-json",
            str(mode_path),
            "--outdir",
            str(outdir),
            "--n-jobs",
            "3",
        ]
    )
    assert rc == 0
    return outdir


def test_full_sweep_writes_one_row_per_shipped_design(sweep_dir):
    summary = pd.read_csv(sweep_dir / "covariate_sweep_summary.tsv", sep="\t")
    assert set(summary["design"]) == set(EXPECTED_DESIGN_NAMES)
    assert len(summary) == 5
    assert (summary["n_calibration_pairs"] > 0).all()


def test_full_sweep_qq_figure_and_recommended_config_are_written(sweep_dir):
    assert (sweep_dir / "covariate_sweep_qq.png").exists()
    assert (sweep_dir / "covariate_sweep_qq.pdf").exists()
    assert (sweep_dir / "covariate_sweep_qq_data.tsv").exists()
    assert (sweep_dir / "recommended_config.txt").exists()


# --- a failing design is recorded, not fatal. ---


def test_recommend_design_ignores_failed_designs():
    summary = _make_summary(
        [
            {
                "design": "broken",
                "status": "failed",
                "n_design_columns": 1,
                "lambda_gc": 1.0,
                "frac_p_lt_0.05": 0.05,
                "n_bh_rejections": 0,
            },
            {
                "design": "ok",
                "status": "ok",
                "n_design_columns": 3,
                "lambda_gc": 1.02,
                "frac_p_lt_0.05": 0.05,
                "n_bh_rejections": 0,
            },
        ]
    )
    assert sic.recommend_design(summary) == "ok"


@pytest.fixture(scope="module")
def sweep_with_failing_design(tmp_path_factory):
    """counts_sub_rep needs cov_sub/cov_rep, which the tiny fixture lacks; it
    runs after a design that succeeds."""
    tmp_path = tmp_path_factory.mktemp("covariate_sweep_failing_design")
    mdata = _ensure_positive_guide_umis(tip._tiny_high_moi_mudata())
    mudata_path = tmp_path / "mudata_inference_input.h5mu"
    mdata.write(mudata_path)
    pairs_path = tmp_path / "pairs_to_test.csv"
    _pairs_csv_from_mdata(mdata, pairs_path)
    mode_path = tmp_path / "inference_mode.json"
    mode_path.write_text(
        json.dumps({"analysis_moi": "high", "sceptre_control_group": "complement"})
    )
    designs = pd.read_csv(DESIGNS_PATH, sep="\t", dtype=str)
    designs = designs[designs["design"].isin(["counts_only", "counts_sub_rep"])]
    designs_path = tmp_path / "designs.tsv"
    designs.to_csv(designs_path, sep="\t", index=False)
    outdir = tmp_path / "sweep"
    rc = sic.main(
        [
            str(mudata_path),
            "--pairs",
            str(pairs_path),
            "--designs",
            str(designs_path),
            "--mode-json",
            str(mode_path),
            "--outdir",
            str(outdir),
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
            "--cellwise-source",
            "response_matrix",
        ]
    )
    assert rc == 0
    return outdir


def test_failing_design_is_recorded_and_earlier_work_kept(sweep_with_failing_design):
    summary = pd.read_csv(
        sweep_with_failing_design / "covariate_sweep_summary.tsv",
        sep="\t",
        keep_default_na=False,
    ).set_index("design")
    assert summary.loc["counts_only", "status"] == "ok"
    assert summary.loc["counts_only", "error"] == ""
    assert summary.loc["counts_sub_rep", "status"] == "failed"
    assert "cov_sub" in summary.loc["counts_sub_rep", "error"]
    assert summary.loc["counts_sub_rep", "recommended"] in (False, "False")
    assert (sweep_with_failing_design / "recommended_config.txt").exists()
    assert (sweep_with_failing_design / "covariate_sweep_qq_data.tsv").exists()
    assert (
        "counts_sub_rep"
        not in (sweep_with_failing_design / "recommended_config.txt")
        .read_text()
        .splitlines()[0]
    )
