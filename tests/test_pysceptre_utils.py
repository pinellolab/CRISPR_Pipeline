"""Tests for bin/pysceptre_utils.py, the shared pysceptre statistics helpers.

Covers the pieces ported from an internal reference analysis that
have no reference-test counterpart in this pipeline: parallel vs serial
mixture assignment, the hand-built design matrix (dummy coding, dropped
constant columns, rank-deficiency check), cell-wise QC quantiles,
Benjamini-Hochberg adjustment with NaNs, and the matched calibration pairing.

Run with PYTHONPATH=bin and the pysceptre_060 interpreter (pytest.importorskip
guards the whole file when pysceptre is unavailable).
"""

import pathlib
import sys

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

pytest.importorskip("pysceptre")

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
BIN_DIR = REPO_ROOT / "bin"
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))

from pysceptre_utils import (
    add_bh_columns,
    assign_grnas_mixture_parallel,
    build_covariate_frame,
    build_design_matrix,
    build_matched_calibration_pairs,
    calibration_summary,
    cellwise_qc_mask,
    check_integer_counts,
    subset_cell_sets,
)


def _simulate_grna_matrix(n_guides, n_cells, cells_per_guide, seed=0):
    """(n_guides, n_cells) integer counts: each guide has a planted "on" group."""
    rng = np.random.default_rng(seed)
    dense = np.zeros((n_guides, n_cells), dtype=np.int64)
    for g in range(n_guides):
        on_cells = rng.choice(n_cells, size=cells_per_guide, replace=False)
        dense[g, on_cells] = rng.poisson(50, size=cells_per_guide)
        background = rng.poisson(1, size=n_cells)
        background[on_cells] = 0
        dense[g] += background
    return sparse.csr_matrix(dense)


# ---------------------------------------------------------------------------
# check_integer_counts
# ---------------------------------------------------------------------------


def test_check_integer_counts_accepts_integers():
    matrix = sparse.csr_matrix(np.array([[0, 1], [2, 0]], dtype=np.int64))
    check_integer_counts(matrix, "grna")  # no raise


def test_check_integer_counts_rejects_floats():
    matrix = sparse.csr_matrix(np.array([[0.0, 1.5], [2.0, 0.0]]))
    with pytest.raises(ValueError, match="not raw integer counts"):
        check_integer_counts(matrix, "grna")


def test_check_integer_counts_rejects_negative():
    matrix = np.array([[0, -1], [2, 0]], dtype=np.int64)
    with pytest.raises(ValueError):
        check_integer_counts(matrix, "grna")


# ---------------------------------------------------------------------------
# assign_grnas_mixture_parallel
# ---------------------------------------------------------------------------


def test_mixture_parallel_equals_serial():
    n_guides, n_cells = 200, 300
    grna_matrix = _simulate_grna_matrix(n_guides, n_cells, cells_per_guide=30, seed=1)
    grna_ids = [f"g{i}" for i in range(n_guides)]
    covariate_matrix = np.ones((n_cells, 1))

    serial = assign_grnas_mixture_parallel(
        grna_matrix, grna_ids, covariate_matrix, n_jobs=1
    )
    # 3 CPUs available on the interactive node; keep n_jobs <= 3.
    parallel = assign_grnas_mixture_parallel(
        grna_matrix, grna_ids, covariate_matrix, n_jobs=3
    )

    assert parallel.grna_ids == serial.grna_ids
    assert (parallel.assigned.toarray() == serial.assigned.toarray()).all()
    np.testing.assert_allclose(parallel.posterior.toarray(), serial.posterior.toarray())
    np.testing.assert_allclose(
        parallel.posterior_zero, serial.posterior_zero, equal_nan=True
    )


def test_mixture_parallel_falls_back_to_serial_for_few_guides():
    # n_grnas < 2 * n_jobs takes the serial path directly (no forking).
    n_guides, n_cells = 4, 50
    grna_matrix = _simulate_grna_matrix(n_guides, n_cells, cells_per_guide=10, seed=2)
    grna_ids = [f"g{i}" for i in range(n_guides)]
    covariate_matrix = np.ones((n_cells, 1))
    result = assign_grnas_mixture_parallel(
        grna_matrix, grna_ids, covariate_matrix, n_jobs=3
    )
    assert result.grna_ids == tuple(grna_ids)


# ---------------------------------------------------------------------------
# build_covariate_frame
# ---------------------------------------------------------------------------


def test_build_covariate_frame_columns_and_values():
    n_cells = 6
    rng = np.random.default_rng(3)
    response_n_umis = rng.integers(100, 200, size=n_cells).astype(np.float64)
    response_n_nonzero = rng.integers(10, 20, size=n_cells).astype(np.float64)
    grna_matrix = sparse.csr_matrix(rng.integers(0, 5, size=(3, n_cells)))
    extra = pd.DataFrame(
        {
            "measurement_set": ["a", "a", "b", "b", "c", "c"],
            "pct_ribo": rng.random(n_cells),
        }
    )

    frame = build_covariate_frame(
        response_n_umis,
        response_n_nonzero,
        grna_matrix,
        extra,
        categorical_cols=["measurement_set"],
    )

    assert list(frame.columns) == [
        "response_n_nonzero",
        "response_n_umis",
        "grna_n_nonzero",
        "grna_n_umis",
        "measurement_set",
        "pct_ribo",
    ]
    np.testing.assert_allclose(frame["response_n_umis"].to_numpy(), response_n_umis)
    np.testing.assert_allclose(
        frame["response_n_nonzero"].to_numpy(), response_n_nonzero
    )
    assert isinstance(frame["measurement_set"].dtype, pd.CategoricalDtype)


def test_build_covariate_frame_rejects_mismatched_lengths():
    grna_matrix = sparse.csr_matrix(np.ones((2, 5)))
    extra = pd.DataFrame({"x": range(5)})
    with pytest.raises(ValueError):
        build_covariate_frame(
            np.ones(4), np.ones(4), grna_matrix, extra, categorical_cols=[]
        )


# ---------------------------------------------------------------------------
# build_design_matrix
# ---------------------------------------------------------------------------


def _count_frame(n_cells, seed=0):
    rng = np.random.default_rng(seed)
    return pd.DataFrame(
        {
            "response_n_nonzero": rng.integers(1, 20, size=n_cells).astype(float),
            "response_n_umis": rng.integers(50, 500, size=n_cells).astype(float),
            "grna_n_nonzero": rng.integers(0, 3, size=n_cells).astype(float),
            "grna_n_umis": rng.integers(0, 50, size=n_cells).astype(float),
        }
    )


def test_design_log_cols_and_column_order():
    n_cells = 40
    frame = _count_frame(n_cells, seed=0)
    frame["measurement_set"] = ["a"] * 20 + ["b"] * 20
    # grna_n_nonzero contains zeros, so it must use log(x + 1).
    assert (frame["grna_n_nonzero"] == 0).any()

    X, names = build_design_matrix(frame, categorical_cols=["measurement_set"])

    assert names[0] == "intercept"
    np.testing.assert_allclose(X[:, 0], 1.0)
    log_names = [n for n in names if n.startswith("log_")]
    assert log_names == [
        "log_response_n_nonzero",
        "log_response_n_umis",
        "log_grna_n_nonzero",
        "log_grna_n_umis",
    ]
    i = names.index("log_response_n_nonzero")
    np.testing.assert_allclose(X[:, i], np.log(frame["response_n_nonzero"]))
    i_zero = names.index("log_grna_n_nonzero")
    np.testing.assert_allclose(X[:, i_zero], np.log(frame["grna_n_nonzero"] + 1))
    # First level ("a", sorted) is the reference: only one dummy column.
    assert names.count("measurement_set_b") == 1
    assert "measurement_set_a" not in names
    assert np.linalg.matrix_rank(X) == X.shape[1]


def test_design_forces_dummies_for_many_levels():
    n_cells = 260
    frame = _count_frame(n_cells, seed=1)
    levels = [f"batch_{i:02d}" for i in range(26)]
    frame["batch"] = np.repeat(levels, n_cells // len(levels))

    X, names = build_design_matrix(frame, categorical_cols=["batch"])

    dummy_names = [n for n in names if n.startswith("batch_")]
    # 26 levels -> 25 dummy columns (first sorted level is the reference).
    assert len(dummy_names) == 25
    assert "batch_batch_00" not in names  # reference level dropped
    assert np.linalg.matrix_rank(X) == X.shape[1]


def test_design_drops_constant_categorical():
    # A single measurement set: the "categorical" column has one level, so it
    # must be dropped (no dummies) instead of failing the rank check.
    n_cells = 30
    frame = _count_frame(n_cells, seed=2)
    frame["measurement_set"] = "only_one"

    X, names = build_design_matrix(frame, categorical_cols=["measurement_set"])

    assert not any(n.startswith("measurement_set") for n in names)
    assert np.linalg.matrix_rank(X) == X.shape[1]


def test_design_drops_constant_numeric_column():
    n_cells = 20
    frame = _count_frame(n_cells, seed=3)
    frame["response_n_nonzero"] = 5.0  # constant -> log column becomes constant too
    X, names = build_design_matrix(frame, categorical_cols=[])
    assert "log_response_n_nonzero" not in names
    assert np.linalg.matrix_rank(X) == X.shape[1]


def test_design_rank_deficient_raises():
    n_cells = 20
    frame = _count_frame(n_cells, seed=4)
    # Two non-log numeric columns with identical values: perfectly collinear
    # with each other, so dropping constant columns alone cannot fix the rank.
    rng = np.random.default_rng(5)
    values = rng.random(n_cells)
    frame["extra_a"] = values
    frame["extra_b"] = values
    with pytest.raises(ValueError, match="rank deficient"):
        build_design_matrix(frame, categorical_cols=[])


# ---------------------------------------------------------------------------
# cellwise_qc_mask
# ---------------------------------------------------------------------------


def test_cellwise_qc_quantiles():
    n_cells = 1000
    # Distinct values 1..1000: R type 7 / numpy "linear" quantiles at 1%/99%
    # fall at 10.99 and 990.01, so exactly the 10 lowest and 10 highest
    # distinct values (20 cells total) sit strictly outside the bounds.
    values = np.arange(1, n_cells + 1, dtype=np.float64)
    keep = cellwise_qc_mask(values, values)
    assert keep.sum() == n_cells - 20
    removed = np.flatnonzero(~keep)
    assert set(removed) == set(range(10)) | set(range(n_cells - 10, n_cells))


def test_cellwise_qc_mask_custom_ranges():
    values = np.arange(100, dtype=np.float64)
    keep = cellwise_qc_mask(
        values, values, n_umis_range=(0.1, 0.9), n_nonzero_range=(0.0, 1.0)
    )
    # n_nonzero_range covers everything; only n_umis_range removes cells.
    lo, hi = np.quantile(values, [0.1, 0.9])
    expected_removed = ((values < lo) | (values > hi)).sum()
    assert (~keep).sum() == expected_removed


# ---------------------------------------------------------------------------
# subset_cell_sets
# ---------------------------------------------------------------------------


def test_subset_cell_sets_remaps_and_drops():
    keep_mask = np.array([True, False, True, True, False, True])
    cell_sets = {
        "all_kept": np.array([0, 2, 3]),
        "mixed": np.array([1, 2, 4, 5]),
        "all_dropped": np.array([1, 4]),
    }
    out = subset_cell_sets(cell_sets, keep_mask)
    # original indices 0,2,3,5 survive and are remapped to 0,1,2,3 in order.
    np.testing.assert_array_equal(out["all_kept"], [0, 1, 2])
    np.testing.assert_array_equal(out["mixed"], [1, 3])
    np.testing.assert_array_equal(out["all_dropped"], [])


# ---------------------------------------------------------------------------
# add_bh_columns
# ---------------------------------------------------------------------------


def test_bh_ignores_nan():
    from scipy import stats as scipy_stats

    p = np.array([0.001, 0.02, np.nan, 0.5, np.nan, 0.8])
    results = pd.DataFrame(
        {"p_value": p, "fold_change": [2.0, 0.5, np.nan, 1.0, np.nan, 1.5]}
    )

    out = add_bh_columns(results, alpha=0.05)

    tested = ~np.isnan(p)
    expected_bh = np.full(len(p), np.nan)
    expected_bh[tested] = scipy_stats.false_discovery_control(p[tested], method="bh")
    np.testing.assert_allclose(
        out["p_value_bh"].to_numpy(), expected_bh, equal_nan=True
    )
    assert out["p_value_bh"].isna().sum() == 2
    assert not out.loc[~tested, "significant"].any()
    np.testing.assert_allclose(
        out["log_2_fold_change"].to_numpy(),
        np.log2(results["fold_change"].to_numpy()),
        equal_nan=True,
    )


def test_bh_treats_nonfinite_p_as_untested_without_raising():
    """A degenerate GLM fit can hand back +-inf; that must not crash BH.

    scipy's false_discovery_control raises on any non-[0, 1] entry, so a
    single inf from one bad fit would otherwise take down the whole
    inference run. +-inf is treated the same as a pre-existing NaN: excluded
    from the BH family, p_value_bh NaN, significant False.
    """
    p = np.array([0.001, 0.02, np.inf, 0.5, -np.inf, np.nan, 0.8])
    results = pd.DataFrame({"p_value": p})

    out = add_bh_columns(results, alpha=0.05)

    nonfinite = np.array([False, False, True, False, True, False, False])
    assert out["p_value_bh"].isna().sum() == 3  # the two +-inf rows, plus the NaN
    assert out.loc[nonfinite, "p_value_bh"].isna().all()
    assert not out.loc[nonfinite, "significant"].any()
    assert out.attrs["n_nonfinite_p"] == 2
    assert out.attrs["n_clipped_p"] == 0


def test_bh_clips_out_of_range_finite_p_to_the_same_result_as_pre_clipped():
    """A finite p just outside [0, 1] (parametric-fit overshoot) is clipped, not dropped.

    Clipping changes no significance call (a p above 1 or below 0 is
    non-significant either way) and must give the identical adjusted p-value
    as passing in the already-clipped value.
    """
    raw = np.array([0.01, 0.3, -1e-12, 1 + 1e-12, 0.6, 0.9])
    clipped = np.clip(raw, 0.0, 1.0)

    out_raw = add_bh_columns(pd.DataFrame({"p_value": raw}), alpha=0.05)
    out_clipped = add_bh_columns(pd.DataFrame({"p_value": clipped}), alpha=0.05)

    np.testing.assert_allclose(
        out_raw["p_value_bh"].to_numpy(), out_clipped["p_value_bh"].to_numpy()
    )
    assert out_raw.attrs["n_clipped_p"] == 2
    assert out_raw.attrs["n_nonfinite_p"] == 0
    # Clipping must not change any significance call relative to the already-valid rows.
    assert out_raw["significant"].tolist() == out_clipped["significant"].tolist()


def test_bh_mixed_nonfinite_and_out_of_range_p_does_not_raise():
    p = np.array([np.inf, -np.inf, -1e-12, 1 + 1e-12, np.nan, 0.01, 0.5, 0.9])
    results = pd.DataFrame({"p_value": p})

    out = add_bh_columns(results, alpha=0.05)

    assert np.isfinite(out["p_value_bh"].dropna().to_numpy()).all()
    assert out.attrs["n_nonfinite_p"] == 2
    assert out.attrs["n_clipped_p"] == 2
    # The +-inf and NaN rows are all untested: never significant.
    untested = np.array([True, True, False, False, True, False, False, False])
    assert not out.loc[untested, "significant"].any()


# ---------------------------------------------------------------------------
# build_matched_calibration_pairs
# ---------------------------------------------------------------------------


def _ntc_grna_cells(n_guides, cells_per_guide, n_cells=10_000, seed=0):
    rng = np.random.default_rng(seed)
    return {
        f"non-targeting_{i:05d}": np.sort(
            rng.choice(n_cells, size=cells_per_guide, replace=False)
        )
        for i in range(n_guides)
    }


def test_matched_pairs_disjoint_groups_and_min_cells():
    ntc_cells = _ntc_grna_cells(n_guides=60, cells_per_guide=40)
    responses = [f"ENSG{i:011d}" for i in range(25)]
    pairs = build_matched_calibration_pairs(
        responses,
        ntc_cells,
        group_size=6,
        n_groups_per_gene=3,
        min_cells=50,
        seed=0,
    )

    assert list(pairs.columns) == ["response_id", "grna_target"]
    assert set(pairs["response_id"]) == set(responses)
    assert pairs.attrs["n_groups_shortfall"] == 0

    for _, gene_pairs in pairs.groupby("response_id"):
        groups = [name.split("&") for name in gene_pairs["grna_target"]]
        assert len(groups) == 3
        for members in groups:
            assert len(members) == 6
            assert len(set(members)) == 6
            union_cells = np.unique(np.concatenate([ntc_cells[g] for g in members]))
            assert union_cells.size >= 50
        # Groups of one gene share no guide.
        flat = [g for members in groups for g in members]
        assert len(flat) == len(set(flat))

    # No group of guides confined to 2 cells each can ever reach 50 cells:
    # every gene must show up as a shortfall instead of crashing.
    sparse_cells = _ntc_grna_cells(n_guides=30, cells_per_guide=2, seed=1)
    short = build_matched_calibration_pairs(
        responses[:5],
        sparse_cells,
        group_size=6,
        n_groups_per_gene=3,
        min_cells=50,
        seed=0,
    )
    assert len(short) == 0
    assert short.attrs["n_groups_shortfall"] == 3 * 5


# ---------------------------------------------------------------------------
# calibration_summary
# ---------------------------------------------------------------------------


def test_calibration_summary_uniform_is_well_calibrated():
    p = np.random.default_rng(0).uniform(size=20_000)
    summary = calibration_summary(p, alpha=0.05)
    assert summary["n"] == 20_000
    assert 0.9 <= summary["lambda_gc"] <= 1.1
    assert summary["frac_p_lt_0.05"] == pytest.approx(0.05, abs=0.01)
    assert summary["n_bh_rejections"] <= 5


def test_calibration_summary_drops_nan_and_validates_range():
    p = np.array([0.1, 0.2, np.nan, 0.3])
    summary = calibration_summary(p, alpha=0.05)
    assert summary["n"] == 3
    with pytest.raises(ValueError):
        calibration_summary(np.array([0.1, 1.5]), alpha=0.05)


def test_calibration_summary_empty():
    summary = calibration_summary(np.array([np.nan, np.nan]), alpha=0.05)
    assert summary["n"] == 0
    assert np.isnan(summary["frac_p_lt_0.05"])
    assert summary["n_bh_rejections"] == 0
    assert np.isnan(summary["lambda_gc"])
