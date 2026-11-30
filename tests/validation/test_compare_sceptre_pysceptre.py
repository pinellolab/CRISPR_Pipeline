"""Unit tests for the parity-check script's own metric helpers.

Only the pure functions (Cohen's kappa from sparse matrices, the -log10(p)
transform, and seeded subsampling) are covered here. The end-to-end CLI is
exercised interactively against real R SCEPTRE reference data instead (see
tests/validation/README.md); it is not something a fixture can stand in for.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

sklearn_metrics = pytest.importorskip("sklearn.metrics")
mudata = pytest.importorskip("mudata")
anndata = pytest.importorskip("anndata")

MODULE_PATH = Path(__file__).resolve().parent / "compare_sceptre_pysceptre.py"
SPEC = importlib.util.spec_from_file_location("compare_sceptre_pysceptre", MODULE_PATH)
compare = importlib.util.module_from_spec(SPEC)
sys.modules.setdefault(SPEC.name, compare)
SPEC.loader.exec_module(compare)

sparse = pytest.importorskip("scipy.sparse")
plot_style = pytest.importorskip("plot_style")


def test_kappa_from_sparse_matches_sklearn_on_random_binary_matrices():
    rng = np.random.default_rng(0)
    ours_dense = (rng.random((50, 20)) < 0.1).astype(int)
    ref_dense = ours_dense.copy()
    flip = rng.random((50, 20)) < 0.05
    ref_dense[flip] = 1 - ref_dense[flip]

    result = compare.kappa_from_sparse(
        sparse.csr_matrix(ours_dense), sparse.csr_matrix(ref_dense)
    )
    expected_kappa = sklearn_metrics.cohen_kappa_score(
        ours_dense.ravel(), ref_dense.ravel()
    )
    expected_po = float((ours_dense.ravel() == ref_dense.ravel()).mean())

    assert result["kappa"] == pytest.approx(expected_kappa)
    assert result["pct_agreement"] == pytest.approx(expected_po)
    assert result["n_assigned_ours"] == int(ours_dense.sum())
    assert result["n_assigned_ref"] == int(ref_dense.sum())


def test_kappa_from_sparse_perfect_agreement_is_one():
    dense = np.zeros((10, 10), dtype=int)
    dense[0, 0] = 1
    dense[5, 5] = 1
    result = compare.kappa_from_sparse(
        sparse.csr_matrix(dense), sparse.csr_matrix(dense)
    )
    assert result["kappa"] == pytest.approx(1.0)
    assert result["pct_agreement"] == pytest.approx(1.0)


def test_kappa_from_sparse_handles_threshold_at_one_not_exact_equality():
    """Assignment layers can carry counts, not just 0/1; any nonzero counts as assigned."""
    ours = sparse.csr_matrix(np.array([[0, 2, 0], [3, 0, 0]]))
    ref = sparse.csr_matrix(np.array([[0, 1, 0], [1, 0, 0]]))
    result = compare.kappa_from_sparse(ours, ref)
    assert result["kappa"] == pytest.approx(1.0)


def test_neglog10_floors_zero_p_values_instead_of_producing_inf():
    p = np.array([0.0, 1e-300, 0.5, 1.0])
    transformed = compare._neglog10(p)
    assert np.isfinite(transformed).all()
    assert transformed[0] == pytest.approx(-np.log10(compare.P_FLOOR))
    assert transformed[-1] == pytest.approx(0.0)


def test_subsample_indices_is_sorted_unique_and_seeded_reproducibly():
    first = compare.subsample_indices(1000, 50, seed=7)
    second = compare.subsample_indices(1000, 50, seed=7)
    assert first is not None
    assert first.size == 50
    assert np.array_equal(first, np.sort(first))
    assert len(set(first.tolist())) == 50
    assert np.array_equal(first, second)


def test_subsample_indices_returns_none_when_not_subsampling():
    assert compare.subsample_indices(1000, None, seed=0) is None
    assert compare.subsample_indices(1000, 5000, seed=0) is None


def test_build_sceptre_auto_obs_matches_hand_computed_totals():
    """sceptre's auto formula conditions on totals over the inference input's own genes.

    Regression test for the parity-gap root cause:
    the pipeline-schema adapter used whole-transcriptome totals from
    gene.obs, computed before any gene-panel restriction, while R's auto
    formula sums only the genes actually in this inference input. Checked
    against hand-computed sums/nonzero-counts on a tiny matrix with
    deliberately varied row totals, not against any pipeline helper.
    """
    gene_counts = np.array(
        [
            [0, 2, 3, 0],
            [1, 0, 0, 4],
            [5, 5, 0, 0],
        ],
        dtype=np.float32,
    )
    cell_ids = ["cell0", "cell1", "cell2"]
    gene_ids = ["g0", "g1", "g2", "g3"]
    gene = anndata.AnnData(
        X=sparse.csr_matrix(gene_counts),
        obs=pd.DataFrame(index=cell_ids),
        var=pd.DataFrame(index=gene_ids),
    )
    guide = anndata.AnnData(
        X=sparse.csr_matrix(np.zeros((3, 2))),
        obs=pd.DataFrame(index=cell_ids),
        var=pd.DataFrame(index=["gd0", "gd1"]),
    )
    mdata = mudata.MuData({"gene": gene, "guide": guide})

    written = compare.build_sceptre_auto_obs(mdata)

    assert written == ["total_gene_umis", "num_expressed_genes"]
    assert list(mdata.obs.columns) == written
    expected_umis = gene_counts.sum(axis=1)
    expected_nonzero = (gene_counts > 0).sum(axis=1)
    np.testing.assert_allclose(mdata.obs["total_gene_umis"].to_numpy(), expected_umis)
    np.testing.assert_allclose(
        mdata.obs["num_expressed_genes"].to_numpy(), expected_nonzero
    )
    # No batch, no gRNA covariate: exactly the two sceptre-auto terms, nothing else.
    assert "batch" not in mdata.obs.columns
    assert "total_guide_umis" not in mdata.obs.columns


def test_assignment_check_passes_at_or_above_threshold():
    name, value, threshold, passed = compare.assignment_check(
        "SET1", {"kappa": compare.KAPPA_THRESHOLD}
    )
    assert passed is True
    assert value == compare.KAPPA_THRESHOLD
    assert threshold == compare.KAPPA_THRESHOLD
    assert "SET1" in name


def test_assignment_check_fails_just_below_threshold():
    _, _, _, passed = compare.assignment_check(
        "SET1", {"kappa": compare.KAPPA_THRESHOLD - 1e-9}
    )
    assert passed is False


def test_inference_checks_gate_pearson_and_bh_not_spearman():
    """Pearson(log2_fc) and BH agreement gate; Spearman never does."""
    metrics = {
        "pearson_log2fc": compare.PEARSON_LOG2FC_THRESHOLD,
        "bh_agreement_frac": compare.BH_AGREEMENT_THRESHOLD,
        "spearman_neglog10p": 0.0,  # deliberately far below any sane threshold
        "spearman_log2fc": 0.0,
    }
    checks = compare.inference_checks(metrics)
    names = [c[0] for c in checks]
    assert len(checks) == 2
    assert any("Pearson" in n for n in names)
    assert any("BH agreement" in n for n in names)
    assert not any("spearman" in n.lower() for n in names)
    assert all(passed for *_, passed in checks)


def test_inference_checks_fail_just_below_threshold():
    metrics = {
        "pearson_log2fc": compare.PEARSON_LOG2FC_THRESHOLD - 1e-9,
        "bh_agreement_frac": compare.BH_AGREEMENT_THRESHOLD - 1e-9,
    }
    checks = compare.inference_checks(metrics)
    assert all(not passed for *_, passed in checks)


def _write_element_table(path, rows):
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


def test_compare_inference_reports_pearson_median_max_delta_and_clean_spearman(
    tmp_path,
):
    """The new round-2 metrics: Pearson(log2_fc), |delta log2_fc| summaries,
    and Spearman(-log10 p) restricted to the pairs that agree closely.
    """
    keys = {
        "gene_id": [f"g{i}" for i in range(6)],
        "intended_target_name": [f"t{i}" for i in range(6)],
        "intended_target_chr": "chr1",
        "intended_target_start": list(range(6)),
        "intended_target_end": [x + 100 for x in range(6)],
    }
    # Five pairs agree closely (|delta log2fc| < 0.01); one is a genuine outlier.
    ours_log2fc = [1.0, -1.0, 0.5, -0.5, 2.0, 3.0]
    ref_log2fc = [1.001, -0.999, 0.495, -0.505, 2.004, 1.0]  # last one way off
    p_values = [1e-5, 1e-4, 1e-3, 1e-2, 1e-6, 1e-6]

    ours_rows = {
        **keys,
        "fold_change": np.exp2(ours_log2fc),
        "se_fold_change": 0.1,
        "log2_fc": ours_log2fc,
        "p_value": p_values,
        "q_value": [p * 2 for p in p_values],
    }
    ref_rows = {
        **keys,
        "fold_change": np.exp2(ref_log2fc),
        "se_fold_change": 0.1,
        "log2_fc": ref_log2fc,
        "p_value": p_values,
        "q_value": [p * 2 for p in p_values],
    }
    ours_path = tmp_path / "ours.tsv.gz"
    ref_path = tmp_path / "ref.tsv.gz"
    _write_element_table(ours_path, ours_rows)
    _write_element_table(ref_path, ref_rows)

    metrics, tested = compare.compare_inference(ours_path, ref_path)

    assert metrics["n_shared_pairs"] == 6
    assert metrics["n_shared_pairs_both_tested"] == 6
    assert metrics["n_clean_pairs"] == 5  # every pair but the deliberate outlier
    assert metrics["median_abs_delta_log2fc"] < 0.01
    assert metrics["max_abs_delta_log2fc"] == pytest.approx(2.0, abs=1e-6)
    assert metrics["pearson_log2fc"] < 1.0  # the outlier keeps it short of perfect
    assert np.isfinite(metrics["spearman_neglog10p_clean"])
    # The clean subset has no NaNs, the outlier is excluded from it.
    assert len(tested) == 6


@pytest.mark.parametrize(
    "text,expected_seconds",
    [
        ("0:00.00", 0.0),
        ("1:02.50", 62.5),
        ("0:28.60", 28.6),
        ("1:02:03", 3723.0),
    ],
)
def test_parse_time_v_elapsed(text, expected_seconds):
    assert compare.parse_time_v_elapsed(text) == pytest.approx(expected_seconds)


_TIME_V_BLOCK = """\tCommand being timed: "python foo.py"
\tUser time (seconds): 10.50
\tSystem time (seconds): 1.25
\tPercent of CPU this job got: 150%
\tElapsed (wall clock) time (h:mm:ss or m:ss): 0:07.80
\tMaximum resident set size (kbytes): 2097152
\tMajor (requiring I/O) page faults: 0
\tMinor (reclaiming a frame) page faults: 211
"""


def test_parse_time_v_block_extracts_wall_cpu_and_peak_rss():
    result = compare.parse_time_v_block(_TIME_V_BLOCK)
    assert result["wall_s"] == pytest.approx(7.8)
    assert result["cpu_s"] == pytest.approx(10.50 + 1.25)
    # 2097152 KiB -> GiB
    assert result["peak_rss_gb"] == pytest.approx(2097152 / 1024**2)


def test_parse_time_v_block_raises_on_unparseable_text():
    with pytest.raises(ValueError):
        compare.parse_time_v_block("nothing useful here")


_INFERENCE_STDOUT = """\
pysceptre 0.6.0, n_jobs=4
Reading foo.h5mu...
design: total_gene_umis + num_expressed_genes
cellwise QC: 100 / 120 cells retained
targets by status: {'pass': 10}
per-element discovery: 64s, 10 targets tested, 8 pass pairwise QC, 2 significant
per-guide discovery: 76s, 20 guides tested
matched calibration: 127s, 15 pairs tested
Writing inference_mudata.h5mu (100 cells)...
done in 300s
"""


def test_parse_inference_phase_timings_extracts_all_three_phases():
    result = compare.parse_inference_phase_timings(_INFERENCE_STDOUT)
    assert result == {
        "per_element_discovery": 64.0,
        "per_guide_discovery": 76.0,
        "matched_calibration": 127.0,
    }


def test_parse_inference_phase_timings_missing_phase_is_absent_not_error():
    stdout_no_guide = _INFERENCE_STDOUT.replace(
        "per-guide discovery: 76s, 20 guides tested\n", ""
    )
    result = compare.parse_inference_phase_timings(stdout_no_guide)
    assert "per_guide_discovery" not in result
    assert set(result) == {"per_element_discovery", "matched_calibration"}


def test_compute_agreement_metrics_one_sided_nan_q_value_not_counted_as_agreement():
    """A pair with a p-value on both sides but a q-value missing on only
    one side must not be silently counted as a "both not significant"
    agreement: comparing ``NaN < alpha`` on the
    side that is missing gives False, the same result a genuinely
    not-significant q-value gives, so without an explicit
    both-sides-finite check this pair would wrongly inflate
    bh_agreement_frac.
    """
    tested = pd.DataFrame(
        {
            "log2_fc_pysceptre": [1.0, -1.0, 0.5],
            "log2_fc_r": [1.0, -1.0, 0.5],
            "p_value_pysceptre": [0.001, 0.02, 0.2],
            "p_value_r": [0.0012, 0.018, 0.21],
            # row 2: q_value_pysceptre missing -- must be excluded from the
            # BH-tested subset entirely, not counted as "both not significant".
            "q_value_pysceptre": [0.01, 0.01, np.nan],
            "q_value_r": [0.01, 0.9, 0.01],
        }
    )
    metrics = compare.compute_agreement_metrics(tested)

    assert metrics["n_tested"] == 3
    assert metrics["n_bh_tested"] == 2
    assert metrics["bh_both_significant"] == 1
    assert metrics["bh_only_pysceptre_significant"] == 1
    assert metrics["bh_only_r_significant"] == 0
    assert metrics["bh_neither_significant"] == 0
    assert metrics["bh_agreement_frac"] == pytest.approx(0.5)
    assert metrics["pearson_log2fc"] == pytest.approx(1.0)


def test_get_pysceptre_version_info_returns_a_version_and_commit():
    """pysceptre is importable in this test environment (pysceptre_060),
    so both fields should resolve to real strings, not just not raise.
    """
    info = compare.get_pysceptre_version_info()
    assert set(info) == {"version", "commit"}
    assert info["version"] is not None
    assert info["commit"] is not None


def test_run_cli_measure_true_raises_on_nonzero_exit(tmp_path, monkeypatch):
    """A failing subprocess must still raise even when measure=True wraps
    it in '/usr/bin/time -v' and captures its output -- capturing output must not swallow the exit-code check.
    """
    fake_bin_dir = tmp_path / "bin"
    fake_bin_dir.mkdir()
    (fake_bin_dir / "fails.py").write_text("import sys\nsys.exit(3)\n")
    monkeypatch.setattr(compare, "BIN_DIR", fake_bin_dir)

    with pytest.raises(RuntimeError, match="exited 3"):
        compare.run_cli(
            "fails.py",
            [],
            tmp_path / "run",
            sys.executable,
            measure=True,
        )


def test_make_scatter_plots_meets_min_fontsize(tmp_path):
    """Both scatter figures render with every text element at least 14pt.

    make_scatter_plots does not close its own figures (plot_style.save_figure
    never does, by design, and this caller never calls plt.close either), so
    the new figures are still open right after the call: diff
    plt.get_fignums() to find them.
    """
    rng = np.random.default_rng(0)
    n = 50
    tested = pd.DataFrame(
        {
            "gene_id": [f"gene{i}" for i in range(n)],
            "intended_target_name": [f"target{i}" for i in range(n)],
            "intended_target_chr": "chr1",
            "intended_target_start": np.arange(n),
            "intended_target_end": np.arange(n) + 100,
            "neglog10p_r": rng.uniform(0, 5, n),
            "neglog10p_pysceptre": rng.uniform(0, 5, n),
            "log2_fc_r": rng.normal(0, 1, n),
            "log2_fc_pysceptre": rng.normal(0, 1, n),
        }
    )

    before = set(plt.get_fignums())
    compare.make_scatter_plots(tested, tmp_path, save=False)
    after = set(plt.get_fignums())
    new_figs = [plt.figure(num) for num in after - before]

    assert len(new_figs) == 2
    for fig in new_figs:
        plot_style.assert_min_fontsize(fig, 14)
        plt.close(fig)


def test_sets_is_required_with_no_dataset_specific_default():
    parser = compare.build_parser()
    with pytest.raises(SystemExit):
        parser.parse_args(["--reference-dir", "ref", "--outdir", "out"])
    args = parser.parse_args(
        ["--reference-dir", "ref", "--outdir", "out", "--sets", "SET_A,SET_B"]
    )
    assert args.sets == "SET_A,SET_B"
    assert not hasattr(compare, "DEFAULT_SETS")
