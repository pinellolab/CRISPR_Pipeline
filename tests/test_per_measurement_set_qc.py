import importlib.util
import sys
import types
from argparse import Namespace
from pathlib import Path

import anndata as ad
import matplotlib
import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_hex, to_rgba
from plot_style import assert_min_fontsize, text_boxes_overlap
from scipy import sparse


SCRIPT = Path(__file__).parents[1] / "bin" / "preprocess_adata.py"
SPEC = importlib.util.spec_from_file_location("preprocess_adata", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)

CONCAT_SCRIPT = Path(__file__).parents[1] / "bin" / "concat_preprocessed_rna.py"
CONCAT_SPEC = importlib.util.spec_from_file_location("concat_preprocessed_rna", CONCAT_SCRIPT)
CONCAT_MODULE = importlib.util.module_from_spec(CONCAT_SPEC)
CONCAT_SPEC.loader.exec_module(CONCAT_MODULE)


def assert_png_with_siblings(png_path):
    """Assert stem.png, stem.pdf and stem_data.tsv[.gz] all exist next to each other."""
    png_path = Path(png_path)
    assert png_path.exists(), f"missing {png_path}"
    pdf_path = png_path.with_suffix(".pdf")
    assert pdf_path.exists(), f"missing {pdf_path}"
    stem = png_path.with_suffix("").name
    data_tsv = png_path.parent / f"{stem}_data.tsv"
    data_tsv_gz = png_path.parent / f"{stem}_data.tsv.gz"
    assert data_tsv.exists() or data_tsv_gz.exists(), (
        f"missing {data_tsv} or {data_tsv_gz}"
    )


def test_mad_limits_are_metric_specific():
    median, mad, lower, upper = MODULE.mad_limits([1, 2, 3, 4, 100], 3)
    assert median == 3
    assert mad == 1
    assert lower == 0
    assert upper == 6

    _, _, lower, upper = MODULE.mad_limits([1, 2, 3, 4, 100], 3, upper_only=True)
    assert np.isneginf(lower)
    assert upper == 6

    _, _, lower, upper = MODULE.mad_limits([1, 2, 3], 0)
    assert np.isneginf(lower)
    assert np.isposinf(upper)


def test_one_measurement_set_is_filtered_and_audited(tmp_path, monkeypatch):
    mapping = tmp_path / "B1_ks_transcripts_out"
    counts = mapping / "counts_unfiltered"
    counts.mkdir(parents=True)
    matrix = sparse.csr_matrix(
        np.array(
            [
                [10, 3, 5],
                [8, 2, 3],
                [0, 1, 0],
                [4, 2, 1],
            ],
            dtype=np.int32,
        )
    )
    raw = ad.AnnData(
        X=matrix,
        obs=pd.DataFrame(index=["AAAA", "AAAC", "AAAG", "AAAT"]),
        var=pd.DataFrame(index=["ENSG1.1", "ENSG2.1", "ENSG3.1"]),
    )
    raw.write_h5ad(counts / "adata.h5ad")
    (counts / "cells_x_genes.genes.names.txt").write_text("MT-CO1\nRPLP0\nGENE1\n")
    covariates = tmp_path / "parse_covariate.csv"
    pd.DataFrame(
        {"batch": ["B1"], "concat_batch": ["sample_0"], "barcode_key": ["B1"]}
    ).to_csv(covariates, index=False)

    monkeypatch.chdir(tmp_path)
    MODULE.main(
        Namespace(
            mapping_dir=str(mapping),
            covariates=str(covariates),
            qc_dir=tmp_path / "B1_qc",
            min_counts=2,
            reference="human",
            barcode_filter="none",
            mad_total_counts=0,
            mad_n_genes=0,
            mad_upper_only=False,
            enable_scrublet=False,
            scrublet_expected_doublet_rate=0.08,
            scrublet_n_prin_comps=30,
            scrublet_adaptive_pca_fallback=True,
            scrublet_failure_policy="error",
            bc_replacement=False,
            use_multimapping=False,
        )
    )

    filtered = ad.read_h5ad(tmp_path / "B1_filtered.h5ad")
    assert filtered.n_obs == 3
    assert filtered.obs_names.tolist() == ["AAAA_B1", "AAAC_B1", "AAAT_B1"]
    assert filtered.obs["batch"].astype(str).unique().tolist() == ["B1"]

    audit = pd.read_csv(tmp_path / "B1_qc" / "measurement_set_qc_B1.tsv", sep="\t")
    assert audit.loc[0, "measurement_set"] == "B1"
    assert audit.loc[0, "input_barcodes"] == 4
    assert audit.loc[0, "retained_cells"] == 3
    assert_png_with_siblings(tmp_path / "B1_qc" / "knee_plot_scRNA_B1.png")
    assert_png_with_siblings(tmp_path / "B1_qc" / "qc_distributions_scRNA_B1.png")
    assert_png_with_siblings(tmp_path / "B1_qc" / "rna_qc_filter_flow_B1.png")
    assert_png_with_siblings(tmp_path / "B1_qc" / "rna_qc_filter_steps_B1.png")
    flow = pd.read_csv(tmp_path / "B1_qc" / "rna_qc_filter_flow_B1.tsv", sep="\t")
    assert flow["filter_label"].tolist() == [
        "QC_barcode_filter = none",
        "QC_min_counts_per_cell",
        "QC_MAD_total_counts",
        "QC_MAD_n_genes",
        "Scrublet doublet removal",
    ]
    count_step = flow.loc[flow["filter_label"] == "QC_min_counts_per_cell"].iloc[0]
    assert count_step["cells_before"] == 4
    assert count_step["cells_after"] == 3
    assert count_step["cells_removed"] == 1


def test_scrublet_pca_fallback_retries_only_dimension_error(monkeypatch):
    calls = []

    class FakeScrublet:
        def __init__(self, counts, expected_doublet_rate, random_state):
            self.threshold_ = 0.25

        def scrub_doublets(self, n_prin_comps):
            calls.append(n_prin_comps)
            if n_prin_comps == 30:
                raise ValueError(
                    "n_components=30 must be between 1 and "
                    "min(n_samples, n_features)=17 with svd_solver='arpack'"
                )
            return np.array([0.1, 0.4]), np.array([False, True])

    monkeypatch.setitem(sys.modules, "scrublet", types.SimpleNamespace(Scrublet=FakeScrublet))
    model, scores, predicted, used, fallback_used = MODULE.run_scrublet_with_pca_fallback(
        sparse.csr_matrix([[1, 0], [0, 1]]), 0.08, 30, True
    )
    assert calls == [30, 16]
    assert used == 16
    assert fallback_used is True
    assert scores.tolist() == [0.1, 0.4]
    assert predicted.tolist() == [False, True]


@pytest.mark.parametrize("missing_threshold", [False, True])
def test_scrublet_skip_policy_retains_preceding_qc_cells_and_records_error(tmp_path, monkeypatch, missing_threshold):
    mapping = tmp_path / "B2_ks_transcripts_out"
    counts = mapping / "counts_unfiltered"
    counts.mkdir(parents=True)
    raw = ad.AnnData(
        X=sparse.csr_matrix(np.array([[10, 3, 5], [8, 2, 3]], dtype=np.int32)),
        obs=pd.DataFrame(index=["AAAA", "AAAC"]),
        var=pd.DataFrame(index=["ENSG1.1", "ENSG2.1", "ENSG3.1"]),
    )
    raw.write_h5ad(counts / "adata.h5ad")
    (counts / "cells_x_genes.genes.names.txt").write_text("MT-CO1\nRPLP0\nGENE1\n")
    covariates = tmp_path / "parse_covariate.csv"
    pd.DataFrame(
        {"batch": ["B2"], "concat_batch": ["sample_0"], "barcode_key": ["B2"]}
    ).to_csv(covariates, index=False)

    def fail_scrublet(*_args, **_kwargs):
        if missing_threshold:
            return types.SimpleNamespace(), np.array([0.1, 0.2]), np.array([False, False]), 30, False
        raise ZeroDivisionError("float division by zero")

    monkeypatch.setattr(MODULE, "run_scrublet_with_pca_fallback", fail_scrublet)
    monkeypatch.chdir(tmp_path)
    MODULE.main(
        Namespace(
            mapping_dir=str(mapping), covariates=str(covariates), qc_dir=tmp_path / "B2_qc",
            min_counts=2, reference="human", barcode_filter="none",
            mad_total_counts=0, mad_n_genes=0, mad_upper_only=False, enable_scrublet=True,
            scrublet_expected_doublet_rate=0.08, scrublet_n_prin_comps=30,
            scrublet_adaptive_pca_fallback=True, scrublet_failure_policy="skip",
            bc_replacement=False, use_multimapping=False,
        )
    )

    filtered = ad.read_h5ad(tmp_path / "B2_filtered.h5ad")
    assert filtered.n_obs == 2
    audit = pd.read_csv(tmp_path / "B2_qc" / "measurement_set_qc_B2.tsv", sep="\t")
    assert audit.loc[0, "scrublet_status"] == "skipped_error"
    assert (
        "automatic doublet-score threshold" if missing_threshold else "ZeroDivisionError"
    ) in audit.loc[0, "scrublet_skip_reason"]
    flow = pd.read_csv(tmp_path / "B2_qc" / "rna_qc_filter_flow_B2.tsv", sep="\t")
    scrublet = flow.loc[flow["filter_label"] == "Scrublet doublet removal"].iloc[0]
    assert not bool(scrublet["applied"])
    assert scrublet["cells_before"] == scrublet["cells_after"] == 2


def test_mad_limits_are_computed_after_fixed_minimum(tmp_path, monkeypatch):
    mapping = tmp_path / "B3_ks_transcripts_out"
    counts = mapping / "counts_unfiltered"
    counts.mkdir(parents=True)
    low = np.tile(np.array([[1, 1, 1]], dtype=np.int32), (100, 1))
    high = np.tile(np.array([[400, 350, 250]], dtype=np.int32), (10, 1))
    raw = ad.AnnData(
        X=sparse.csr_matrix(np.vstack([low, high])),
        obs=pd.DataFrame(index=[f"BC{i:03d}" for i in range(110)]),
        var=pd.DataFrame(index=["ENSG1.1", "ENSG2.1", "ENSG3.1"]),
    )
    raw.write_h5ad(counts / "adata.h5ad")
    (counts / "cells_x_genes.genes.names.txt").write_text("GENE1\nGENE2\nGENE3\n")
    covariates = tmp_path / "parse_covariate.csv"
    pd.DataFrame(
        {"batch": ["B3"], "concat_batch": ["sample_0"], "barcode_key": ["B3"]}
    ).to_csv(covariates, index=False)

    monkeypatch.chdir(tmp_path)
    MODULE.main(
        Namespace(
            mapping_dir=str(mapping), covariates=str(covariates), qc_dir=tmp_path / "B3_qc",
            min_counts=500, reference="human", barcode_filter="none",
            mad_total_counts=5, mad_n_genes=5, mad_upper_only=False, enable_scrublet=False,
            scrublet_expected_doublet_rate=0.08, scrublet_n_prin_comps=30,
            scrublet_adaptive_pca_fallback=True, scrublet_failure_policy="error",
            bc_replacement=False, use_multimapping=False,
        )
    )

    audit = pd.read_csv(tmp_path / "B3_qc" / "measurement_set_qc_B3.tsv", sep="\t")
    assert audit.loc[0, "post_min_counts_cells"] == 10
    assert audit.loc[0, "post_mad_cells"] == 10
    assert audit.loc[0, "retained_cells"] == 10
    flow = pd.read_csv(tmp_path / "B3_qc" / "rna_qc_filter_flow_B3.tsv", sep="\t")
    total_mad = flow.loc[flow["filter_label"] == "QC_MAD_total_counts"].iloc[0]
    assert total_mad["cells_before"] == total_mad["cells_after"] == 10


@pytest.mark.parametrize("upper_only, expected_retained", [(False, 93), (True, 98)])
def test_upper_only_mad_keeps_low_cells(tmp_path, monkeypatch, upper_only, expected_retained):
    # 93 bulk cells with a smooth spread of total RNA UMIs, 5 low-tail cells
    # (below median - 5 MAD on log1p total_counts) and 2 high-tail cells
    # (above median + 5 MAD). Verified analytically: both tails sit outside
    # the two-sided bound while every bulk cell sits inside it.
    mapping = tmp_path / "B4_ks_transcripts_out"
    counts = mapping / "counts_unfiltered"
    counts.mkdir(parents=True)

    low_rows = np.array([[1, 0, 0]] * 5, dtype=np.int32)
    bulk_rows = np.array([[100 + i - 2, 1, 1] for i in range(93)], dtype=np.int32)
    high_rows = np.array([[99998, 1, 1]] * 2, dtype=np.int32)
    matrix = sparse.csr_matrix(np.vstack([low_rows, bulk_rows, high_rows]))

    obs_names = (
        [f"LOW{i}" for i in range(5)]
        + [f"BULK{i:03d}" for i in range(93)]
        + [f"HIGH{i}" for i in range(2)]
    )
    raw = ad.AnnData(
        X=matrix,
        obs=pd.DataFrame(index=obs_names),
        var=pd.DataFrame(index=["ENSG1.1", "ENSG2.1", "ENSG3.1"]),
    )
    raw.write_h5ad(counts / "adata.h5ad")
    (counts / "cells_x_genes.genes.names.txt").write_text("GENE1\nGENE2\nGENE3\n")
    covariates = tmp_path / "parse_covariate.csv"
    pd.DataFrame(
        {"batch": ["B4"], "concat_batch": ["sample_0"], "barcode_key": ["B4"]}
    ).to_csv(covariates, index=False)

    monkeypatch.chdir(tmp_path)
    MODULE.main(
        Namespace(
            mapping_dir=str(mapping),
            covariates=str(covariates),
            qc_dir=tmp_path / "B4_qc",
            min_counts=0,
            reference="human",
            barcode_filter="none",
            mad_total_counts=5,
            mad_n_genes=0,
            mad_upper_only=upper_only,
            enable_scrublet=False,
            scrublet_expected_doublet_rate=0.08,
            scrublet_n_prin_comps=30,
            scrublet_adaptive_pca_fallback=True,
            scrublet_failure_policy="error",
            bc_replacement=False,
            use_multimapping=False,
        )
    )

    filtered = ad.read_h5ad(tmp_path / "B4_filtered.h5ad")
    retained_names = filtered.obs_names.astype(str)
    retained_low = sum(name.startswith("LOW") for name in retained_names)
    retained_high = sum(name.startswith("HIGH") for name in retained_names)
    assert filtered.n_obs == expected_retained
    assert retained_low == (5 if upper_only else 0)
    assert retained_high == 0

    audit = pd.read_csv(tmp_path / "B4_qc" / "measurement_set_qc_B4.tsv", sep="\t")
    assert bool(audit.loc[0, "mad_upper_only"]) == upper_only
    if upper_only:
        assert np.isnan(audit.loc[0, "total_counts_mad_lower"])
    else:
        assert np.isfinite(audit.loc[0, "total_counts_mad_lower"])
    assert np.isfinite(audit.loc[0, "total_counts_mad_upper"])


def test_concatenated_gene_metrics_are_recomputed():
    matrix = sparse.csr_matrix(np.array([[1, 0], [2, 3]], dtype=np.int32))
    combined = ad.AnnData(X=matrix, var=pd.DataFrame({"symbol": ["A", "B"]}, index=["g1", "g2"]))

    detected = CONCAT_MODULE.recompute_gene_metrics(combined)

    assert detected.tolist() == [2, 1]
    assert combined.var["total_counts"].tolist() == [3, 3]
    assert combined.var["pct_dropout_by_counts"].tolist() == [0, 50]


def test_post_concat_mito_then_fractional_gene_filter(tmp_path, monkeypatch):
    var = pd.DataFrame(index=["g1", "g2"])
    first = ad.AnnData(
        X=sparse.csr_matrix([[2, 0], [2, 1]], dtype=np.int32),
        obs=pd.DataFrame({"pct_counts_mt": [5.0, 30.0]}, index=["c1", "c2"]),
        var=var.copy(),
    )
    second = ad.AnnData(
        X=sparse.csr_matrix([[2, 0], [2, 1]], dtype=np.int32),
        obs=pd.DataFrame({"pct_counts_mt": [6.0, 7.0]}, index=["c3", "c4"]),
        var=var.copy(),
    )
    first.write_h5ad(tmp_path / "a.h5ad")
    second.write_h5ad(tmp_path / "b.h5ad")
    monkeypatch.setattr(
        "sys.argv",
        [
            "concat_preprocessed_rna.py",
            str(tmp_path / "a.h5ad"),
            str(tmp_path / "b.h5ad"),
            "--output", str(tmp_path / "filtered.h5ad"),
            "--qc-dir", str(tmp_path / "post_qc"),
            "--pct-mito", "15",
            "--min-cells-fraction", "0.5",
        ],
    )
    CONCAT_MODULE.main()
    filtered = ad.read_h5ad(tmp_path / "filtered.h5ad")
    assert filtered.obs_names.tolist() == ["c1", "c3", "c4"]
    assert filtered.var_names.tolist() == ["g1"]
    flow = pd.read_csv(tmp_path / "post_qc" / "post_concat_qc_filter_flow.tsv", sep="\t")
    assert flow["filter"].tolist() == ["QC_pct_mito", "QC_min_cells_per_gene"]
    assert flow.loc[0, ["before", "after"]].tolist() == [4, 3]
    assert flow.loc[1, ["before", "after"]].tolist() == [2, 1]


def _capture_concat_figs_before_close(monkeypatch):
    """Mirror _capture_figs_before_close for CONCAT_MODULE's own plt import."""
    import matplotlib.pyplot as plt

    captured = []

    def spy_close(*args, **kwargs):
        if args and hasattr(args[0], "savefig"):
            captured.append(args[0])

    monkeypatch.setattr(plt, "close", spy_close)
    return captured


def test_plot_mito_filter_meets_min_fontsize_and_writes_siblings(tmp_path, monkeypatch):
    captured = _capture_concat_figs_before_close(monkeypatch)
    rng = np.random.default_rng(0)
    before = rng.uniform(0, 40, 100)
    after = before[before < 15]

    CONCAT_MODULE.plot_mito_filter(before, after, 15.0, tmp_path, save=True)

    assert len(captured) == 1
    assert_min_fontsize(captured[0], 14)
    assert_png_with_siblings(tmp_path / "post_concat_mito_before_after.png")


def test_plot_gene_support_meets_min_fontsize_and_writes_siblings(tmp_path, monkeypatch):
    captured = _capture_concat_figs_before_close(monkeypatch)
    rng = np.random.default_rng(0)
    detected_cells = rng.integers(0, 200, 50)

    CONCAT_MODULE.plot_gene_support(detected_cells, 20, 200, tmp_path, save=True)

    assert len(captured) == 1
    assert_min_fontsize(captured[0], 14)
    assert_png_with_siblings(tmp_path / "post_concat_gene_support.png")


def test_plot_post_concat_flow_meets_min_fontsize_and_writes_siblings(tmp_path, monkeypatch):
    captured = _capture_concat_figs_before_close(monkeypatch)
    flow = pd.DataFrame(
        [
            {
                "step_order": 1, "filter": "QC_pct_mito", "threshold": "pct_counts_mt < 15%",
                "before": 100, "after": 90, "removed": 10, "unit": "cells",
            },
            {
                "step_order": 2, "filter": "QC_min_cells_per_gene", "threshold": "detected cells >= 5",
                "before": 50, "after": 40, "removed": 10, "unit": "genes",
            },
        ]
    )

    CONCAT_MODULE.plot_post_concat_flow(flow, tmp_path, save=True)

    assert len(captured) == 1
    assert_min_fontsize(captured[0], 14)
    assert_png_with_siblings(tmp_path / "post_concat_qc_filter_flow.png")


def test_post_concat_qc_filter_flow_tsv_still_written(tmp_path, monkeypatch):
    """The flow audit tsv is a separate artifact from the plot's own _data.tsv
    and must keep being written by main() (other tests read it)."""
    var = pd.DataFrame(index=["g1", "g2"])
    first = ad.AnnData(
        X=sparse.csr_matrix([[2, 0], [2, 1]], dtype=np.int32),
        obs=pd.DataFrame({"pct_counts_mt": [5.0, 30.0]}, index=["c1", "c2"]),
        var=var.copy(),
    )
    first.write_h5ad(tmp_path / "a.h5ad")
    monkeypatch.setattr(
        "sys.argv",
        [
            "concat_preprocessed_rna.py",
            str(tmp_path / "a.h5ad"),
            "--output", str(tmp_path / "filtered.h5ad"),
            "--qc-dir", str(tmp_path / "post_qc"),
            "--pct-mito", "15",
            "--min-cells-fraction", "0.0",
        ],
    )
    CONCAT_MODULE.main()

    assert (tmp_path / "post_qc" / "post_concat_qc_filter_flow.tsv").is_file()
    assert_png_with_siblings(tmp_path / "post_qc" / "post_concat_mito_before_after.png")
    assert_png_with_siblings(tmp_path / "post_qc" / "post_concat_gene_support.png")
    assert_png_with_siblings(tmp_path / "post_qc" / "post_concat_qc_filter_flow.png")


def test_covariate_file_is_broadcast_to_every_measurement_set():
    workflow = (
        Path(__file__).parents[1] / "subworkflows" / "local" / "preprocessing_pipeline" / "main.nf"
    ).read_text()
    assert "parsed_covariate_value = parsed_covariate_file.first()" in workflow
    assert "PreprocessAnnData(\n        trans_out_dir,\n        parsed_covariate_value," in workflow


def test_post_concat_qc_violins_has_long_format_data_per_measurement_set(tmp_path, monkeypatch):
    var = pd.DataFrame(index=["g1", "g2"])
    first = ad.AnnData(
        X=sparse.csr_matrix([[2, 0], [2, 1], [3, 1]], dtype=np.int32),
        obs=pd.DataFrame(
            {
                "batch": ["B1", "B1", "B1"],
                "pct_counts_mt": [5.0, 30.0, 6.0],
                "total_counts": [2.0, 3.0, 4.0],
                "n_genes_by_counts": [1, 2, 2],
            },
            index=["c1", "c2", "c3"],
        ),
        var=var.copy(),
    )
    second = ad.AnnData(
        X=sparse.csr_matrix([[2, 0], [2, 1]], dtype=np.int32),
        obs=pd.DataFrame(
            {
                "batch": ["B2", "B2"],
                "pct_counts_mt": [6.0, 7.0],
                "total_counts": [2.0, 3.0],
                "n_genes_by_counts": [1, 1],
            },
            index=["c4", "c5"],
        ),
        var=var.copy(),
    )
    first.write_h5ad(tmp_path / "a.h5ad")
    second.write_h5ad(tmp_path / "b.h5ad")
    monkeypatch.setattr(
        "sys.argv",
        [
            "concat_preprocessed_rna.py",
            str(tmp_path / "a.h5ad"),
            str(tmp_path / "b.h5ad"),
            "--output",
            str(tmp_path / "filtered.h5ad"),
            "--qc-dir",
            str(tmp_path / "post_qc"),
            "--pct-mito",
            "15",
            "--min-cells-fraction",
            "0.0",
        ],
    )
    CONCAT_MODULE.main()

    png_path = tmp_path / "post_qc" / "post_concat_qc_violins.png"
    assert_png_with_siblings(png_path)
    data_path = tmp_path / "post_qc" / "post_concat_qc_violins_data.tsv"
    assert data_path.exists()
    data = pd.read_csv(data_path, sep="\t")
    assert list(data.columns) == ["measurement_set", "metric", "value"]
    assert set(data["measurement_set"].unique()) == {"B1", "B2"}
    assert set(data["metric"].unique()) == {
        "total_counts",
        "n_genes_by_counts",
        "pct_counts_mt",
    }


def _capture_figs_before_close(monkeypatch):
    """Monkeypatch plt.close to record each figure instead of closing it.

    The production plot_* functions always close their own figure at the
    end; this lets a test still inspect it afterwards (fonts, colors, and
    any renderer-dependent measurement such as text_boxes_overlap, which
    needs a live renderer that an actual plt.close tears down).
    """
    captured = []

    def spy_close(*args, **kwargs):
        if args and hasattr(args[0], "savefig"):
            captured.append(args[0])

    monkeypatch.setattr(matplotlib.pyplot, "close", spy_close)
    return captured


def test_plot_barcode_rank_meets_min_fontsize(tmp_path, monkeypatch):
    captured = _capture_figs_before_close(monkeypatch)
    umis = np.linspace(500, 5, 200)
    knee_df = pd.DataFrame(
        {"rank": np.arange(1, 201), "sum": umis, "sum_log": np.log1p(umis)}
    )

    MODULE.plot_barcode_rank(
        knee_df,
        None,
        None,
        selected_rank=50,
        batch="B1",
        outpath=tmp_path / "knee.png",
        barcode_filter="knee",
        selected_threshold=float(umis[49]),
        save_plots=False,
    )

    assert len(captured) == 1
    assert_min_fontsize(captured[0], 14)


def test_plot_qc_distributions_meets_min_fontsize(tmp_path, monkeypatch):
    captured = _capture_figs_before_close(monkeypatch)
    rng = np.random.default_rng(0)
    obs = pd.DataFrame(
        {
            "log1p_total_counts": rng.normal(7, 1, 200),
            "log1p_n_genes_by_counts": rng.normal(6, 0.8, 200),
            "pct_counts_mt": rng.gamma(2, 3, 200),
        }
    )
    limits = {"total_counts": (7, 1, 5, 9), "n_genes": (6, 0.8, 4, 8)}
    fixed_limits = {
        "log1p_total_counts": (np.log1p(500), np.inf),
        "log1p_n_genes_by_counts": (-np.inf, np.inf),
        "pct_counts_mt": (-np.inf, np.inf),
    }

    MODULE.plot_qc_distributions(
        obs,
        limits,
        fixed_limits,
        {"log1p_total_counts": 5, "log1p_n_genes_by_counts": 5, "pct_counts_mt": 0},
        "B1",
        tmp_path / "qc.png",
        save_plots=False,
    )

    assert len(captured) == 1
    assert_min_fontsize(captured[0], 14)


def test_plot_qc_distributions_legend_does_not_cross_threshold_lines(tmp_path, monkeypatch):
    """The legend must not visually cross any axvline threshold marker.

    Reproduces the reported bug (an upper-bound dashed line crossing the
    legend text) by using limits whose lower/upper MAD bounds and fixed
    minimum sit squarely inside the histogram's x-range, where a
    loc="best"-style legend is likely to land on top of a line.
    """
    captured = _capture_figs_before_close(monkeypatch)
    rng = np.random.default_rng(0)
    obs = pd.DataFrame(
        {
            "log1p_total_counts": rng.normal(7, 1, 200),
            "log1p_n_genes_by_counts": rng.normal(6, 0.8, 200),
            "pct_counts_mt": rng.gamma(2, 3, 200),
        }
    )
    limits = {"total_counts": (7, 1, 5, 9), "n_genes": (6, 0.8, 4, 8)}
    fixed_limits = {
        "log1p_total_counts": (np.log1p(500), np.inf),
        "log1p_n_genes_by_counts": (-np.inf, np.inf),
        "pct_counts_mt": (-np.inf, np.inf),
    }

    MODULE.plot_qc_distributions(
        obs,
        limits,
        fixed_limits,
        {"log1p_total_counts": 5, "log1p_n_genes_by_counts": 5, "pct_counts_mt": 0},
        "B1",
        tmp_path / "qc.png",
        save_plots=False,
    )

    assert len(captured) == 1
    fig = captured[0]
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    checked_any_legend = False
    for ax in fig.axes:
        legend = ax.get_legend()
        if legend is None:
            continue
        checked_any_legend = True
        legend_bbox = legend.get_window_extent(renderer)
        for line in ax.get_lines():
            if not line.get_label().strip() or line.get_label().startswith("_"):
                continue
            line_bbox = line.get_window_extent(renderer)
            assert not legend_bbox.overlaps(line_bbox), (
                f"legend overlaps threshold line {line.get_label()!r} on axis "
                f"{ax.get_xlabel()!r}"
            )
    assert checked_any_legend, "expected at least one panel with threshold lines and a legend"


def test_plot_scrublet_scores_meets_min_fontsize(tmp_path, monkeypatch):
    captured = _capture_figs_before_close(monkeypatch)
    rng = np.random.default_rng(0)
    scores = rng.beta(2, 8, 300)
    predicted = scores > 0.3

    MODULE.plot_scrublet_scores(
        scores, predicted, 0.3, "B1", tmp_path / "scrublet.png", save_plots=False
    )

    assert len(captured) == 1
    assert_min_fontsize(captured[0], 14)


def test_plot_filter_flow_meets_min_fontsize(tmp_path, monkeypatch):
    captured = _capture_figs_before_close(monkeypatch)
    flow = pd.DataFrame(
        [
            {
                "measurement_set": "B1",
                "step_order": 1,
                "filter_name": "barcode_filter",
                "filter_label": "QC_barcode_filter = knee",
                "threshold": "rank <= 50",
                "applied": True,
                "cells_before": 100,
                "cells_after": 50,
                "cells_removed": 50,
                "removed_percent": 50.0,
                "retained_percent_of_input": 50.0,
            },
            {
                "measurement_set": "B1",
                "step_order": 2,
                "filter_name": "total RNA UMIs",
                "filter_label": "QC_min_counts_per_cell",
                "threshold": "total_counts >= 10",
                "applied": True,
                "cells_before": 50,
                "cells_after": 45,
                "cells_removed": 5,
                "removed_percent": 10.0,
                "retained_percent_of_input": 45.0,
            },
        ]
    )

    MODULE.plot_filter_flow(flow, "B1", tmp_path / "flow.png", save_plots=False)

    assert len(captured) == 1
    assert_min_fontsize(captured[0], 14)


def test_plot_filter_steps_meets_min_fontsize_and_knee_row_is_grayscale_or_knee_pink(
    tmp_path, monkeypatch
):
    captured = _capture_figs_before_close(monkeypatch)
    rng = np.random.default_rng(0)
    umis = np.linspace(200, 5, 100)
    knee_df = pd.DataFrame(
        {"rank": np.arange(1, 101), "sum": umis, "sum_log": np.log1p(umis)}
    )
    before = rng.normal(100, 10, 60)
    after = before[:50]
    snapshot = {
        "filter_label": "QC_min_counts_per_cell",
        "metric_label": "total RNA UMIs",
        "values_before": before,
        "values_after": after,
        "lower": 80.0,
        "upper": np.inf,
        "bound_kind": "fixed",
        "lower_label": "Fixed minimum (80)",
        "upper_label": None,
        "applied": True,
        "removed": 10,
        "cells_before": 60,
        "cells_after": 50,
    }
    knee_context = {
        "knee_df": knee_df,
        "selected_rank": 60,
        "selected_threshold": float(umis[59]),
        "cells_before": 100,
        "cells_after": 60,
        "barcode_filter": "knee",
    }

    MODULE.plot_filter_steps(
        [snapshot], "B1", tmp_path / "steps.png", knee_context, save_plots=False
    )

    assert len(captured) == 1
    fig = captured[0]
    assert_min_fontsize(fig, 14)

    allowed_hex = {"#d19fc7"}
    full_ax, retained_ax = fig.axes[0], fig.axes[1]
    for ax in (full_ax, retained_ax):
        for line in ax.lines:
            color = to_hex(to_rgba(line.get_color()))
            r, g, b, _alpha = to_rgba(line.get_color())
            is_grayscale = abs(r - g) < 1e-6 and abs(g - b) < 1e-6
            assert is_grayscale or color in allowed_hex, (
                f"non-grayscale, non-knee-pink line color in knee row: {color}"
            )


def test_post_concat_qc_violins_stays_legible_at_26_measurement_sets(
    tmp_path, monkeypatch
):
    captured = _capture_figs_before_close(monkeypatch)
    rng = np.random.default_rng(0)
    sets = [f"SET_{i:02d}" for i in range(26)]
    rows = []
    for name in sets:
        n = int(rng.integers(200, 400))
        rows.append(
            pd.DataFrame(
                {
                    "batch": name,
                    "total_counts": rng.lognormal(7.5, 0.6, n),
                    "n_genes_by_counts": rng.lognormal(6.5, 0.4, n),
                    "pct_counts_mt": rng.gamma(2, 3, n),
                }
            )
        )
    obs = pd.concat(rows, ignore_index=True)

    CONCAT_MODULE.plot_qc_violins_by_measurement_set(
        obs, 15.0, tmp_path, save_plots=False
    )

    assert len(captured) == 1
    fig = captured[0]
    fig.canvas.draw()
    assert_min_fontsize(fig, 14)
    for ax in fig.axes:
        assert text_boxes_overlap(list(ax.texts)) is False


def test_post_concat_qc_violins_use_single_color_beyond_40_measurement_sets(
    tmp_path, monkeypatch
):
    """categorical_palette stops at 40 distinct colors; a pooled run with 104
    measurement sets must still draw the violins, all in SINGLE_COLOR, since
    the x-axis labels already identify each set."""
    from plot_style import SINGLE_COLOR

    captured = _capture_figs_before_close(monkeypatch)
    rng = np.random.default_rng(0)
    sets = [f"SET_{i:03d}" for i in range(104)]
    obs = pd.concat(
        [
            pd.DataFrame(
                {
                    "batch": name,
                    "total_counts": rng.lognormal(7.5, 0.6, 50),
                    "n_genes_by_counts": rng.lognormal(6.5, 0.4, 50),
                    "pct_counts_mt": rng.gamma(2, 3, 50),
                }
            )
            for name in sets
        ],
        ignore_index=True,
    )

    CONCAT_MODULE.plot_qc_violins_by_measurement_set(
        obs, 15.0, tmp_path, save_plots=False
    )

    assert len(captured) == 1
    bodies = [
        artist
        for ax in captured[0].axes
        for artist in ax.collections
        if type(artist).__name__ in ("PolyCollection", "FillBetweenPolyCollection")
    ]
    assert bodies, "no violin bodies drawn"
    face_colors = {to_hex(body.get_facecolor()[0], keep_alpha=False) for body in bodies}
    assert face_colors == {to_hex(SINGLE_COLOR)}


def test_mad_upper_only_cli_string_false_is_coerced_to_boolean():
    """`--QC_MAD_upper_only false` reaches Nextflow as the text 'false', which
    Groovy reads as true; the subworkflow must decide on the text, the way
    inference_pipeline does for ENABLE_NTC_CALIBRATION."""
    workflow = (
        Path(__file__).resolve().parents[1]
        / "subworkflows/local/preprocessing_pipeline/main.nf"
    ).read_text()
    call = workflow.split("PreprocessAnnData(", 1)[1].split(")", 1)[0]
    assert "params.QC_MAD_upper_only" not in call
    assert "mad_upper_only" in call
    assert (
        "QC_MAD_upper_only.toString().trim().toLowerCase() in ['true', '1', 'yes']"
        in workflow
    )
