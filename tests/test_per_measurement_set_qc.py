import importlib.util
import sys
import types
from argparse import Namespace
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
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
            mad_total_counts=0, mad_n_genes=0, enable_scrublet=True,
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
            mad_total_counts=5, mad_n_genes=5, enable_scrublet=False,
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
