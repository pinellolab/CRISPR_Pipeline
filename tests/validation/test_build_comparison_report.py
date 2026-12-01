"""Tests for the shareable R SCEPTRE versus pysceptre comparison report builder.

Two layers: pure parsing/aggregation helpers (trace realtime/memory/%cpu
tokens, the Nextflow task-tag stripping, the R-vs-pysceptre efficiency
alignment) are unit tested directly; ``build_report`` is exercised end to
end against a synthetic parity directory and a small fake
``execution_trace.txt`` built in ``tmp_path``, matching the real trace's own
column layout and example values taken from a real trace
(``2m 9s``, ``13m 36s``, ``5.7 GB``, ``650 MB``, ``626.6%``).
"""

from __future__ import annotations

import importlib.util
import inspect
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from scipy import stats

pytest.importorskip("seaborn")

MODULE_PATH = Path(__file__).resolve().parent / "build_comparison_report.py"
SPEC = importlib.util.spec_from_file_location("build_comparison_report", MODULE_PATH)
report = importlib.util.module_from_spec(SPEC)
sys.modules.setdefault(SPEC.name, report)
SPEC.loader.exec_module(report)

plot_style = pytest.importorskip("plot_style")


@pytest.fixture(autouse=True)
def _close_figures_after_test():
    """build_report (like save_figure) never closes its own figures, by
    design, so callers that don't need to inspect them afterward should;
    otherwise matplotlib accumulates open figures across this module's many
    build_report() calls.
    """
    yield
    plt.close("all")


# ---------------------------------------------------------------------------
# Trace token parsing
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "text,expected",
    [
        ("2m 9s", 129.0),
        ("13m 36s", 816.0),
        ("28.6s", 28.6),
        ("1h 2m 3s", 3723.0),
        ("-", float("nan")),
    ],
)
def test_parse_realtime(text, expected):
    result = report.parse_realtime(text)
    if np.isnan(expected):
        assert np.isnan(result)
    else:
        assert result == pytest.approx(expected)


@pytest.mark.parametrize(
    "text,expected",
    [
        ("5.7 GB", 5.7),
        ("65.3 GB", 65.3),
        ("1 GB", 1.0),
        ("650 MB", 650 / 1024),
        ("-", float("nan")),
    ],
)
def test_parse_memory_gb(text, expected):
    result = report.parse_memory_gb(text)
    if np.isnan(expected):
        assert np.isnan(result)
    else:
        assert result == pytest.approx(expected)


@pytest.mark.parametrize(
    "text,expected",
    [("626.6%", 626.6), ("12.7%", 12.7), ("-", float("nan"))],
)
def test_parse_pct_cpu(text, expected):
    result = report.parse_pct_cpu(text)
    if np.isnan(expected):
        assert np.isnan(result)
    else:
        assert result == pytest.approx(expected)


def test_strip_task_tag_splits_index_in_parens():
    assert report.strip_task_tag(
        "NFCORE_CRISPR:CRISPR_PIPELINE:guide_assignment_pipeline:guide_assignment_sceptre (3)"
    ) == ("guide_assignment_sceptre", "3")


def test_strip_task_tag_no_parens_returns_none_tag():
    assert report.strip_task_tag(
        "NFCORE_CRISPR:CRISPR_PIPELINE:inference_pipeline:sceptre_chunk_prepare"
    ) == ("sceptre_chunk_prepare", None)


def test_cpu_hours_from_trace_row_matches_formula():
    # CPU-hours = wall_hours x %cpu/100, no x cpus.
    # 13m36s = 816s at %cpu 1199.0 -> 816/3600 h * 11.99 ~= 2.718 CPU-hours
    # (also multiplying by cpus would have given ~43.48 at
    # cpus=16, a 16x overcount).
    result = report.cpu_hours_from_trace_row(816.0, 1199.0)
    assert result == pytest.approx(816.0 / 3600.0 * 11.99)
    assert result == pytest.approx(2.718, abs=1e-3)


def test_cpu_hours_from_trace_row_nan_propagates():
    assert np.isnan(report.cpu_hours_from_trace_row(float("nan"), 50.0))


# ---------------------------------------------------------------------------
# Fixtures: a synthetic parity dir + a 6-row fake execution_trace.txt
# ---------------------------------------------------------------------------

SETS = ["SETA", "SETB"]
TRACE_HEADER = ["name", "status", "realtime", "%cpu", "peak_rss", "cpus", "container"]
TRACE_ROWS = [
    [
        "NFCORE_CRISPR:CRISPR_PIPELINE:guide_assignment_pipeline:guide_assignment_sceptre (1)",
        "COMPLETED",
        "2m 9s",
        "626.6%",
        "5.7 GB",
        "16",
        "/some/cluster/path/singularity_cache/sjiang9-sceptre-igvf-0.2.img",
    ],
    [
        "NFCORE_CRISPR:CRISPR_PIPELINE:guide_assignment_pipeline:guide_assignment_sceptre (2)",
        "COMPLETED",
        "1m 47s",
        "491.6%",
        "4.1 GB",
        "16",
        "/some/cluster/path/singularity_cache/sjiang9-sceptre-igvf-0.2.img",
    ],
    [
        "NFCORE_CRISPR:CRISPR_PIPELINE:inference_pipeline:inference_sceptre (1)",
        "COMPLETED",
        "13m 36s",
        "1199.0%",
        "65.3 GB",
        "16",
        "/some/cluster/path/singularity_cache/sjiang9-sceptre-igvf-0.2.img",
    ],
    [
        "NFCORE_CRISPR:CRISPR_PIPELINE:inference_pipeline:sceptre_chunk_prepare",
        "COMPLETED",
        "28.6s",
        "30.7%",
        "1 GB",
        "8",
        "/some/cluster/path/singularity_cache/conda-docker-latest.img",
    ],
    [
        "NFCORE_CRISPR:CRISPR_PIPELINE:inference_pipeline:sceptre_chunk_merge",
        "COMPLETED",
        "47.7s",
        "52.9%",
        "650 MB",
        "8",
        "/some/cluster/path/singularity_cache/conda-docker-latest.img",
    ],
    [
        "NFCORE_CRISPR:CRISPR_PIPELINE:some_other_pipeline:flakyStep",
        "FAILED",
        "-",
        "-",
        "-",
        "8",
        "-",
    ],
]


def write_fake_trace(path: Path) -> Path:
    lines = ["\t".join(TRACE_HEADER)]
    lines.extend("\t".join(row) for row in TRACE_ROWS)
    path.write_text("\n".join(lines) + "\n")
    return path


def _element_key_frame(n: int) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "gene_id": [f"g{i}" for i in range(n)],
            "intended_target_name": [f"t{i}" for i in range(n)],
            "intended_target_chr": "chr1",
            "intended_target_start": np.arange(n),
            "intended_target_end": np.arange(n) + 100,
        }
    )


def write_synthetic_parity_dir(tmp_path: Path) -> Path:
    parity_dir = tmp_path / "parity"
    (parity_dir / "plots").mkdir(parents=True)

    rng = np.random.default_rng(0)
    n = 20
    keys = _element_key_frame(n)
    log2fc_r = rng.normal(0, 1, n)
    log2fc_py = log2fc_r + rng.normal(0, 0.02, n)
    p_r = rng.uniform(1e-6, 0.2, n)
    p_py = np.clip(p_r + rng.normal(0, 1e-3, n), 1e-10, 1)
    q_r = np.clip(p_r * 2, 0, 1)
    q_py = np.clip(p_py * 2, 0, 1)

    per_pair = keys.copy()
    per_pair["log2_fc_r"] = log2fc_r
    per_pair["log2_fc_pysceptre"] = log2fc_py
    per_pair["p_value_r"] = p_r
    per_pair["p_value_pysceptre"] = p_py
    per_pair["q_value_r"] = q_r
    per_pair["q_value_pysceptre"] = q_py
    per_pair.to_csv(parity_dir / "per_pair_tested.tsv", sep="\t", index=False)

    summary_rows = []
    for i, set_name in enumerate(SETS):
        kappa = 0.97 + 0.01 * i
        summary_rows.extend(
            [
                {
                    "stage": "assignment",
                    "set": set_name,
                    "metric": "kappa",
                    "value": kappa,
                    "threshold": 0.95,
                    "pass": True,
                },
                {
                    "stage": "assignment",
                    "set": set_name,
                    "metric": "pct_agreement",
                    "value": 0.999,
                    "threshold": np.nan,
                    "pass": np.nan,
                },
                {
                    "stage": "assignment",
                    "set": set_name,
                    "metric": "n_cells",
                    "value": 1000 + i,
                    "threshold": np.nan,
                    "pass": np.nan,
                },
                {
                    "stage": "assignment",
                    "set": set_name,
                    "metric": "n_assigned_ours",
                    "value": 500 + i,
                    "threshold": np.nan,
                    "pass": np.nan,
                },
                {
                    "stage": "assignment",
                    "set": set_name,
                    "metric": "n_assigned_ref",
                    "value": 499 + i,
                    "threshold": np.nan,
                    "pass": np.nan,
                },
            ]
        )
    from scipy import stats as scipy_stats

    pearson_fc, _ = scipy_stats.pearsonr(log2fc_r, log2fc_py)
    spearman_fc, _ = scipy_stats.spearmanr(log2fc_r, log2fc_py)
    for metric, value in [
        ("n_shared_pairs", n),
        ("n_shared_pairs_both_tested", n),
        ("spearman_neglog10p", 0.9),
        ("spearman_log2fc", spearman_fc),
        ("pearson_log2fc", pearson_fc),
        ("median_abs_delta_log2fc", 0.015),
        ("max_abs_delta_log2fc", 0.05),
        ("n_clean_pairs", n - 1),
        ("spearman_neglog10p_clean", 0.95),
        ("bh_agreement_frac", 0.97),
    ]:
        summary_rows.append(
            {
                "stage": "inference",
                "set": "pooled",
                "metric": metric,
                "value": value,
                "threshold": np.nan,
                "pass": np.nan,
            }
        )
    pd.DataFrame(summary_rows).to_csv(
        parity_dir / "parity_summary.tsv", sep="\t", index=False
    )

    efficiency_rows = []
    for i, set_name in enumerate(SETS):
        efficiency_rows.append(
            {
                "step": "assignment",
                "set": set_name,
                "wall_s": 100.0 + i * 10,
                "cpu_s": 150.0 + i * 10,
                "peak_rss_gb": 2.0 + i * 0.1,
                "n_cpus": 2,
            }
        )
    efficiency_rows.extend(
        [
            {
                "step": "inference_total",
                "set": "pooled",
                "wall_s": 600.0,
                "cpu_s": 1200.0,
                "peak_rss_gb": 10.0,
                "n_cpus": 2,
            },
            {
                "step": "per_element_discovery",
                "set": "pooled",
                "wall_s": 64.0,
                "cpu_s": np.nan,
                "peak_rss_gb": np.nan,
                "n_cpus": 2,
            },
            {
                "step": "per_guide_discovery",
                "set": "pooled",
                "wall_s": 76.0,
                "cpu_s": np.nan,
                "peak_rss_gb": np.nan,
                "n_cpus": 2,
            },
            {
                "step": "matched_calibration",
                "set": "pooled",
                "wall_s": 127.0,
                "cpu_s": np.nan,
                "peak_rss_gb": np.nan,
                "n_cpus": 2,
            },
        ]
    )
    pd.DataFrame(efficiency_rows).to_csv(
        parity_dir / "efficiency_pysceptre.tsv", sep="\t", index=False
    )

    # The scatter plots' own saved data (as compare_sceptre_pysceptre.py
    # writes them), kept here so the fallback path (no per_pair_tested.tsv)
    # can be exercised on a second, separate fixture below.
    per_pair[
        [
            "gene_id",
            "intended_target_name",
            "intended_target_chr",
            "intended_target_start",
            "intended_target_end",
            "log2_fc_r",
            "log2_fc_pysceptre",
        ]
    ].to_csv(parity_dir / "plots" / "log2fc_scatter_data.tsv", sep="\t", index=False)
    neglog = per_pair.copy()
    neglog["neglog10p_r"] = -np.log10(neglog["p_value_r"])
    neglog["neglog10p_pysceptre"] = -np.log10(neglog["p_value_pysceptre"])
    neglog[
        [
            "gene_id",
            "intended_target_name",
            "intended_target_chr",
            "intended_target_start",
            "intended_target_end",
            "neglog10p_r",
            "neglog10p_pysceptre",
        ]
    ].to_csv(parity_dir / "plots" / "neglog10p_scatter_data.tsv", sep="\t", index=False)

    return parity_dir


REQUIRED_FILES = [
    "README.md",
    "CONCLUSIONS.txt",
    "tables/assignment_agreement.tsv",
    "tables/inference_agreement.tsv",
    "tables/per_pair_comparison.tsv",
    "tables/efficiency.tsv",
    "plots/assignment_kappa_by_set.png",
    "plots/assignment_kappa_by_set.pdf",
    "plots/log2fc_scatter.png",
    "plots/log2fc_scatter.pdf",
    "plots/neglog10p_scatter.png",
    "plots/neglog10p_scatter.pdf",
    "plots/bh_call_agreement.png",
    "plots/bh_call_agreement.pdf",
    "plots/runtime_by_step.png",
    "plots/runtime_by_step.pdf",
    "plots/peak_memory_by_step.png",
    "plots/peak_memory_by_step.pdf",
]


def test_build_report_produces_every_listed_file(tmp_path):
    parity_dir = write_synthetic_parity_dir(tmp_path)
    trace_path = write_fake_trace(tmp_path / "execution_trace.txt")
    outdir = tmp_path / "shareable_report"

    report.build_report(
        parity_dir=parity_dir,
        reference_trace=trace_path,
        outdir=outdir,
        save_plots=True,
    )

    for rel_path in REQUIRED_FILES:
        full_path = outdir / rel_path
        assert full_path.exists(), f"missing {rel_path}"
        assert full_path.stat().st_size > 0, f"empty {rel_path}"


def test_build_report_tables_have_no_absolute_paths(tmp_path):
    parity_dir = write_synthetic_parity_dir(tmp_path)
    trace_path = write_fake_trace(tmp_path / "execution_trace.txt")
    outdir = tmp_path / "shareable_report"
    report.build_report(
        parity_dir=parity_dir,
        reference_trace=trace_path,
        outdir=outdir,
        save_plots=True,
    )

    readme_text = (outdir / "README.md").read_text()
    conclusions_text = (outdir / "CONCLUSIONS.txt").read_text()
    assert str(parity_dir) not in readme_text
    assert str(parity_dir) not in conclusions_text
    assert str(tmp_path) not in readme_text
    assert str(tmp_path) not in conclusions_text
    # The R container tag should still be recorded (basename only).
    assert "sjiang9-sceptre-igvf-0.2.img" in readme_text


def test_build_report_figures_meet_min_fontsize(tmp_path):
    parity_dir = write_synthetic_parity_dir(tmp_path)
    trace_path = write_fake_trace(tmp_path / "execution_trace.txt")
    outdir = tmp_path / "shareable_report"

    before = set(plt.get_fignums())
    report.build_report(
        parity_dir=parity_dir,
        reference_trace=trace_path,
        outdir=outdir,
        save_plots=False,
    )
    after = set(plt.get_fignums())
    new_figs = [plt.figure(num) for num in after - before]
    assert len(new_figs) >= 6
    for fig in new_figs:
        plot_style.assert_min_fontsize(fig, 14)
    for fig in new_figs:
        plt.close(fig)


def test_build_report_handles_missing_pysceptre_efficiency_file(tmp_path):
    """Smoke scenario: older parity outputs predate efficiency_pysceptre.tsv.

    The builder must not crash; pysceptre rows in efficiency.tsv should be
    present but marked not measured.
    """
    parity_dir = write_synthetic_parity_dir(tmp_path)
    (parity_dir / "efficiency_pysceptre.tsv").unlink()
    trace_path = write_fake_trace(tmp_path / "execution_trace.txt")
    outdir = tmp_path / "shareable_report_no_efficiency"

    report.build_report(
        parity_dir=parity_dir,
        reference_trace=trace_path,
        outdir=outdir,
        save_plots=True,
    )

    efficiency = pd.read_csv(outdir / "tables" / "efficiency.tsv", sep="\t")
    pysceptre_rows = efficiency[efficiency["method"] == "pysceptre"]
    assert len(pysceptre_rows) > 0
    assert (~pysceptre_rows["measured"].astype(bool)).all()
    assert pysceptre_rows["wall_s"].isna().all()
    # R rows should be unaffected and still measured.
    r_rows = efficiency[efficiency["method"] == "R"]
    assert r_rows["measured"].astype(bool).all()


def test_build_report_handles_missing_per_pair_table_via_scatter_fallback(tmp_path):
    """No per_pair_tested.tsv (an even older run): reconstruct from the two
    scatter plots' own *_data.tsv files. p_value is exactly recoverable
    from the saved -log10(p) (10 ** -x), so it is reconstructed and real
    Pearson/Spearman numbers still come out of compute_agreement_metrics;
    q_value is never recoverable, so it stays NaN and the BH heatmap is
    skipped rather than fabricated. Nothing crashes either way.
    """
    parity_dir = write_synthetic_parity_dir(tmp_path)
    (parity_dir / "per_pair_tested.tsv").unlink()
    trace_path = write_fake_trace(tmp_path / "execution_trace.txt")
    outdir = tmp_path / "shareable_report_fallback"

    report.build_report(
        parity_dir=parity_dir,
        reference_trace=trace_path,
        outdir=outdir,
        save_plots=True,
    )

    per_pair = pd.read_csv(outdir / "tables" / "per_pair_comparison.tsv", sep="\t")
    assert len(per_pair) > 0
    assert per_pair["p_value_r"].notna().all()
    assert per_pair["q_value_r"].isna().all()
    inference_agreement = pd.read_csv(
        outdir / "tables" / "inference_agreement.tsv", sep="\t"
    )
    assert not np.isnan(inference_agreement["pearson_log2fc"].iloc[0])
    assert np.isnan(inference_agreement["bh_agreement_frac"].iloc[0])
    assert (outdir / "plots" / "log2fc_scatter.png").exists()
    assert (outdir / "plots" / "neglog10p_scatter.png").exists()
    assert not (outdir / "plots" / "bh_call_agreement.png").exists()


# ---------------------------------------------------------------------------
# Regression / coverage tests: metrics, meta rows, bar edges
# ---------------------------------------------------------------------------


def test_load_parity_summary_mixed_dtype_value_column_regression(tmp_path):
    """Regression test for the bug caught during the original smoke check:
    pandas infers one dtype for the whole long-format "value" column, so a
    single non-numeric entry anywhere in the file (here, "subsampled"
    stored as the string "True") makes every entry in that column,
    including genuinely numeric ones, come back as a Python string -- which
    must not leak into a downstream table as an unrounded or unparsed
    string.
    """
    summary_path = tmp_path / "parity_summary.tsv"
    pd.DataFrame(
        [
            {
                "stage": "assignment",
                "set": "SETA",
                "metric": "kappa",
                "value": 0.8896967482645234,
                "threshold": 0.95,
                "pass": True,
            },
            {
                "stage": "assignment",
                "set": "SETA",
                "metric": "subsampled",
                "value": True,
                "threshold": np.nan,
                "pass": np.nan,
            },
            {
                "stage": "assignment",
                "set": "SETA",
                "metric": "n_cells",
                "value": 1000,
                "threshold": np.nan,
                "pass": np.nan,
            },
        ]
    ).to_csv(summary_path, sep="\t", index=False)

    summary = report.load_parity_summary(summary_path)
    # Confirms the regression trigger actually fired here (pandas really
    # did read "value" as strings), not that this file happened to dodge
    # the mixed-dtype column.
    assert summary["value"].dtype == object

    table = report.build_assignment_agreement_table(summary)
    assert table["kappa"].iloc[0] == pytest.approx(0.8896967482645234)
    assert table["n_cells"].iloc[0] == pytest.approx(1000.0)

    # _fmt (used by CONCLUSIONS.txt/README) must round this, not echo the
    # raw unrounded string a bare str(value) would have produced.
    assert report._fmt(table["kappa"].iloc[0]) == "0.890"


def test_inference_agreement_computed_from_per_pair_even_when_summary_lacks_metric(
    tmp_path,
):
    """Every agreement metric is computed
    from the per-pair table itself, not re-read from parity_summary.tsv, so
    this table can never silently disagree with what the scatter plot
    itself annotates -- exactly the scenario the original bug report found
    (an older compare_sceptre_pysceptre.py run whose parity_summary.tsv
    predates the round-2 metrics, including pearson_log2fc).
    """
    parity_dir = write_synthetic_parity_dir(tmp_path)
    summary_path = parity_dir / "parity_summary.tsv"
    summary = pd.read_csv(summary_path, sep="\t")
    summary = summary[summary["metric"] != "pearson_log2fc"]
    summary.to_csv(summary_path, sep="\t", index=False)

    trace_path = write_fake_trace(tmp_path / "execution_trace.txt")
    outdir = tmp_path / "shareable_report_missing_pearson_metric"
    report.build_report(
        parity_dir=parity_dir,
        reference_trace=trace_path,
        outdir=outdir,
        save_plots=False,
    )

    inference_agreement = pd.read_csv(
        outdir / "tables" / "inference_agreement.tsv", sep="\t"
    )
    pearson_from_table = inference_agreement["pearson_log2fc"].iloc[0]
    assert not np.isnan(pearson_from_table)

    per_pair = pd.read_csv(parity_dir / "per_pair_tested.tsv", sep="\t")
    expected_pearson, _ = stats.pearsonr(
        per_pair["log2_fc_r"], per_pair["log2_fc_pysceptre"]
    )
    assert pearson_from_table == pytest.approx(expected_pearson)

    readme = (outdir / "README.md").read_text()
    assert f"{expected_pearson:.3f}" in readme


def test_inference_agreement_logs_cross_check_mismatch(tmp_path, capsys):
    """A parity_summary.tsv metric that disagrees with the per-pair
    computation by more than 1e-6 is logged as a warning, and the per-pair
    computation (not the stale summary value) is what ends up reported.
    """
    parity_dir = write_synthetic_parity_dir(tmp_path)
    summary_path = parity_dir / "parity_summary.tsv"
    summary = pd.read_csv(summary_path, sep="\t")
    summary.loc[summary["metric"] == "pearson_log2fc", "value"] = 0.123456
    summary.to_csv(summary_path, sep="\t", index=False)

    per_pair = pd.read_csv(parity_dir / "per_pair_tested.tsv", sep="\t")
    per_pair["neglog10p_r"] = -np.log10(per_pair["p_value_r"])
    per_pair["neglog10p_pysceptre"] = -np.log10(per_pair["p_value_pysceptre"])
    per_pair["delta_log2fc"] = per_pair["log2_fc_pysceptre"] - per_pair["log2_fc_r"]

    table = report.build_inference_agreement_table(
        report.load_parity_summary(summary_path), per_pair
    )
    captured = capsys.readouterr()
    assert "cross-check" in captured.out
    assert table["pearson_log2fc"].iloc[0] != pytest.approx(0.123456)


def test_describe_reference_formula_known_values():
    assert "sceptre's auto formula" in report.describe_reference_formula(
        {"reference_formula": "sceptre_auto"}
    )
    assert "pipeline's own covariate formula" in report.describe_reference_formula(
        {"reference_formula": "pipeline"}
    )


def test_describe_reference_formula_not_recorded_when_missing():
    assert "not recorded" in report.describe_reference_formula({})


def test_build_report_states_reference_formula_when_recorded(tmp_path):
    """The reference formula is stated when the parity run recorded it."""
    parity_dir = write_synthetic_parity_dir(tmp_path)
    summary_path = parity_dir / "parity_summary.tsv"
    summary = pd.read_csv(summary_path, sep="\t")
    meta_rows = pd.DataFrame(
        [
            {
                "stage": "meta",
                "set": "run",
                "metric": "reference_formula",
                "value": "sceptre_auto",
                "threshold": np.nan,
                "pass": np.nan,
            },
            {
                "stage": "meta",
                "set": "run",
                "metric": "pysceptre_version",
                "value": "0.6.0",
                "threshold": np.nan,
                "pass": np.nan,
            },
            {
                "stage": "meta",
                "set": "run",
                "metric": "pysceptre_commit",
                "value": "deadbeef1234",
                "threshold": np.nan,
                "pass": np.nan,
            },
            {
                "stage": "meta",
                "set": "run",
                "metric": "n_jobs",
                "value": "4",
                "threshold": np.nan,
                "pass": np.nan,
            },
        ]
    )
    pd.concat([summary, meta_rows], ignore_index=True).to_csv(
        summary_path, sep="\t", index=False
    )

    trace_path = write_fake_trace(tmp_path / "execution_trace.txt")
    outdir = tmp_path / "shareable_report_with_meta"
    report.build_report(
        parity_dir=parity_dir,
        reference_trace=trace_path,
        outdir=outdir,
        save_plots=False,
    )

    readme = (outdir / "README.md").read_text()
    assert "sceptre's auto formula" in readme
    assert "0.6.0" in readme
    assert "deadbeef1234" in readme
    assert "pysceptre `--n-jobs` for this parity run: 4" in readme


def test_build_report_states_reference_formula_not_recorded_when_meta_absent(
    tmp_path,
):
    """ "Not recorded" is stated when the parity run did not record it -- the default
    synthetic fixture has no "meta" rows, matching an older parity run.
    """
    parity_dir = write_synthetic_parity_dir(tmp_path)
    trace_path = write_fake_trace(tmp_path / "execution_trace.txt")
    outdir = tmp_path / "shareable_report_without_meta"
    report.build_report(
        parity_dir=parity_dir,
        reference_trace=trace_path,
        outdir=outdir,
        save_plots=False,
    )

    readme = (outdir / "README.md").read_text()
    assert "not recorded" in readme


def test_bar_edge_kwargs_applied_to_light_r_bars(tmp_path):
    """The R ("#CCCCCC") bars in the
    runtime/peak-memory grouped bar charts get a visible mid-gray edge.
    """
    aligned_df = pd.DataFrame(
        [
            {
                "comparison": "Guide assignment, total",
                "R_wall_s": 100.0,
                "R_applicable": True,
                "R_measured": True,
                "pysceptre_wall_s": 50.0,
                "pysceptre_applicable": True,
                "pysceptre_measured": True,
            }
        ]
    )
    fig = report.plot_runtime_by_step(aligned_df, tmp_path, save=False)
    ax = fig.axes[0]
    r_bars = [
        patch for patch in ax.patches if patch.get_facecolor()[:3] == (0.8, 0.8, 0.8)
    ]
    assert r_bars, "expected at least one light-gray (#CCCCCC) bar"
    for bar in r_bars:
        assert bar.get_linewidth() > 0
    plt.close(fig)


# ---------------------------------------------------------------------------
# One shared agreement-metric function
# ---------------------------------------------------------------------------


def test_report_shares_the_literal_compute_agreement_metrics_function():
    """build_comparison_report.py must import compare_sceptre_pysceptre's
    compute_agreement_metrics, not reimplement it.

    Checked by the function's own origin file rather than an ``is``
    identity comparison against a second, independently
    ``spec_from_file_location``-loaded module instance: this test file and
    test_compare_sceptre_pysceptre.py each load compare_sceptre_pysceptre.py
    under the same module name via that mechanism, and whichever runs
    first in a given pytest session "wins" sys.modules, so an identity
    check across two such loads is a harness artifact, not a meaningful
    assertion about the production import in build_comparison_report.py.
    """
    source_file = Path(inspect.getfile(report.compute_agreement_metrics)).resolve()
    assert (
        source_file == Path(__file__).resolve().parent / "compare_sceptre_pysceptre.py"
    )


def test_report_inference_agreement_matches_compare_sceptre_pysceptre_computation(
    tmp_path,
):
    """The report's inference_agreement.tsv must equal, metric for metric,
    what compute_agreement_metrics computes on the identical per-pair data
    -- not an approximation, since both now call the literal same function:
    ``report.compute_agreement_metrics`` *is*
    compare_sceptre_pysceptre.py's function (see the test above), so this
    calls it directly rather than via a second, separately-loaded module
    instance.
    """
    parity_dir = write_synthetic_parity_dir(tmp_path)
    trace_path = write_fake_trace(tmp_path / "execution_trace.txt")
    outdir = tmp_path / "shareable_report_agreement_parity"

    report.build_report(
        parity_dir=parity_dir,
        reference_trace=trace_path,
        outdir=outdir,
        save_plots=False,
    )

    per_pair = pd.read_csv(parity_dir / "per_pair_tested.tsv", sep="\t")
    expected = report.compute_agreement_metrics(per_pair)

    inference_agreement = pd.read_csv(
        outdir / "tables" / "inference_agreement.tsv", sep="\t"
    )
    row = inference_agreement.iloc[0]
    assert row["n_shared_pairs_both_tested"] == expected["n_tested"]
    for metric in (
        "pearson_log2fc",
        "spearman_log2fc",
        "spearman_neglog10p",
        "spearman_neglog10p_clean",
        "median_abs_delta_log2fc",
        "max_abs_delta_log2fc",
        "n_clean_pairs",
        "bh_agreement_frac",
        "bh_both_significant",
        "bh_only_pysceptre_significant",
        "bh_only_r_significant",
        "bh_neither_significant",
    ):
        assert row[metric] == pytest.approx(expected[metric]), metric


# ---------------------------------------------------------------------------
# Report formatting: labels, row naming, ratio columns
# ---------------------------------------------------------------------------


def test_format_wall_seconds_no_scientific_notation():
    assert report.format_wall_seconds(816.0) == "816"
    assert report.format_wall_seconds(1135.0) == "1,135"
    assert "e+" not in report.format_wall_seconds(816.0)
    assert "e+" not in report.format_wall_seconds(1135.0)


def test_format_memory_gb_one_decimal_with_unit():
    assert report.format_memory_gb(65.3) == "65.3 GB"
    assert "e+" not in report.format_memory_gb(65.3)


def _all_text(fig):
    import matplotlib.text as mtext

    return [t.get_text() for t in fig.findobj(mtext.Text) if t.get_text().strip()]


def _has_separator_dash(text: str) -> bool:
    """True if ``text`` uses "-" as a word separator/compound rather than a
    math minus sign or the standard "-log10" notation. A "-" immediately
    followed by a digit (a negative number, e.g. an axis tick "-1.5") or
    starting "-log10" is not a separator and is allowed.
    """
    for match in re.finditer("-", text):
        idx = match.start()
        if text[idx:].startswith("-log10"):
            continue
        next_char = text[idx + 1] if idx + 1 < len(text) else ""
        if next_char.isdigit():
            continue
        return True
    return False


def test_generated_figures_have_no_scientific_notation_or_separator_dashes(tmp_path):
    """Covers polish-round items 1 and 3 across every figure build_report
    generates: no "e+" (scientific notation) in any rendered text, and no
    "-" used as a separator/compound in any title/axis label/legend/tick
    label (negative-number minus signs and "-log10" are exempted).
    """
    parity_dir = write_synthetic_parity_dir(tmp_path)
    trace_path = write_fake_trace(tmp_path / "execution_trace.txt")
    outdir = tmp_path / "shareable_report_polish"
    result = report.build_report(
        parity_dir=parity_dir,
        reference_trace=trace_path,
        outdir=outdir,
        save_plots=False,
    )
    for fig in result["figures"]:
        for text in _all_text(fig):
            assert "e+" not in text, text
            assert not _has_separator_dash(text), text


def test_runtime_alignment_row_labels_split_discovery_and_total():
    """No collapsed "Discovery / inference,
    total" row; discovery-only and total-inference comparisons are named
    and scoped separately, with no slash anywhere in a label.
    """
    labels = [label for label, _, _ in report.RUNTIME_ALIGNMENT]
    assert "Discovery, per element and per guide" in labels
    assert "Inference step, total" in labels
    assert "Matched calibration (pysceptre only)" in labels
    assert not any("/" in label for label in labels)

    by_label = {label: (r, py) for label, r, py in report.RUNTIME_ALIGNMENT}
    assert by_label["Discovery, per element and per guide"] == (
        "inference_sceptre_total",
        "discovery",
    )
    assert by_label["Inference step, total"] == (
        "inference_sceptre_total",
        "inference_total",
    )


def test_efficiency_table_has_speedup_ratio_columns(tmp_path):
    """tables/efficiency.tsv carries
    R-over-pysceptre wall-time and peak-memory ratio columns, populated on
    the comparable rows.
    """
    parity_dir = write_synthetic_parity_dir(tmp_path)
    trace_path = write_fake_trace(tmp_path / "execution_trace.txt")
    outdir = tmp_path / "shareable_report_ratios"
    report.build_report(
        parity_dir=parity_dir,
        reference_trace=trace_path,
        outdir=outdir,
        save_plots=False,
    )
    efficiency = pd.read_csv(outdir / "tables" / "efficiency.tsv", sep="\t")
    assert report.RATIO_WALL_COLUMN in efficiency.columns
    assert report.RATIO_MEMORY_COLUMN in efficiency.columns

    assignment_total = efficiency[
        (efficiency["method"] == "pysceptre")
        & (efficiency["step"] == "assignment_total")
    ].iloc[0]
    r_total = efficiency[
        (efficiency["method"] == "R")
        & (efficiency["step"] == "guide_assignment_sceptre_total")
    ].iloc[0]
    assert not np.isnan(assignment_total[report.RATIO_WALL_COLUMN])
    assert assignment_total[report.RATIO_WALL_COLUMN] == pytest.approx(
        r_total[report.RATIO_WALL_COLUMN]
    )
    assert assignment_total[report.RATIO_WALL_COLUMN] == pytest.approx(
        r_total["wall_s"] / assignment_total["wall_s"]
    )

    # The R step shared by two comparisons (discovery and total inference)
    # must stay NaN -- a single ratio on that row would misrepresent one
    # of the two comparisons.
    r_inference_total = efficiency[
        (efficiency["method"] == "R")
        & (efficiency["step"] == "inference_sceptre_total")
    ].iloc[0]
    assert np.isnan(r_inference_total[report.RATIO_WALL_COLUMN])
    # Its two pysceptre counterparts are each unambiguous and do get a ratio.
    for step in ("discovery", "inference_total"):
        py_row = efficiency[
            (efficiency["method"] == "pysceptre") & (efficiency["step"] == step)
        ].iloc[0]
        assert not np.isnan(py_row[report.RATIO_WALL_COLUMN]), step


def test_conclusions_has_runtime_and_memory_section_with_caveat(tmp_path):
    parity_dir = write_synthetic_parity_dir(tmp_path)
    trace_path = write_fake_trace(tmp_path / "execution_trace.txt")
    outdir = tmp_path / "shareable_report_conclusions_speedup"
    report.build_report(
        parity_dir=parity_dir,
        reference_trace=trace_path,
        outdir=outdir,
        save_plots=False,
    )
    conclusions = (outdir / "CONCLUSIONS.txt").read_text()
    assert "RUNTIME AND MEMORY" in conclusions
    assert "Guide assignment, total:" in conclusions
    assert "different nodes" in conclusions
