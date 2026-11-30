#!/usr/bin/env python
"""Sweep INFERENCE_COV_* covariate designs and recommend one by NTC calibration.

For each row of a designs TSV (``assets/covariate_sweep_designs.tsv``), this
materializes the covariates that row's ``INFERENCE_COV_*`` values would
produce on a fresh copy of the input MuData (``inference_covariates.
materialize_shared_covariates``, via the same ``--cov-*`` conversion
``bin/prepare_inference.py``'s CLI uses: ``covariate_config_from_flags``), then
runs ``bin/inference_pysceptre.py --calibration-only`` -- cellwise QC and
matched negative-control calibration, never discovery -- on that design.

The recommendation is read off NTC calibration alone, never off a discovery
result, so it cannot be p-hacked by picking whichever design turns up the most
hits:

    among designs with ``n_bh_rejections == 0`` and
    ``abs(lambda_gc - 1) <= 0.1`` and ``frac_p_lt_0.05 <= 0.075``, pick the one
    with the fewest design columns; ties broken by the smaller
    ``abs(lambda_gc - 1)``. If no design qualifies, recommend none and say so.

Writes, under ``--outdir``:

- ``<design>/`` -- one ``inference_pysceptre.py --calibration-only`` run per
  design (its own ``calibration_matched.tsv``, ``calibration_summary.tsv``,
  ``inference_summary.tsv``).
- ``covariate_sweep_summary.tsv`` -- one row per design: ``design``,
  ``description``, ``status`` (``ok`` or ``failed``), ``error`` (the
  exception message of a failed design, else empty), ``n_design_columns``,
  ``n_calibration_pairs``, ``lambda_gc``, ``frac_p_lt_0.05``,
  ``n_bh_rejections``, ``ks_statistic``, ``ks_p_value``, ``recommended``.
  A design that fails (e.g. it names ``INFERENCE_COV_CUSTOM`` columns the
  MuData lacks) is recorded with NaN metrics and never recommended; the
  other designs still run.
- ``covariate_sweep_qq.png``/``.pdf``/``_data.tsv`` -- one QQ panel per
  design that ran.
- ``recommended_config.txt`` -- the recommended design's ``INFERENCE_COV_*``
  lines, ready to paste into a Nextflow config's ``params {}`` block; a
  comment if no design qualifies.

See "Choosing inference covariates" in ``docs/inference.md`` for a worked
example and how to read the summary.
"""

from __future__ import annotations

import argparse
import json
import traceback
from pathlib import Path

import inference_pysceptre as ip
import matplotlib.pyplot as plt
import mudata as mu
import numpy as np
import pandas as pd
from inference_covariates import (
    ensure_inference_covariates,
    materialize_shared_covariates,
)
from plot_style import qq_points, save_figure, set_style
from prepare_inference import (
    _normalize_pairs_schema,
    build_pairs_to_test,
    covariate_config_from_flags,
)
from scipy.stats import kstest

DESIGN_COV_COLUMNS = [
    "INFERENCE_COV_MITOCHONDRIAL",
    "INFERENCE_COV_BATCH",
    "INFERENCE_COV_RIBOSOMAL",
    "INFERENCE_COV_DETECTED_GENES",
    "INFERENCE_COV_GUIDE_COUNT",
    "INFERENCE_COV_GUIDE_UMIS",
]
REQUIRED_DESIGN_COLUMNS = [
    "design",
    "description",
    *DESIGN_COV_COLUMNS,
    "INFERENCE_COV_CUSTOM",
]

# Recommendation rule: NTC calibration only, never discovery, so the chosen
# design cannot be p-hacked by whichever one finds more hits.
LAMBDA_GC_TOLERANCE = 0.1
MAX_FRAC_P_LT_0_05 = 0.075
STATUS_OK = "ok"
STATUS_FAILED = "failed"
METRIC_COLUMNS = [
    "n_design_columns",
    "n_calibration_pairs",
    "lambda_gc",
    "frac_p_lt_0.05",
    "n_bh_rejections",
    "ks_statistic",
    "ks_p_value",
]


def covariate_config_from_design_row(row: pd.Series) -> dict:
    """The ``materialize_shared_covariates`` config for one designs-TSV row.

    Reuses ``prepare_inference.covariate_config_from_flags`` -- the same
    conversion the pipeline's CLI applies to ``INFERENCE_COV_*`` -- so a row
    here produces exactly the config a Nextflow run with those parameter
    values would.
    """
    return covariate_config_from_flags(
        mito=str(row["INFERENCE_COV_MITOCHONDRIAL"]),
        batch=str(row["INFERENCE_COV_BATCH"]),
        ribo=str(row["INFERENCE_COV_RIBOSOMAL"]),
        detected_genes=str(row["INFERENCE_COV_DETECTED_GENES"]),
        guide_count=str(row["INFERENCE_COV_GUIDE_COUNT"]),
        guide_umis=str(row["INFERENCE_COV_GUIDE_UMIS"]),
        custom=str(row["INFERENCE_COV_CUSTOM"]),
    )


def recommended_config_lines(row: pd.Series) -> list[str]:
    """``INFERENCE_COV_*`` lines for a designs-TSV row, as pasted into a config."""
    lines = [f"{col} = {str(row[col]).lower()}" for col in DESIGN_COV_COLUMNS]
    lines.append(f"INFERENCE_COV_CUSTOM = '{row['INFERENCE_COV_CUSTOM']}'")
    return lines


def recommend_design(summary: pd.DataFrame) -> str | None:
    """Apply the recommendation rule to a ``covariate_sweep_summary`` frame.

    Returns the recommended design's name, or ``None`` if none qualifies.
    Selection uses NTC calibration columns only (``n_bh_rejections``,
    ``lambda_gc``, ``frac_p_lt_0.05``); it never looks at a discovery result.
    Designs whose ``status`` is not ``ok`` (they failed to run) never qualify.
    """
    ran = (
        summary["status"] == STATUS_OK
        if "status" in summary.columns
        else pd.Series(True, index=summary.index)
    )
    qualifying = summary.loc[
        ran
        & (summary["n_bh_rejections"] == 0)
        & ((summary["lambda_gc"] - 1).abs() <= LAMBDA_GC_TOLERANCE)
        & (summary["frac_p_lt_0.05"] <= MAX_FRAC_P_LT_0_05)
    ].copy()
    if qualifying.empty:
        return None
    qualifying["_abs_lambda_gc_delta"] = (qualifying["lambda_gc"] - 1).abs()
    qualifying = qualifying.sort_values(["n_design_columns", "_abs_lambda_gc_delta"])
    return str(qualifying.iloc[0]["design"])


def run_one_design(
    *,
    base_mdata,
    pairs_to_test: pd.DataFrame,
    design_row: pd.Series,
    mode: dict,
    outdir: Path,
    n_jobs: int,
    extra_calibration_flags: list[str],
) -> tuple[dict, pd.DataFrame]:
    """Materialize one design's covariates and run ``--calibration-only`` on them.

    Returns the ``covariate_sweep_summary`` row (without ``recommended``, added
    once every design has run) and the design's ``calibration_matched`` frame
    (for the combined QQ figure).
    """
    design_name = str(design_row["design"])
    design_outdir = outdir / design_name
    design_outdir.mkdir(parents=True, exist_ok=True)

    # A fresh copy per design: materialize_shared_covariates replaces obs in
    # place, so every design must start from the same unmodified MuData.
    design_mdata = base_mdata.copy()
    design_mdata.uns["pairs_to_test"] = pairs_to_test
    config = covariate_config_from_design_row(design_row)
    materialize_shared_covariates(design_mdata, config=config)

    mudata_path = design_outdir / "covariate_design_input.h5mu"
    design_mdata.write(mudata_path)
    mode_path = design_outdir / "inference_mode.json"
    mode_path.write_text(json.dumps(mode))

    argv = [
        str(mudata_path),
        "--mode-json",
        str(mode_path),
        "--outdir",
        str(design_outdir),
        "--n-jobs",
        str(n_jobs),
        *extra_calibration_flags,
        "--calibration-only",
        "true",
    ]
    rc = ip.main(argv)
    if rc != 0:
        raise RuntimeError(
            f"inference_pysceptre.py --calibration-only failed for design {design_name!r}"
        )

    calib = pd.read_csv(design_outdir / "calibration_summary.tsv", sep="\t").iloc[0]
    matched = pd.read_csv(design_outdir / "calibration_matched.tsv", sep="\t")
    inf_summary = pd.read_csv(design_outdir / "inference_summary.tsv", sep="\t").iloc[0]

    # design_names always starts with "intercept"; the covariate terms are
    # everything after it.
    design_terms = str(inf_summary["design"]).split(" + ")
    n_design_columns = max(len(design_terms) - 1, 0)

    p = matched["p_value"].to_numpy(dtype=float)
    p_finite = p[np.isfinite(p)]
    if p_finite.size >= 2:
        ks_statistic, ks_p_value = kstest(p_finite, "uniform")
    else:
        ks_statistic, ks_p_value = float("nan"), float("nan")

    row = {
        "design": design_name,
        "description": str(design_row["description"]),
        "status": STATUS_OK,
        "error": "",
        "n_design_columns": n_design_columns,
        "n_calibration_pairs": int(calib["n_pairs"]),
        "lambda_gc": float(calib["lambda_gc"]),
        "frac_p_lt_0.05": float(calib["frac_p_lt_0.05"]),
        "n_bh_rejections": int(calib["n_bh_rejections"]),
        "ks_statistic": float(ks_statistic),
        "ks_p_value": float(ks_p_value),
    }
    return row, matched


def plot_covariate_sweep_qq(
    matched_by_design: dict[str, pd.DataFrame],
    summary: pd.DataFrame,
    outdir: Path,
    save: bool = True,
):
    """One QQ panel per design: Beta 95% band "lightgray", points "gray", y=x black."""
    set_style()
    designs = list(matched_by_design)
    n = max(len(designs), 1)
    fig, axes = plt.subplots(1, n, figsize=(4.2 * n, 4.5), squeeze=False)
    axes = axes[0]
    data_rows = []
    lambda_by_design = summary.set_index("design")["lambda_gc"]

    for ax, design in zip(axes, designs):
        p_value = matched_by_design[design]["p_value"].to_numpy(dtype=float)
        qq = qq_points(p_value)
        lambda_gc = lambda_by_design.get(design, float("nan"))
        if qq.empty:
            ax.text(
                0.5,
                0.5,
                "no calibration pairs",
                ha="center",
                va="center",
                transform=ax.transAxes,
            )
            ax.set_xticks([])
            ax.set_yticks([])
        else:
            ax.fill_between(qq["expected"], qq["lower"], qq["upper"], color="lightgray")
            ax.scatter(qq["expected"], qq["observed"], s=10, color="gray", alpha=0.7)
            ax.plot([0, 1], [0, 1], color="black", lw=1)
            ax.text(
                0.02, 0.98, f"n={len(qq)}", transform=ax.transAxes, ha="left", va="top"
            )
            data_rows.append(qq.assign(design=design))
        ax.set_xlabel("Expected p")
        ax.set_ylabel("Observed p")
        ax.set_title(f"{design}, lambda_GC={lambda_gc:.2f}")

    fig.tight_layout()
    data = (
        pd.concat(data_rows, ignore_index=True)
        if data_rows
        else pd.DataFrame(columns=["expected", "observed", "lower", "upper", "design"])
    )
    path = save_figure(fig, outdir, "covariate_sweep_qq", data, save)
    return fig, path


def write_recommended_config(
    outdir: Path, designs: pd.DataFrame, recommended: str | None, summary: pd.DataFrame
) -> Path:
    path = outdir / "recommended_config.txt"
    if recommended is None:
        path.write_text(
            "# No swept design satisfied the NTC calibration recommendation rule\n"
            "# (n_bh_rejections == 0, abs(lambda_gc - 1) <= "
            f"{LAMBDA_GC_TOLERANCE}, frac_p_lt_0.05 <= {MAX_FRAC_P_LT_0_05}).\n"
            "# Review covariate_sweep_summary.tsv and covariate_sweep_qq.png before "
            "choosing a design by hand.\n"
        )
        return path
    row = designs.loc[designs["design"] == recommended].iloc[0]
    metrics = summary.loc[summary["design"] == recommended].iloc[0]
    metrics_line = (
        f"# lambda_gc={metrics['lambda_gc']:.3f}, "
        f"frac_p_lt_0.05={metrics['frac_p_lt_0.05']:.3f}, "
        f"n_bh_rejections={int(metrics['n_bh_rejections'])}, "
        f"n_design_columns={int(metrics['n_design_columns'])}"
    )
    lines = [
        f"# Recommended design: {recommended} ({row['description']})",
        metrics_line,
        *recommended_config_lines(row),
        "",
    ]
    path.write_text("\n".join(lines))
    return path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "mudata",
        help="preinference_mudata.h5mu (ANALYSIS_mode='checkpoint') or "
        "mudata_inference_input.h5mu; must already carry guide.layers['guide_assignment']",
    )
    parser.add_argument(
        "--pairs",
        required=True,
        help="predefined pairs CSV (guide_id, gene_name, intended_target_name, pair_type)",
    )
    parser.add_argument(
        "--designs",
        required=True,
        help="covariate_sweep_designs.tsv (or a subset of it)",
    )
    parser.add_argument(
        "--mode-json",
        required=True,
        help="inference_mode.json from resolve_inference_mode",
    )
    parser.add_argument("--outdir", default="covariate_sweep")
    parser.add_argument("--n-jobs", type=int, default=1)
    parser.add_argument(
        "--save-plots",
        default="true",
        choices=("true", "false"),
        help="mainly for tests",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args, extra_calibration_flags = parser.parse_known_args(argv)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    designs = pd.read_csv(args.designs, sep="\t", dtype=str)
    missing = [c for c in REQUIRED_DESIGN_COLUMNS if c not in designs.columns]
    if missing:
        raise ValueError(f"{args.designs} is missing required columns: {missing}")

    mode = json.loads(Path(args.mode_json).read_text())

    print(f"Reading {args.mudata}...", flush=True)
    base_mdata = mu.read_h5mu(args.mudata)
    if "gene" not in base_mdata.mod or "guide" not in base_mdata.mod:
        raise KeyError("Mudata file is missing 'gene' or 'guide' modality.")
    if "guide_assignment" not in base_mdata.mod["guide"].layers:
        raise ValueError(
            "guide modality is missing the 'guide_assignment' layer; a covariate "
            "sweep needs assigned guides, same as inference_pysceptre.py"
        )
    # Idempotent; guards a user-supplied MuData that skipped mudata_concat.py.
    ensure_inference_covariates(base_mdata)

    guide_inference_df = _normalize_pairs_schema(pd.read_csv(args.pairs))
    pairs_to_test = build_pairs_to_test(guide_inference_df, base_mdata)

    summary_rows = []
    matched_by_design = {}
    for _, design_row in designs.iterrows():
        print(f"=== design {design_row['design']!r} ===", flush=True)
        # One design's failure (e.g. custom covariate columns this MuData
        # lacks) must not discard the designs that already ran.
        try:
            row, matched = run_one_design(
                base_mdata=base_mdata,
                pairs_to_test=pairs_to_test,
                design_row=design_row,
                mode=mode,
                outdir=outdir,
                n_jobs=args.n_jobs,
                extra_calibration_flags=list(extra_calibration_flags),
            )
        except Exception as exc:  # noqa: BLE001 -- recorded per design, see above
            traceback.print_exc()
            error = f"{type(exc).__name__}: {exc}"
            print(f"design {design_row['design']!r} failed: {error}", flush=True)
            row = {
                "design": str(design_row["design"]),
                "description": str(design_row["description"]),
                "status": STATUS_FAILED,
                "error": error,
                **{col: float("nan") for col in METRIC_COLUMNS},
            }
        else:
            matched_by_design[design_row["design"]] = matched
        summary_rows.append(row)

    summary = pd.DataFrame(summary_rows)
    recommended = recommend_design(summary)
    summary["recommended"] = summary["design"] == recommended
    summary.to_csv(outdir / "covariate_sweep_summary.tsv", sep="\t", index=False)

    save_plots = args.save_plots == "true"
    plot_covariate_sweep_qq(matched_by_design, summary, outdir, save=save_plots)

    config_path = write_recommended_config(outdir, designs, recommended, summary)
    if recommended is None:
        print(
            "No design satisfied the NTC calibration recommendation rule.", flush=True
        )
    else:
        print(f"Recommended design: {recommended}", flush=True)
    print(f"Wrote {config_path}", flush=True)
    n_failed = int((summary["status"] == STATUS_FAILED).sum())
    if n_failed:
        print(
            f"{n_failed} of {len(summary)} design(s) failed; see the status/error "
            "columns of covariate_sweep_summary.tsv",
            flush=True,
        )
    if n_failed == len(summary):
        print("Every design failed.", flush=True)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
