#!/usr/bin/env python
"""Build a shareable, self-contained R SCEPTRE versus pysceptre comparison report.

Reads the outputs of ``compare_sceptre_pysceptre.py`` (``parity_summary.tsv``,
the optional ``per_pair_tested.tsv`` and ``efficiency_pysceptre.tsv``, and the
scatter plots' own ``*_data.tsv`` as a fallback) plus a Nextflow
``pipeline_info/execution_trace.txt`` from the reference R SCEPTRE run, and
writes one self-contained folder under ``--outdir``:

    README.md              what was compared, versions, how to read every file
    CONCLUSIONS.txt         templated findings/limitations/next steps
    tables/
      assignment_agreement.tsv
      inference_agreement.tsv
      per_pair_comparison.tsv
      efficiency.tsv
    plots/
      assignment_kappa_by_set.{png,pdf}, _data.tsv
      log2fc_scatter.{png,pdf}, _data.tsv
      neglog10p_scatter.{png,pdf}, _data.tsv
      bh_call_agreement.{png,pdf}, _data.tsv
      runtime_by_step.{png,pdf}, _data.tsv
      peak_memory_by_step.{png,pdf}, _data.tsv

Every table and plot is relative to the written folder; nothing here writes
an absolute filesystem path into README.md or CONCLUSIONS.txt. The folder is
meant to be copied/shared as-is (``--outdir`` is typically on Oak, outside
this repository).

This script never re-runs any parity check itself; it is read-only on
``--parity-dir`` and ``--reference-trace``.
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
BIN_DIR = REPO_ROOT / "bin"
VALIDATION_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(BIN_DIR))
sys.path.insert(0, str(VALIDATION_DIR))

# Shared with compare_inference()'s own gating math:
# before this, the two scripts separately reimplemented the same
# Pearson/Spearman/BH-agreement metrics with a subtly different BH
# definition, so this report could print a different "BH agreement" number
# than the one compare_sceptre_pysceptre.py's own gate had decided on.
# get_pysceptre_version_info is shared for the same reason it was
# duplicated before: one copy, imported.
from compare_sceptre_pysceptre import (
    compute_agreement_metrics,
    get_pysceptre_version_info,
)

P_FLOOR = 1e-300

ELEMENT_KEY_COLUMNS = [
    "gene_id",
    "intended_target_name",
    "intended_target_chr",
    "intended_target_start",
    "intended_target_end",
]

PER_PAIR_COLUMNS = ELEMENT_KEY_COLUMNS + [
    "log2_fc_r",
    "log2_fc_pysceptre",
    "delta_log2fc",
    "p_value_r",
    "p_value_pysceptre",
    "q_value_r",
    "q_value_pysceptre",
    "neglog10p_r",
    "neglog10p_pysceptre",
]

# R trace step (Nextflow process base name) -> pysceptre efficiency_pysceptre.tsv
# step(s) it is comparable in scope to. None on the pysceptre side means a
# pysceptre-only row (listed, but never plotted against an R bar that does
# not exist). Order controls display order in the runtime/memory plots.
RUNTIME_ALIGNMENT = [
    ("Guide assignment, total", "guide_assignment_sceptre_total", "assignment_total"),
    (
        "Guide assignment, median per set",
        "guide_assignment_sceptre_median",
        "assignment_median",
    ),
    # R's inference_sceptre step only ever did per-element + per-guide
    # discovery (no calibration), so its one measured wall time (816 s on
    # the reference run) is the right R-side number for *both* rows below
    # -- but the two rows compare it to two different pysceptre
    # denominators (discovery-only vs the whole inference subprocess
    # including calibration), so they must not be collapsed into one
    # ambiguous "Discovery / inference, total" row.
    (
        "Discovery, per element and per guide",
        "inference_sceptre_total",
        "discovery",
    ),
    ("Inference step, total", "inference_sceptre_total", "inference_total"),
    ("Matched calibration (pysceptre only)", None, "calibration"),
]

R_STEP_NAMES = [
    "guide_assignment_sceptre",
    "inference_sceptre",
    "sceptre_chunk_prepare",
    "sceptre_chunk_merge",
]
PYSCEPTRE_STEP_LABELS = ["assignment", "discovery", "calibration", "inference_total"]

EFFICIENCY_COLUMNS = [
    "method",
    "step",
    "n",
    "wall_s",
    "cpu_hours",
    "peak_memory_gb",
    "n_cpus",
    "measured",
]


def log(message: str) -> None:
    print(f"[build_comparison_report] {message}", flush=True)


# ---------------------------------------------------------------------------
# Nextflow execution_trace.txt parsing
# ---------------------------------------------------------------------------

REALTIME_TOKEN_RE = re.compile(r"([\d.]+)\s*(h|m|s)")
MEMORY_RE = re.compile(r"^([\d.]+)\s*(GB|MB|KB|B)$")
_MISSING_TOKENS = ("", "-", "nan", "na")


def _is_missing_token(text: str) -> bool:
    return str(text).strip().lower() in _MISSING_TOKENS


def parse_realtime(text: str) -> float:
    """Nextflow trace 'realtime' -> seconds. '2m 9s', '13m 36s', '28.6s', '1h 2m 3s'."""
    text = str(text).strip()
    if _is_missing_token(text):
        return float("nan")
    tokens = REALTIME_TOKEN_RE.findall(text)
    if not tokens:
        raise ValueError(f"unrecognized realtime value {text!r}")
    scale = {"h": 3600.0, "m": 60.0, "s": 1.0}
    return sum(float(value) * scale[unit] for value, unit in tokens)


def parse_memory_gb(text: str) -> float:
    """Nextflow trace memory field -> GB. '5.7 GB', '1 GB', '650 MB', '-'."""
    text = str(text).strip()
    if _is_missing_token(text):
        return float("nan")
    match = MEMORY_RE.match(text)
    if not match:
        raise ValueError(f"unrecognized memory value {text!r}")
    value, unit = float(match.group(1)), match.group(2)
    scale = {"GB": 1.0, "MB": 1 / 1024, "KB": 1 / 1024**2, "B": 1 / 1024**3}[unit]
    return value * scale


def parse_pct_cpu(text: str) -> float:
    """Nextflow trace '%cpu' -> float percent. '626.6%', '-'."""
    text = str(text).strip()
    if _is_missing_token(text):
        return float("nan")
    return float(text.rstrip("%"))


def strip_task_tag(full_name: str) -> tuple[str, str | None]:
    """'...:guide_assignment_sceptre (3)' -> ('guide_assignment_sceptre', '3')."""
    base = str(full_name).rsplit(":", 1)[-1].strip()
    match = re.match(r"^(.*?)\s*\((.+)\)\s*$", base)
    if match:
        return match.group(1), match.group(2)
    return base, None


def cpu_hours_from_trace_row(wall_s: float, pct_cpu: float) -> float:
    """CPU-hours = wall_hours x (%cpu / 100).

    Nextflow's trace '%cpu' is already cores-used x 100 (e.g. 1199.0% means
    about 12 cores were busy on average over the task's lifetime) -- it is
    *not* normalized to the 'cpus' column requested, so multiplying by
    'cpus' as well (an earlier version of this formula) inflated every row by however many CPUs were requested: at
    'cpus'=16 that is a 16x overcount. A real example from the trace:
    realtime 13m 36s (816s) at %cpu 1199.0% -> 816/3600 * 11.99 ~= 2.72
    CPU-hours, not ~43.5. This matches pysceptre's own cpu_hours = cpu_s /
    3600 (no cpus factor either): both sides now compute the same physical
    quantity, actual CPU-seconds consumed / 3600, each from the convention
    its own source actually uses. Any NaN input propagates to NaN (no
    silent zero).
    """
    if any(pd.isna(v) for v in (wall_s, pct_cpu)):
        return float("nan")
    return wall_s / 3600.0 * (pct_cpu / 100.0)


REQUIRED_TRACE_COLUMNS = ["name", "status", "realtime", "%cpu", "peak_rss", "cpus"]


def load_execution_trace(path: Path) -> pd.DataFrame:
    """Load a Nextflow execution_trace.txt, COMPLETED rows only, columns parsed."""
    df = pd.read_csv(path, sep="\t", dtype=str)
    missing = [c for c in REQUIRED_TRACE_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"{path}: execution trace is missing column(s) {missing}")
    df = df[df["status"] == "COMPLETED"].copy()
    tags = df["name"].map(strip_task_tag)
    df["step"] = [t[0] for t in tags]
    df["task_tag"] = [t[1] for t in tags]
    df["wall_s"] = df["realtime"].map(parse_realtime)
    df["peak_memory_gb"] = df["peak_rss"].map(parse_memory_gb)
    df["pct_cpu"] = df["%cpu"].map(parse_pct_cpu)
    df["cpus"] = pd.to_numeric(df["cpus"], errors="coerce")
    df["cpu_hours"] = [
        cpu_hours_from_trace_row(w, p) for w, p in zip(df["wall_s"], df["pct_cpu"])
    ]
    if "container" in df.columns:
        df["container_tag"] = df["container"].map(
            lambda s: Path(s).name if pd.notna(s) and not _is_missing_token(s) else None
        )
    else:
        df["container_tag"] = None
    return df


def get_r_container_tag(trace_df: pd.DataFrame) -> str | None:
    """The R sceptre container's basename (no path), from the sceptre-running rows."""
    sceptre_rows = trace_df[
        trace_df["step"].isin(["guide_assignment_sceptre", "inference_sceptre"])
    ]
    tags = sceptre_rows["container_tag"].dropna().unique()
    return str(tags[0]) if len(tags) else None


# ---------------------------------------------------------------------------
# Efficiency aggregation (R trace + pysceptre efficiency_pysceptre.tsv)
# ---------------------------------------------------------------------------


def _median_and_total_rows(method: str, label: str, sub: pd.DataFrame) -> list[dict]:
    """Median- and total-over-instances rows (one input row per set/chunk).

    Always emits both rows, even for a single instance (median == total ==
    that one value), so every step has the same two-row shape regardless of
    how many measurement sets or chunks it ran over -- the alignment tables
    and plots then never need to special-case N == 1.
    """
    if sub.empty:
        return []
    n = len(sub)
    return [
        {
            "method": method,
            "step": f"{label}_median",
            "n": n,
            "wall_s": sub["wall_s"].median(),
            "cpu_hours": sub["cpu_hours"].median(),
            "peak_memory_gb": sub["peak_memory_gb"].median(),
            "n_cpus": sub["cpus"].median(),
            "measured": True,
        },
        {
            "method": method,
            "step": f"{label}_total",
            "n": n,
            "wall_s": sub["wall_s"].sum(),
            "cpu_hours": sub["cpu_hours"].sum(),
            "peak_memory_gb": sub["peak_memory_gb"].max(),
            "n_cpus": sub["cpus"].median(),
            "measured": True,
        },
    ]


def summarize_r_steps(trace_df: pd.DataFrame) -> pd.DataFrame:
    """R steps from the trace: guide_assignment_sceptre and inference_sceptre get
    median+total rows (one instance per measurement set / inference chunk);
    sceptre_chunk_prepare/merge are single-instance overhead rows, R-only.
    """
    rows: list[dict] = []
    for step in ("guide_assignment_sceptre", "inference_sceptre"):
        rows.extend(
            _median_and_total_rows("R", step, trace_df[trace_df["step"] == step])
        )
    for step in ("sceptre_chunk_prepare", "sceptre_chunk_merge"):
        sub = trace_df[trace_df["step"] == step]
        if sub.empty:
            continue
        row = sub.iloc[0]
        rows.append(
            {
                "method": "R",
                "step": step,
                "n": len(sub),
                "wall_s": row["wall_s"],
                "cpu_hours": row["cpu_hours"],
                "peak_memory_gb": row["peak_memory_gb"],
                "n_cpus": row["cpus"],
                "measured": True,
            }
        )
    return pd.DataFrame(rows, columns=EFFICIENCY_COLUMNS)


def _not_measured_row(method: str, step: str) -> dict:
    return {
        "method": method,
        "step": step,
        "n": np.nan,
        "wall_s": np.nan,
        "cpu_hours": np.nan,
        "peak_memory_gb": np.nan,
        "n_cpus": np.nan,
        "measured": False,
    }


def load_pysceptre_efficiency(path: Path) -> pd.DataFrame | None:
    """Load efficiency_pysceptre.tsv, or None if the file does not exist.

    An older parity run (predating the per-step timing instrumentation) will be
    missing this file entirely -- the caller is expected to fall back to
    ``summarize_pysceptre_steps(None)``, which marks every pysceptre step
    "not measured" rather than raising.
    """
    if not path.exists():
        return None
    df = pd.read_csv(path, sep="\t")
    df["cpu_hours"] = df["cpu_s"] / 3600.0
    return df


def summarize_pysceptre_steps(eff_df: pd.DataFrame | None) -> pd.DataFrame:
    """pysceptre steps aligned to R's: assignment, discovery
    (per-element + per-guide phases summed), calibration (pysceptre only,
    no R counterpart in this comparison), and the whole-subprocess
    inference_total (used for a true measured CPU-hours/peak-memory total,
    since discovery and calibration share one subprocess measurement and
    are not separable into per-phase CPU/memory).
    """
    if eff_df is None or eff_df.empty:
        return pd.DataFrame(
            [
                _not_measured_row("pysceptre", f"{step}")
                for step in (
                    "assignment_median",
                    "assignment_total",
                    "discovery",
                    "calibration",
                    "inference_total",
                )
            ],
            columns=EFFICIENCY_COLUMNS,
        )

    rows: list[dict] = []
    assign = eff_df[eff_df["step"] == "assignment"].rename(
        columns={"peak_rss_gb": "peak_memory_gb", "n_cpus": "cpus"}
    )
    if len(assign):
        rows.extend(_median_and_total_rows("pysceptre", "assignment", assign))
    else:
        rows.append(_not_measured_row("pysceptre", "assignment_median"))
        rows.append(_not_measured_row("pysceptre", "assignment_total"))

    discovery = eff_df[
        eff_df["step"].isin(["per_element_discovery", "per_guide_discovery"])
    ]
    if len(discovery):
        rows.append(
            {
                "method": "pysceptre",
                "step": "discovery",
                "n": len(discovery),
                "wall_s": discovery["wall_s"].sum(),
                # Not separable from calibration within one subprocess
                # measurement -- see inference_total for the real total.
                "cpu_hours": np.nan,
                "peak_memory_gb": np.nan,
                "n_cpus": discovery["n_cpus"].iloc[0],
                "measured": True,
            }
        )
    else:
        rows.append(_not_measured_row("pysceptre", "discovery"))

    calibration = eff_df[eff_df["step"] == "matched_calibration"]
    if len(calibration):
        row = calibration.iloc[0]
        rows.append(
            {
                "method": "pysceptre",
                "step": "calibration",
                "n": 1,
                "wall_s": row["wall_s"],
                "cpu_hours": np.nan,
                "peak_memory_gb": np.nan,
                "n_cpus": row["n_cpus"],
                "measured": True,
            }
        )
    else:
        rows.append(_not_measured_row("pysceptre", "calibration"))

    total = eff_df[eff_df["step"] == "inference_total"]
    if len(total):
        row = total.iloc[0]
        rows.append(
            {
                "method": "pysceptre",
                "step": "inference_total",
                "n": 1,
                "wall_s": row["wall_s"],
                "cpu_hours": row["cpu_hours"],
                "peak_memory_gb": row["peak_rss_gb"],
                "n_cpus": row["n_cpus"],
                "measured": True,
            }
        )
    else:
        rows.append(_not_measured_row("pysceptre", "inference_total"))

    return pd.DataFrame(rows, columns=EFFICIENCY_COLUMNS)


def build_efficiency_table(
    trace_df: pd.DataFrame, eff_df: pd.DataFrame | None
) -> pd.DataFrame:
    r_rows = summarize_r_steps(trace_df)
    py_rows = summarize_pysceptre_steps(eff_df)
    return pd.concat([r_rows, py_rows], ignore_index=True)


def aligned_runtime_rows(efficiency_df: pd.DataFrame) -> pd.DataFrame:
    """One row per RUNTIME_ALIGNMENT entry, with R and pysceptre values side by side."""

    def _lookup(step: str | None, method: str):
        if step is None:
            return None
        match = efficiency_df[
            (efficiency_df["step"] == step) & (efficiency_df["method"] == method)
        ]
        return match.iloc[0] if len(match) else None

    rows = []
    for label, r_step, py_step in RUNTIME_ALIGNMENT:
        r_row = _lookup(r_step, "R")
        py_row = _lookup(py_step, "pysceptre")
        rows.append(
            {
                "comparison": label,
                "R_wall_s": r_row["wall_s"] if r_row is not None else np.nan,
                "R_peak_memory_gb": r_row["peak_memory_gb"]
                if r_row is not None
                else np.nan,
                # "applicable" distinguishes "no R counterpart to this
                # pysceptre-only step exists" (r_step is None, e.g.
                # calibration) from "a counterpart exists but was not
                # measured this run" (r_step given but measured=False),
                # so plot labels can say "not applicable" instead of the
                # more alarming "not measured" for the former.
                "R_applicable": r_step is not None,
                "R_measured": bool(r_row["measured"]) if r_row is not None else False,
                "pysceptre_wall_s": py_row["wall_s"] if py_row is not None else np.nan,
                "pysceptre_peak_memory_gb": py_row["peak_memory_gb"]
                if py_row is not None
                else np.nan,
                "pysceptre_applicable": py_step is not None,
                "pysceptre_measured": bool(py_row["measured"])
                if py_row is not None
                else False,
            }
        )
    return pd.DataFrame(rows)


RATIO_WALL_COLUMN = "wall_s_speedup_r_over_pysceptre"
RATIO_MEMORY_COLUMN = "peak_memory_gb_ratio_r_over_pysceptre"


def attach_speedup_ratios(
    efficiency_df: pd.DataFrame, aligned_df: pd.DataFrame
) -> pd.DataFrame:
    """R-over-pysceptre wall-time speed-up and peak-memory ratio columns
    from aligned_runtime_rows' own
    pairing, merged back onto the long-format efficiency table.

    Populated only on (method, step) rows that map to exactly one
    RUNTIME_ALIGNMENT comparison. R's "inference_sceptre_total" row is the
    R side of *two* comparisons now ("Discovery, per element and per
    guide" and "Inference step, total", each with a different pysceptre
    denominator and so a different ratio -- see RUNTIME_ALIGNMENT's own
    comment); putting either ratio on that one shared row would
    misrepresent the other, so it is left NaN there. Both of its
    pysceptre counterparts ("discovery", "inference_total") are each used
    by only one comparison and do get a ratio.
    """
    efficiency_df = efficiency_df.copy()
    efficiency_df[RATIO_WALL_COLUMN] = np.nan
    efficiency_df[RATIO_MEMORY_COLUMN] = np.nan

    alignment_by_label = {
        label: (r_step, py_step) for label, r_step, py_step in RUNTIME_ALIGNMENT
    }
    r_step_counts = Counter(r for _, r, _ in RUNTIME_ALIGNMENT if r is not None)
    py_step_counts = Counter(py for _, _, py in RUNTIME_ALIGNMENT if py is not None)

    for row in aligned_df.itertuples():
        r_step, py_step = alignment_by_label[row.comparison]
        if r_step is None or py_step is None:
            continue
        wall_ratio = (
            row.R_wall_s / row.pysceptre_wall_s
            if pd.notna(row.R_wall_s)
            and pd.notna(row.pysceptre_wall_s)
            and row.pysceptre_wall_s
            else np.nan
        )
        mem_ratio = (
            row.R_peak_memory_gb / row.pysceptre_peak_memory_gb
            if pd.notna(row.R_peak_memory_gb)
            and pd.notna(row.pysceptre_peak_memory_gb)
            and row.pysceptre_peak_memory_gb
            else np.nan
        )
        if r_step_counts[r_step] == 1:
            mask = (efficiency_df["step"] == r_step) & (efficiency_df["method"] == "R")
            efficiency_df.loc[mask, RATIO_WALL_COLUMN] = wall_ratio
            efficiency_df.loc[mask, RATIO_MEMORY_COLUMN] = mem_ratio
        if py_step_counts[py_step] == 1:
            mask = (efficiency_df["step"] == py_step) & (
                efficiency_df["method"] == "pysceptre"
            )
            efficiency_df.loc[mask, RATIO_WALL_COLUMN] = wall_ratio
            efficiency_df.loc[mask, RATIO_MEMORY_COLUMN] = mem_ratio

    return efficiency_df


def _speedup_clause(r_wall: float, py_wall: float) -> str | None:
    if pd.isna(r_wall) or pd.isna(py_wall) or not py_wall:
        return None
    ratio = r_wall / py_wall
    if ratio >= 1:
        return (
            f"pysceptre was about {ratio:.1f}x faster "
            f"({format_wall_seconds(py_wall)} s vs R's {format_wall_seconds(r_wall)} s)"
        )
    return (
        f"pysceptre was about {1 / ratio:.1f}x slower "
        f"({format_wall_seconds(py_wall)} s vs R's {format_wall_seconds(r_wall)} s)"
    )


def _memory_clause(r_mem: float, py_mem: float) -> str | None:
    if pd.isna(r_mem) or pd.isna(py_mem) or not py_mem:
        return None
    ratio = r_mem / py_mem
    if ratio >= 1:
        return (
            f"used about {ratio:.1f}x less peak memory "
            f"({format_memory_gb(py_mem)} vs R's {format_memory_gb(r_mem)})"
        )
    return (
        f"used about {1 / ratio:.1f}x more peak memory "
        f"({format_memory_gb(py_mem)} vs R's {format_memory_gb(r_mem)})"
    )


def build_speedup_sentences(aligned_df: pd.DataFrame) -> list[str]:
    """One sentence per comparable RUNTIME_ALIGNMENT row: wall-time speed-up and peak-memory ratio, both R over
    pysceptre, read straight from aligned_runtime_rows' own pairing (the
    same numbers plotted in runtime_by_step.png / peak_memory_by_step.png).
    A comparison with no R counterpart (e.g. matched calibration) or with
    either side unmeasured produces no sentence.
    """
    sentences = []
    for row in aligned_df.itertuples():
        if not row.R_applicable or not row.pysceptre_applicable:
            continue
        speed = _speedup_clause(row.R_wall_s, row.pysceptre_wall_s)
        if speed is None:
            continue
        memory = _memory_clause(row.R_peak_memory_gb, row.pysceptre_peak_memory_gb)
        clause = f"{speed} and {memory}" if memory else speed
        sentences.append(f"{row.comparison}: {clause}.")
    return sentences


# ---------------------------------------------------------------------------
# Assignment / inference agreement tables
# ---------------------------------------------------------------------------


def load_parity_summary(path: Path) -> pd.DataFrame:
    """Load parity_summary.tsv as pandas reads it, with no column-wide coercion.

    Its long-format "value" column mixes genuine numbers with occasional
    non-numeric strings: a boolean-as-string ("subsampled"), and "meta"
    stage rows (reference_formula,
    pysceptre_version, pysceptre_commit, n_jobs), which are strings by
    design and must survive intact for load_meta. Blanket-coercing this
    column (an earlier version of this function did) would destroy those;
    use _as_float at the point of each numeric lookup instead.
    """
    return pd.read_csv(path, sep="\t")


def _as_float(value) -> float:
    """Coerce one parity_summary.tsv 'value' cell to float, NaN if not numeric.

    Pandas infers one dtype for the whole "value" column: a single
    non-numeric entry anywhere in the file (a boolean-as-string metric, or
    a "meta" stage's string metadata) makes it read every entry, including
    genuinely numeric ones, as a Python string. Coercing per lookup here
    (rather than blanket-converting the column, which would destroy the
    "meta" rows' real strings -- see load_parity_summary) keeps every
    numeric metric usable as a float regardless of what else shares the
    column.
    """
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


META_METRICS = ("reference_formula", "pysceptre_version", "pysceptre_commit", "n_jobs")


def load_meta(summary: pd.DataFrame) -> dict:
    """stage == 'meta' rows -> {metric: raw string value} (never coerced).

    Written by compare_sceptre_pysceptre.py: reference_formula, pysceptre_version, pysceptre_commit, n_jobs.
    Empty dict when this parity run predates "meta" rows -- callers must
    say "not recorded" explicitly in that case, never guess or fall back to
    generic text (see describe_reference_formula, resolve_versions below).
    """
    meta_rows = summary[summary["stage"] == "meta"]
    return dict(zip(meta_rows["metric"], meta_rows["value"]))


def build_assignment_agreement_table(summary: pd.DataFrame) -> pd.DataFrame:
    assign = summary[summary["stage"] == "assignment"]
    wanted = ["kappa", "pct_agreement", "n_cells", "n_assigned_ours", "n_assigned_ref"]
    pivot = assign.pivot_table(
        index="set", columns="metric", values="value", aggfunc="first"
    )
    for col in wanted:
        if col not in pivot.columns:
            pivot[col] = np.nan
    pivot = pivot.reset_index()[["set"] + wanted]
    for col in wanted:
        pivot[col] = pivot[col].map(_as_float)
    return pivot


def _tested_subset(per_pair: pd.DataFrame | None) -> pd.DataFrame:
    """per_pair restricted to pairs tested by both sides -- compute_agreement_metrics'
    own input contract (a non-null p-value on both sides). A no-op filter
    on ``per_pair_tested.tsv`` (already exactly this subset, by
    construction); the filter that actually matters on the scatter-data
    fallback, where an outer merge of two independently-saved tables can
    leave one side null for a given pair.
    """
    if per_pair is None or per_pair.empty:
        return pd.DataFrame(columns=PER_PAIR_COLUMNS)
    return per_pair.dropna(subset=["p_value_r", "p_value_pysceptre"])


INFERENCE_AGREEMENT_CROSS_CHECK_METRICS = (
    "pearson_log2fc",
    "spearman_log2fc",
    "spearman_neglog10p",
    "spearman_neglog10p_clean",
    "median_abs_delta_log2fc",
    "max_abs_delta_log2fc",
    "n_clean_pairs",
    "bh_agreement_frac",
    "n_shared_pairs_both_tested",
)

INFERENCE_AGREEMENT_COLUMNS = [
    "n_shared_pairs",
    "n_shared_pairs_both_tested",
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
]


def build_inference_agreement_table(
    summary: pd.DataFrame, per_pair: pd.DataFrame | None
) -> pd.DataFrame:
    """Inference-parity metrics table, computed from the per-pair table.

    The metric math itself is compute_agreement_metrics, imported from
    compare_sceptre_pysceptre.py -- the same
    function compare_inference() uses to decide its own gate, so this
    table can never print a different number (in particular, a different
    "BH agreement") than the gate actually computed.

    parity_summary.tsv is consulted for exactly one thing this report can't
    recompute -- "n_shared_pairs", the broader inner-join count that
    includes pairs tested by only one side (the saved per-pair table is
    already restricted to pairs *both* sides tested, so that wider count
    isn't reconstructable from it) -- and otherwise only as a cross-check:
    any other metric it happens to carry is compared to the per-pair
    computation, and a disagreement beyond 1e-6 is logged as a warning (not
    raised), since an older parity_summary.tsv predating a metric or a
    formula fix is expected, not a defect in this report. The per-pair
    computation is always what gets reported.
    """
    computed = compute_agreement_metrics(_tested_subset(per_pair))
    computed["n_shared_pairs_both_tested"] = computed.pop("n_tested")

    inf = (
        summary[summary["stage"] == "inference"].set_index("metric")["value"]
        if len(summary)
        else pd.Series(dtype=object)
    )
    computed["n_shared_pairs"] = _as_float(inf.get("n_shared_pairs", np.nan))

    for metric in INFERENCE_AGREEMENT_CROSS_CHECK_METRICS:
        summary_value = _as_float(inf.get(metric, np.nan))
        computed_value = _as_float(computed.get(metric, np.nan))
        if (
            not (pd.isna(summary_value) or pd.isna(computed_value))
            and abs(summary_value - computed_value) > 1e-6
        ):
            log(
                f"inference agreement cross-check: parity_summary.tsv's {metric!r} "
                f"({summary_value!r}) disagrees with the per-pair computation "
                f"({computed_value!r}); reporting the per-pair computation"
            )

    row = {key: computed.get(key, np.nan) for key in INFERENCE_AGREEMENT_COLUMNS}
    return pd.DataFrame([row])


def load_per_pair_table(parity_dir: Path) -> pd.DataFrame | None:
    """Both methods' log2fc/p/q/-log10(p) per shared, tested pair.

    Prefers ``per_pair_tested.tsv`` (written by current versions of
    compare_sceptre_pysceptre.py). Falls back to merging the two scatter
    plots' own ``*_data.tsv`` files (present on every older parity run too)
    when it is absent; that fallback has log2fc and -log10(p) but not the
    raw p/q values, since the scatter data tables never carried those.
    Returns None if neither source exists.
    """
    full_path = parity_dir / "per_pair_tested.tsv"
    if full_path.exists():
        df = pd.read_csv(full_path, sep="\t")
        df["delta_log2fc"] = df["log2_fc_pysceptre"] - df["log2_fc_r"]
        df["neglog10p_r"] = -np.log10(df["p_value_r"].clip(lower=P_FLOOR, upper=1.0))
        df["neglog10p_pysceptre"] = -np.log10(
            df["p_value_pysceptre"].clip(lower=P_FLOOR, upper=1.0)
        )
        for col in PER_PAIR_COLUMNS:
            if col not in df.columns:
                df[col] = np.nan
        return df[PER_PAIR_COLUMNS]

    log2fc_path = parity_dir / "plots" / "log2fc_scatter_data.tsv"
    neglog_path = parity_dir / "plots" / "neglog10p_scatter_data.tsv"
    if not (log2fc_path.exists() and neglog_path.exists()):
        return None
    log(
        "per_pair_tested.tsv not found: reconstructing a reduced per-pair table "
        "from the scatter plots' own saved data (no raw p/q values available "
        "until a rerun with the updated compare_sceptre_pysceptre.py)"
    )
    log2fc = pd.read_csv(log2fc_path, sep="\t")
    neglog = pd.read_csv(neglog_path, sep="\t")
    merged = log2fc.merge(neglog, on=ELEMENT_KEY_COLUMNS, how="outer")
    merged["delta_log2fc"] = merged["log2_fc_pysceptre"] - merged["log2_fc_r"]
    # p itself is exactly recoverable from the saved -log10(p) (10 ** -x
    # inverts the scatter plot's own -log10(clip(p, P_FLOOR, 1)) to full
    # precision), so this fallback can still feed compute_agreement_metrics
    # a real "tested" table and get real Pearson/Spearman/log2fc-delta
    # numbers out of it -- only q_value (never saved anywhere outside
    # per_pair_tested.tsv) stays unavailable, which correctly NaNs out just
    # the BH-specific metrics, not everything else.
    merged["p_value_r"] = 10.0 ** (-merged["neglog10p_r"])
    merged["p_value_pysceptre"] = 10.0 ** (-merged["neglog10p_pysceptre"])
    for col in ("q_value_r", "q_value_pysceptre"):
        merged[col] = np.nan
    for col in PER_PAIR_COLUMNS:
        if col not in merged.columns:
            merged[col] = np.nan
    return merged[PER_PAIR_COLUMNS]


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------


def plot_assignment_kappa_by_set(assignment_df: pd.DataFrame, outdir: Path, save: bool):
    import matplotlib.pyplot as plt
    from plot_style import SINGLE_COLOR, save_figure, set_style

    set_style()
    sets = assignment_df["set"].tolist()
    kappas = assignment_df["kappa"].to_numpy(dtype=float)
    positions = np.arange(len(sets))
    long_labels = any(len(str(s)) > 8 for s in sets)

    fig, ax = plt.subplots(1, 1, figsize=(max(5, len(sets) * 1.3), 5))
    ax.bar(positions, kappas, color=SINGLE_COLOR)
    ax.set_xticks(positions)
    ax.set_xticklabels(
        sets, rotation=45 if long_labels else 0, ha="right" if long_labels else "center"
    )
    ax.set_ylim(0.9, 1.02)
    ax.axhline(1.0, color="black", linewidth=0.5, linestyle=":")
    # Short on purpose: the full "...,
    # pysceptre versus R SCEPTRE" label, rotated 90 degrees, was taller
    # than the axes itself, so matplotlib centered it past the axes' top
    # edge; bbox_inches="tight" then grew the saved canvas to include that
    # overflow, leaving a blank band above the title. The title already
    # names both methods, so the axis only needs the quantity.
    ax.set_ylabel("Assignment Cohen's kappa")
    ax.set_title(
        f"Assignment agreement, pysceptre versus R SCEPTRE, n = {len(sets)} sets"
    )
    for pos, kappa in zip(positions, kappas):
        ax.annotate(
            f"{kappa:.3f}",
            (pos, kappa),
            xytext=(0, 4),
            textcoords="offset points",
            ha="center",
            va="bottom",
        )
    fig.tight_layout()
    save_figure(
        fig,
        outdir,
        "assignment_kappa_by_set",
        assignment_df[["set", "kappa"]],
        save=save,
    )
    return fig


def _corr_text(x: np.ndarray, y: np.ndarray) -> str:
    from scipy import stats

    n = len(x)
    if n < 2:
        return f"n = {n}"
    pearson_r, _ = stats.pearsonr(x, y)
    spearman_r, _ = stats.spearmanr(x, y)
    return f"Pearson r = {pearson_r:.3f}\nSpearman rho = {spearman_r:.3f}\nn = {n}"


def plot_log2fc_scatter(per_pair: pd.DataFrame, outdir: Path, save: bool):
    import matplotlib.pyplot as plt
    from plot_style import SINGLE_COLOR, save_figure, set_style

    set_style()
    df = per_pair.dropna(subset=["log2_fc_r", "log2_fc_pysceptre"])
    fig, ax = plt.subplots(1, 1, figsize=(5, 5))
    ax.scatter(
        df["log2_fc_r"],
        df["log2_fc_pysceptre"],
        s=12,
        color=SINGLE_COLOR,
        alpha=0.5,
        linewidth=0,
    )
    if len(df):
        lo = min(df["log2_fc_r"].min(), df["log2_fc_pysceptre"].min())
        hi = max(df["log2_fc_r"].max(), df["log2_fc_pysceptre"].max())
        ax.plot([lo, hi], [lo, hi], color="black", linewidth=1, linestyle="--")
    ax.set_xlabel("R SCEPTRE, log2 fold change")
    ax.set_ylabel("pysceptre, log2 fold change")
    ax.set_title("Per element log2 fold change, R SCEPTRE versus pysceptre")
    ax.text(
        0.05,
        0.95,
        _corr_text(df["log2_fc_r"].to_numpy(), df["log2_fc_pysceptre"].to_numpy()),
        transform=ax.transAxes,
        ha="left",
        va="top",
    )
    fig.tight_layout()
    save_figure(
        fig,
        outdir,
        "log2fc_scatter",
        df[ELEMENT_KEY_COLUMNS + ["log2_fc_r", "log2_fc_pysceptre"]],
        save=save,
    )
    return fig


def plot_neglog10p_scatter(per_pair: pd.DataFrame, outdir: Path, save: bool):
    import matplotlib.pyplot as plt
    from plot_style import SINGLE_COLOR, save_figure, set_style

    set_style()
    df = per_pair.dropna(subset=["neglog10p_r", "neglog10p_pysceptre"])
    fig, ax = plt.subplots(1, 1, figsize=(5, 5))
    ax.scatter(
        df["neglog10p_r"],
        df["neglog10p_pysceptre"],
        s=12,
        color=SINGLE_COLOR,
        alpha=0.5,
        linewidth=0,
    )
    if len(df):
        lo = min(df["neglog10p_r"].min(), df["neglog10p_pysceptre"].min())
        hi = max(df["neglog10p_r"].max(), df["neglog10p_pysceptre"].max())
        ax.plot([lo, hi], [lo, hi], color="black", linewidth=1, linestyle="--")
    ax.set_xlabel("R SCEPTRE, -log10(p value)")
    ax.set_ylabel("pysceptre, -log10(p value)")
    ax.set_title("Per element discovery p value, R SCEPTRE versus pysceptre")
    ax.text(
        0.05,
        0.95,
        _corr_text(df["neglog10p_r"].to_numpy(), df["neglog10p_pysceptre"].to_numpy()),
        transform=ax.transAxes,
        ha="left",
        va="top",
    )
    fig.tight_layout()
    save_figure(
        fig,
        outdir,
        "neglog10p_scatter",
        df[ELEMENT_KEY_COLUMNS + ["neglog10p_r", "neglog10p_pysceptre"]],
        save=save,
    )
    return fig


def plot_bh_call_agreement(counts: dict, outdir: Path, save: bool):
    import matplotlib.pyplot as plt
    import seaborn as sns
    from plot_style import CMAP_POSITIVE, save_figure, set_style

    set_style()
    matrix = np.array(
        [
            [counts["bh_both_significant"], counts["bh_only_r_significant"]],
            [counts["bh_only_pysceptre_significant"], counts["bh_neither_significant"]],
        ],
        dtype=float,
    )
    fig, ax = plt.subplots(1, 1, figsize=(6, 5))
    sns.heatmap(
        matrix,
        annot=True,
        fmt=".0f",
        cmap=CMAP_POSITIVE,
        cbar_kws={"label": "n pairs"},
        xticklabels=["R SCEPTRE significant", "R SCEPTRE not significant"],
        yticklabels=["pysceptre significant", "pysceptre not significant"],
        ax=ax,
        square=True,
        annot_kws={"fontsize": 14},
    )
    ax.set_title("BH (q < 0.05) significance call agreement")
    fig.tight_layout()
    data = pd.DataFrame(
        [
            {
                "pysceptre_significant": True,
                "r_significant": True,
                "n": counts["bh_both_significant"],
            },
            {
                "pysceptre_significant": True,
                "r_significant": False,
                "n": counts["bh_only_pysceptre_significant"],
            },
            {
                "pysceptre_significant": False,
                "r_significant": True,
                "n": counts["bh_only_r_significant"],
            },
            {
                "pysceptre_significant": False,
                "r_significant": False,
                "n": counts["bh_neither_significant"],
            },
        ]
    )
    save_figure(fig, outdir, "bh_call_agreement", data, save=save)
    return fig


def format_wall_seconds(value: float) -> str:
    """Whole seconds with a thousands separator -- "816", "1,135". Never
    e-notation: ``f"{val:.2g}"``, the
    previous formatter, switches to scientific notation once a value
    reaches 3+ significant digits (e.g. "8.2e+02" for 816 seconds), which
    is exactly the range every real wall-time bar in this report falls
    in.
    """
    return f"{round(value):,}"


def format_memory_gb(value: float) -> str:
    """One decimal place plus a unit suffix -- "65.3 GB"; the unit lives in the label itself, not only
    the axis, since bar labels are read independently of the axis title.
    """
    return f"{value:.1f} GB"


def _plot_grouped_bars(
    aligned_df: pd.DataFrame,
    value_prefix: str,
    outdir: Path,
    stem: str,
    xlabel: str,
    title: str,
    value_formatter,
    save: bool,
):
    import matplotlib.pyplot as plt
    from plot_style import TWO_CATEGORY_COLORS, bar_edge_kwargs, save_figure, set_style

    set_style()
    labels = aligned_df["comparison"].tolist()
    y = np.arange(len(labels))
    height = 0.35
    r_vals = aligned_df[f"R_{value_prefix}"].to_numpy(dtype=float)
    py_vals = aligned_df[f"pysceptre_{value_prefix}"].to_numpy(dtype=float)
    r_applicable = aligned_df["R_applicable"].to_numpy(dtype=bool)
    py_applicable = aligned_df["pysceptre_applicable"].to_numpy(dtype=bool)

    fig, ax = plt.subplots(1, 1, figsize=(9, max(4, len(labels) * 1.6)))
    ax.barh(
        y + height / 2,
        np.nan_to_num(r_vals, nan=0.0),
        height=height,
        color=TWO_CATEGORY_COLORS[0],
        label="R SCEPTRE",
        # TWO_CATEGORY_COLORS[0] ("#CCCCCC") is near-invisible on white
        # without an edge (project convention already used for scatter points via
        # scatter_edge_kwargs). TWO_CATEGORY_COLORS[1]'s bar below needs no
        # edge: bar_edge_kwargs returns {} for it.
        **bar_edge_kwargs(TWO_CATEGORY_COLORS[0]),
    )
    ax.barh(
        y - height / 2,
        np.nan_to_num(py_vals, nan=0.0),
        height=height,
        color=TWO_CATEGORY_COLORS[1],
        label="pysceptre",
    )
    max_val = np.nanmax(np.concatenate([r_vals, py_vals, np.array([0.0])]))

    def _bar_label(val: float, applicable: bool) -> str:
        if np.isfinite(val):
            return value_formatter(val)
        return "not measured" if applicable else "not applicable"

    for yi, val, applicable in zip(y + height / 2, r_vals, r_applicable):
        ax.text(
            max(val, 0.0) if np.isfinite(val) else 0.0,
            yi,
            f" {_bar_label(val, applicable)}",
            va="center",
            ha="left",
        )
    for yi, val, applicable in zip(y - height / 2, py_vals, py_applicable):
        ax.text(
            max(val, 0.0) if np.isfinite(val) else 0.0,
            yi,
            f" {_bar_label(val, applicable)}",
            va="center",
            ha="left",
        )
    ax.set_xlim(0, max_val * 1.8 if max_val > 0 else 1.0)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_ylim(-0.6, len(labels) - 1 + 0.9)
    ax.set_xlabel(xlabel)
    ax.set_title(title)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2)
    fig.tight_layout()
    data = aligned_df[["comparison", f"R_{value_prefix}", f"pysceptre_{value_prefix}"]]
    save_figure(fig, outdir, stem, data, save=save)
    return fig


def plot_runtime_by_step(aligned_df: pd.DataFrame, outdir: Path, save: bool):
    return _plot_grouped_bars(
        aligned_df,
        "wall_s",
        outdir,
        "runtime_by_step",
        "Wall time (seconds)",
        "Runtime by step, R SCEPTRE versus pysceptre",
        format_wall_seconds,
        save,
    )


def plot_peak_memory_by_step(aligned_df: pd.DataFrame, outdir: Path, save: bool):
    return _plot_grouped_bars(
        aligned_df,
        "peak_memory_gb",
        outdir,
        "peak_memory_by_step",
        "Peak memory (GB)",
        "Peak memory by step, R SCEPTRE versus pysceptre",
        format_memory_gb,
        save,
    )


# ---------------------------------------------------------------------------
# Versions
# ---------------------------------------------------------------------------


def resolve_versions(meta: dict) -> dict:
    """pysceptre version/commit to show in README, and where they came from.

    Prefers the parity run's own recorded values (meta["pysceptre_version"]
    / meta["pysceptre_commit"]); falls back
    to this report-builder's own environment only when the parity run
    predates "meta" rows, and says so explicitly rather than presenting a
    fallback value as if it were what actually ran.
    """
    meta_version = meta.get("pysceptre_version")
    meta_commit = meta.get("pysceptre_commit")
    if (isinstance(meta_version, str) and meta_version) or (
        isinstance(meta_commit, str) and meta_commit
    ):
        return {
            "version": meta_version if meta_version else "not recorded",
            "commit": meta_commit if meta_commit else "not recorded",
            "source": "recorded by the parity run",
        }
    info = get_pysceptre_version_info()
    return {
        "version": info.get("version") or "not recorded",
        "commit": info.get("commit") or "not recorded",
        "source": (
            "this report builder's own environment -- the parity run predates "
            "'meta' rows in parity_summary.tsv, so this may not be exactly "
            "what produced these numbers"
        ),
    }


REFERENCE_FORMULA_DESCRIPTIONS = {
    "sceptre_auto": (
        "pysceptre was fitted with sceptre's auto formula (log response "
        "UMIs + log response genes over the inference genes, no batch), "
        "matching the reference run."
    ),
    "pipeline": (
        "pysceptre was fitted with the pipeline's own covariate formula "
        "(whole-transcriptome response totals plus batch), matching the "
        "reference run."
    ),
}


def describe_reference_formula(meta: dict) -> str:
    """One README sentence stating which --reference-formula this run used.

    "Not recorded" explicitly when the
    parity run predates "meta" rows in parity_summary.tsv -- never a
    generic sentence that could be mistaken for an actual answer.
    """
    value = meta.get("reference_formula")
    if not isinstance(value, str) or not value:
        return (
            "Reference formula: not recorded (this parity run predates "
            "compare_sceptre_pysceptre.py's 'meta' stage rows in "
            "parity_summary.tsv)."
        )
    return REFERENCE_FORMULA_DESCRIPTIONS.get(
        value,
        f"pysceptre was fitted with the {value!r} reference-formula design "
        "(unrecognized value; see compare_sceptre_pysceptre.py's "
        "--reference-formula for what this should mean).",
    )


# ---------------------------------------------------------------------------
# README.md / CONCLUSIONS.txt
# ---------------------------------------------------------------------------


def _fmt(value, spec: str = ".3f") -> str:
    """Format a metric value, or "not available" for missing.

    Defensive per-value coercion (mirrors _as_float): most callers already
    pass a real float (computed directly, or cleaned up via _as_float
    upstream), but a numeric-looking string surviving this far -- e.g. from
    a parity_summary.tsv column pandas read as strings -- still renders as
    "0.890", not the raw unrounded "0.8896967482645234".
    """
    if value is None:
        return "not available"
    try:
        value = float(value)
    except (TypeError, ValueError):
        pass
    if isinstance(value, float) and np.isnan(value):
        return "not available"
    try:
        return format(value, spec)
    except (ValueError, TypeError):
        return str(value)


def write_readme(
    *,
    outdir: Path,
    sets: list[str],
    version_info: dict,
    r_container_tag: str | None,
    reference_formula_description: str,
    n_jobs,
    inference_row: pd.Series | None,
) -> Path:
    commit = version_info.get("commit") or "not recorded"
    version = version_info.get("version") or "not recorded"
    version_source = version_info.get("source", "")
    version_source_line = f" ({version_source})" if version_source else ""
    container_line = r_container_tag or "not recorded in the trace"
    n_jobs_line = (
        str(n_jobs) if n_jobs is not None and str(n_jobs) != "" else "not recorded"
    )

    n_pairs = (
        _fmt(inference_row.get("n_shared_pairs_both_tested"), ".0f")
        if inference_row is not None
        else "not available"
    )
    pearson = (
        _fmt(inference_row.get("pearson_log2fc"))
        if inference_row is not None
        else "not available"
    )

    text = f"""# R SCEPTRE versus pysceptre comparison report

This folder is a self-contained summary of how closely pysceptre's guide
assignment and per-element discovery inference reproduce R SCEPTRE's own
calls on the same data. It was built by
`tests/validation/build_comparison_report.py` from the outputs of
`tests/validation/compare_sceptre_pysceptre.py` (see that script and its
README in the pipeline repository for how the parity check itself works).
Every path below is relative to this folder.

## What was compared

- Measurement sets (assignment parity): {", ".join(sets) if sets else "none"}
- Inference parity: pooled per-element discovery, {n_pairs} pairs tested by
  both methods, Pearson(log2 fold change) = {pearson}.
- {reference_formula_description}

## Versions

- pysceptre: {version} (commit `{commit}`){version_source_line}
- pysceptre `--n-jobs` for this parity run: {n_jobs_line}
- R sceptre container (from the reference run's Nextflow trace): `{container_line}`

## How to read each file

### tables/

- `assignment_agreement.tsv`: one row per measurement set -- Cohen's kappa,
  percent agreement, and the number of cells assigned at least one guide by
  each method.
- `inference_agreement.tsv`: one row, overall inference-parity metrics --
  Pearson and Spearman correlation of log2 fold change, Spearman correlation
  of -log10(p) (overall and restricted to pairs with a small log2fc delta),
  the median/max absolute log2fc delta, the fraction of Benjamini-Hochberg
  (q < 0.05) calls that agree, and the 2x2 breakdown of those calls.
- `per_pair_comparison.tsv`: every pair both methods tested, with both
  methods' log2 fold change, p value, q value, -log10(p), and the log2fc
  delta (pysceptre minus R). p/q columns are `NaN` if this report was built
  from an older parity run that predates `per_pair_tested.tsv` (see its own
  `CONCLUSIONS.txt` note below).
- `efficiency.tsv`: long format, one row per method/step --
  `guide_assignment_sceptre`/`inference_sceptre` (R, from the Nextflow
  trace, `_median`/`_total` over measurement sets or inference chunks) and
  `assignment`/`discovery`/`calibration`/`inference_total` (pysceptre, from
  `efficiency_pysceptre.tsv`). Both sides' `cpu_hours` are the same
  physical quantity, actual CPU-seconds consumed / 3600, computed from
  each source's own convention: for R, `realtime_hours x (%cpu / 100)`
  (Nextflow's trace `%cpu` is already cores-used x 100, not normalized to
  the `cpus` column); for pysceptre,
  `cpu_s / 3600` measured directly per subprocess with `/usr/bin/time -v`
  (`user + sys` seconds). `discovery` and `calibration` share one inference
  subprocess measurement, so their own `cpu_hours`/`peak_memory_gb` are
  left `NaN` (not separable); see `inference_total` for the real measured
  total of that subprocess. `measured = False` rows mean the number was
  not available for this run (most commonly: the pysceptre parity run
  predates `efficiency_pysceptre.tsv`), not that the step did not happen.

### plots/

Each has a matching `_data.tsv` with the exact plotted values, and both a
`.png` and a `.pdf`.

- `assignment_kappa_by_set`: bar chart of Cohen's kappa per measurement set.
- `log2fc_scatter` / `neglog10p_scatter`: pysceptre versus R, per tested
  pair, with the y = x line and Pearson/Spearman correlation annotated.
- `bh_call_agreement`: 2x2 heatmap of BH (q < 0.05) significance calls,
  pysceptre versus R.
- `runtime_by_step` / `peak_memory_by_step`: grouped bars, R versus
  pysceptre, for the steps both sides have a comparable measurement for
  (see `efficiency.tsv`'s note on `discovery`/`calibration` above); bars
  with no measurement are labelled "not measured" rather than drawn as zero.

See `CONCLUSIONS.txt` for the statistical summary, limitations and next
steps.
"""
    path = outdir / "README.md"
    path.write_text(text)
    return path


def write_conclusions(
    *,
    outdir: Path,
    inference_row: pd.Series | None,
    assignment_df: pd.DataFrame,
    per_pair_available: bool,
    efficiency_measured: bool,
    speedup_sentences: list[str],
) -> Path:
    """CONCLUSIONS.txt per the user's statistics skill: summary, limitations,
    hypotheses, next steps -- all templated from the actual computed numbers,
    not hand-written claims.
    """
    n_sets = len(assignment_df)
    if n_sets:
        kappas = assignment_df["kappa"].to_numpy(dtype=float)
        kappa_summary = (
            f"Assignment Cohen's kappa ranged {np.nanmin(kappas):.4f} to "
            f"{np.nanmax(kappas):.4f} across {n_sets} measurement set(s) "
            f"(gate: >= 0.95 each)."
        )
    else:
        kappa_summary = "No assignment parity was computed in this run."

    if inference_row is not None:
        n_tested = _fmt(inference_row.get("n_shared_pairs_both_tested"), ".0f")
        pearson = _fmt(inference_row.get("pearson_log2fc"))
        spearman_fc = _fmt(inference_row.get("spearman_log2fc"))
        spearman_p = _fmt(inference_row.get("spearman_neglog10p"))
        spearman_p_clean = _fmt(inference_row.get("spearman_neglog10p_clean"))
        median_delta = _fmt(inference_row.get("median_abs_delta_log2fc"), ".4f")
        max_delta = _fmt(inference_row.get("max_abs_delta_log2fc"), ".4f")
        bh_frac = inference_row.get("bh_agreement_frac")
        bh_pct = _fmt(bh_frac, ".4f")
        n_bh = (
            round(float(bh_frac) * float(n_tested))
            if (
                bh_frac is not None
                and not (isinstance(bh_frac, float) and np.isnan(bh_frac))
                and n_tested != "not available"
            )
            else None
        )
        bh_sentence = (
            f"agreement on significance calls for {n_bh} of {n_tested} tested pairs "
            f"(fraction {bh_pct})"
            if n_bh is not None
            else f"BH call agreement fraction {bh_pct}"
        )
    else:
        n_tested = pearson = spearman_fc = spearman_p = spearman_p_clean = (
            median_delta
        ) = max_delta = bh_sentence = "not available"

    efficiency_sentence = (
        "Runtime and peak-memory figures for pysceptre are from direct per-subprocess "
        "measurement (/usr/bin/time -v); see tables/efficiency.tsv for the R side's "
        "trace-derived figures."
        if efficiency_measured
        else "pysceptre runtime/peak-memory rows are marked 'not measured' in "
        "tables/efficiency.tsv: this parity run predates efficiency_pysceptre.tsv."
    )
    per_pair_sentence = (
        "per_pair_comparison.tsv carries both methods' raw p and q values."
        if per_pair_available
        else "per_pair_comparison.tsv was reconstructed from the scatter plots' own "
        "saved data only: raw p/q values are not available for this run, so the "
        "BH 2x2 breakdown and bh_call_agreement plot could not be computed."
    )

    if speedup_sentences:
        speedup_block = "\n".join(speedup_sentences)
    else:
        speedup_block = (
            "Not available for this run: pysceptre's wall time/peak memory were not "
            "measured (see tables/efficiency.tsv's 'measured' column)."
        )

    text = f"""SUMMARY OF FINDINGS

{kappa_summary}

Inference parity (pooled per-element discovery, {n_tested} pairs tested by
both methods): Pearson(log2 fold change) = {pearson} (gate: >= 0.99),
{bh_sentence} (gate: >= 0.95). Spearman(log2 fold
change) = {spearman_fc} and Spearman(-log10 p) = {spearman_p} are reported
but do not gate; restricting to pairs with a small log2fc delta brings
Spearman(-log10 p) to {spearman_p_clean}. Median absolute log2fc delta =
{median_delta}, max = {max_delta}.

{per_pair_sentence}
{efficiency_sentence}

EFFECT SIZES

Pearson(log2 fold change) and the BH call agreement fraction above are the
two quantities this comparison treats as the practical measure of
agreement between the methods; Cohen's kappa is the
assignment-parity effect size. None of these numbers establish that either
method's calls are "correct" in any absolute sense -- only that they agree
with each other on this data to the degree reported.

RUNTIME AND MEMORY

{speedup_block}

These are wall-clock numbers from one run of each method, on different nodes
and different dates, not a controlled benchmark; read them as a rough sense
of relative cost, not a precise measurement. See tables/efficiency.tsv's
wall_s_speedup_r_over_pysceptre and peak_memory_gb_ratio_r_over_pysceptre
columns for the same ratios.

LIMITATIONS

- pysceptre's and R SCEPTRE's resampling approximations draw from two
  independent random number generators; null-pair p values carry resampling
  noise from that alone, which is enough to pull a rank correlation like
  Spearman(-log10 p) down without the two methods actually disagreeing about
  anything that matters (see the clean-subset Spearman above).
- The two implementations' negative-binomial dispersion estimation differs
  slightly, most visibly on low-count genes; this is an implementation
  difference, not evidence against either method.
- R and pysceptre were not necessarily run with the same number of CPUs for
  a given step (see tables/efficiency.tsv's n_cpus column); CPU-hours
  comparisons should be read alongside that column, not as a pure
  throughput comparison.
- This report never re-runs anything: it summarizes whatever
  compare_sceptre_pysceptre.py run produced the parity directory it was
  pointed at. A subsampled smoke run's numbers are not the acceptance gate
  (see that script's own README).

SUGGESTED HYPOTHESES

- If Spearman(-log10 p) is well below the clean-subset Spearman, the pairs
  driving that gap are candidates for closer inspection (e.g. low total
  count, near the pairwise-QC boundary) rather than evidence of a pysceptre
  defect by itself.
- A BH call disagreement concentrated in one direction (more
  pysceptre-only or more R-only significant calls, see the 2x2 breakdown)
  would be worth attributing to a specific QC or dispersion-estimation
  difference rather than treated as unexplained noise.

NEXT STEPS

- Rerun compare_sceptre_pysceptre.py on the full (not subsampled) reference
  population if this report was built from a smoke run, before treating any
  number here as representative.
- If per_pair_comparison.tsv's p/q columns are unavailable (see above),
  rerun compare_sceptre_pysceptre.py with the current version of the script
  (which now writes per_pair_tested.tsv) and rebuild this report.
"""
    path = outdir / "CONCLUSIONS.txt"
    path.write_text(text)
    return path


# ---------------------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------------------


def build_report(
    *, parity_dir: Path, reference_trace: Path, outdir: Path, save_plots: bool = True
) -> dict:
    parity_dir = Path(parity_dir)
    reference_trace = Path(reference_trace)
    outdir = Path(outdir)
    tables_dir = outdir / "tables"
    plots_dir = outdir / "plots"
    outdir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)
    plots_dir.mkdir(parents=True, exist_ok=True)

    summary = load_parity_summary(parity_dir / "parity_summary.tsv")
    trace_df = load_execution_trace(reference_trace)
    eff_df = load_pysceptre_efficiency(parity_dir / "efficiency_pysceptre.tsv")
    per_pair = load_per_pair_table(parity_dir)

    assignment_df = build_assignment_agreement_table(summary)
    inference_df = build_inference_agreement_table(summary, per_pair)
    efficiency_df = build_efficiency_table(trace_df, eff_df)
    inference_row = inference_df.iloc[0] if len(inference_df) else None
    # q_value, not p_value: the scatter-data fallback in load_per_pair_table
    # now reconstructs a real p_value from the saved -log10(p), so p_value
    # alone no longer distinguishes a full per_pair_tested.tsv
    # run from a fallback one -- q_value is still only ever present in the
    # former, so it is what actually determines whether raw p/q (and the BH
    # breakdown) are available.
    per_pair_available = per_pair is not None and per_pair["q_value_r"].notna().any()

    aligned = aligned_runtime_rows(efficiency_df)
    efficiency_df = attach_speedup_ratios(efficiency_df, aligned)
    speedup_sentences = build_speedup_sentences(aligned)

    assignment_df.to_csv(tables_dir / "assignment_agreement.tsv", sep="\t", index=False)
    inference_df.to_csv(tables_dir / "inference_agreement.tsv", sep="\t", index=False)
    efficiency_df.to_csv(tables_dir / "efficiency.tsv", sep="\t", index=False)
    if per_pair is not None:
        per_pair.to_csv(tables_dir / "per_pair_comparison.tsv", sep="\t", index=False)
    else:
        pd.DataFrame(columns=PER_PAIR_COLUMNS).to_csv(
            tables_dir / "per_pair_comparison.tsv", sep="\t", index=False
        )
        log(
            "no per-pair data available in this parity dir: per_pair_comparison.tsv is empty"
        )

    generated_figures = []
    if len(assignment_df):
        generated_figures.append(
            plot_assignment_kappa_by_set(assignment_df, plots_dir, save_plots)
        )
    else:
        log("no assignment-parity rows: skipping assignment_kappa_by_set")

    if per_pair is not None and len(
        per_pair.dropna(subset=["log2_fc_r", "log2_fc_pysceptre"])
    ):
        generated_figures.append(plot_log2fc_scatter(per_pair, plots_dir, save_plots))
    else:
        log("no log2fc pairs available: skipping log2fc_scatter")

    if per_pair is not None and len(
        per_pair.dropna(subset=["neglog10p_r", "neglog10p_pysceptre"])
    ):
        generated_figures.append(
            plot_neglog10p_scatter(per_pair, plots_dir, save_plots)
        )
    else:
        log("no -log10(p) pairs available: skipping neglog10p_scatter")

    bh_keys = (
        "bh_both_significant",
        "bh_only_pysceptre_significant",
        "bh_only_r_significant",
        "bh_neither_significant",
    )
    bh_counts = (
        {key: inference_row.get(key, np.nan) for key in bh_keys}
        if inference_row is not None
        else dict.fromkeys(bh_keys, np.nan)
    )
    if not all(pd.isna(v) for v in bh_counts.values()):
        generated_figures.append(
            plot_bh_call_agreement(bh_counts, plots_dir, save_plots)
        )
    else:
        log("no BH call data (p/q unavailable): skipping bh_call_agreement")

    generated_figures.append(plot_runtime_by_step(aligned, plots_dir, save_plots))
    generated_figures.append(plot_peak_memory_by_step(aligned, plots_dir, save_plots))

    meta = load_meta(summary)
    version_info = resolve_versions(meta)
    r_container_tag = get_r_container_tag(trace_df)
    reference_formula_description = describe_reference_formula(meta)

    write_readme(
        outdir=outdir,
        sets=assignment_df["set"].tolist() if len(assignment_df) else [],
        version_info=version_info,
        r_container_tag=r_container_tag,
        reference_formula_description=reference_formula_description,
        n_jobs=meta.get("n_jobs"),
        inference_row=inference_row,
    )
    efficiency_measured = bool(
        efficiency_df.loc[efficiency_df["method"] == "pysceptre", "measured"].any()
    )
    write_conclusions(
        outdir=outdir,
        inference_row=inference_row,
        assignment_df=assignment_df,
        per_pair_available=per_pair_available,
        efficiency_measured=efficiency_measured,
        speedup_sentences=speedup_sentences,
    )

    log(f"wrote report to {outdir}")
    return {
        "assignment_agreement": assignment_df,
        "inference_agreement": inference_df,
        "efficiency": efficiency_df,
        "per_pair_comparison": per_pair,
        "figures": generated_figures,
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--parity-dir",
        required=True,
        help="outdir of a compare_sceptre_pysceptre.py run (parity_summary.tsv etc.)",
    )
    parser.add_argument(
        "--reference-trace",
        required=True,
        help="the reference R run's Nextflow pipeline_info/execution_trace.txt",
    )
    parser.add_argument(
        "--outdir", required=True, help="where to write the shareable report folder"
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    build_report(
        parity_dir=Path(args.parity_dir),
        reference_trace=Path(args.reference_trace),
        outdir=Path(args.outdir),
        save_plots=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
