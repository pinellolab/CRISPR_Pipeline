#!/usr/bin/env python
"""Parity check: pysceptre's guide assignment and inference versus R SCEPTRE.

A validation script, not a CI test: it runs the current ``bin/assign_grnas_pysceptre.py``
and ``bin/inference_pysceptre.py`` as subprocesses against an *existing* R SCEPTRE
run's inputs, then scores the two methods' outputs against each other. Nothing
here regenerates the R outputs; ``--reference-dir`` only ever points at R's own
``prepare/``, ``guide/`` and ``inference/`` directories, read-only.

Reference layout expected under ``--reference-dir`` (an older R SCEPTRE run):

    prepare/<SET>_mudata.h5mu              per-measurement-set assignment input
    guide/<SET>_mudata_output.h5mu         R's guide.layers['guide_assignment']
    prepare/mudata_inference_input.h5mu    pooled inference input + pairs_to_test
    inference/sceptre_per_element_output.tsv.gz   R's per-element discovery table

Assignment parity is scored per measurement set: pysceptre's mixture assignment
is run on the set's own ``prepare/<SET>_mudata.h5mu`` (matching R, which also
assigned per set, with no extra covariates: each per-set file's obs columns are
constant across its cells, so they drop out of the design automatically) and
compared cell-by-guide against R's own per-set output.

Inference parity runs once, on the pooled ``mudata_inference_input.h5mu``.
That file's top-level obs lacks the covariates ``inference_pysceptre.py``
reads, so this script rebuilds them to match whichever design the reference
R run actually fit, controlled by ``--reference-formula``:

- ``sceptre_auto`` (default): sceptre's own auto formula,
  ``log(response_n_nonzero) + log(response_n_umis)`` computed over the
  inference input's own genes, no batch or gRNA terms (``build_sceptre_auto_obs``).
  An R run with no ``inference_mode.json`` and an empty top-level obs used
  this.
- ``pipeline``: the current pipeline's whole-transcriptome-totals-plus-batch
  design, via the pipeline's own
  ``bin/inference_covariates.ensure_inference_covariates`` (never
  reimplemented here). An R run whose top-level obs already carries
  ``total_gene_umis``/``batch`` used this.

The MOI and control group are likewise never hardcoded:
``bin/resolve_inference_mode.py`` is run on the (possibly subsampled,
possibly reformulated) inference input to derive them from the assignments
actually present, same as the pipeline does on every other run.

Element results are keyed on (gene_id, intended_target_name, intended_target_chr,
intended_target_start, intended_target_end), the columns both pysceptre's and
R's per-element tables share verbatim (both trace back to the same
``pairs_to_test`` table, so no gene-id version stripping is needed here, unlike
``inference_pysceptre.py``'s own internal gene matching).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import mudata as mu
import numpy as np
import pandas as pd
from scipy import sparse, stats

REPO_ROOT = Path(__file__).resolve().parents[2]
BIN_DIR = REPO_ROOT / "bin"

ALPHA = 0.05
P_FLOOR = 1e-300
CLEAN_DELTA_LOG2FC = 0.01

# Per-subprocess timing/memory measurement. GNU /usr/bin/time -v
# reports wall clock time, user+system CPU seconds, and the *child's own*
# maximum resident set size in one block written to stderr -- one call, one
# subprocess, no accumulation across calls. The alternative,
# resource.getrusage(RUSAGE_CHILDREN), reports ru_maxrss as a running maximum
# over *every* child the parent has reaped since it started (not resettable
# between calls), which would conflate this subprocess's peak with every
# earlier one's when assignment runs once per measurement set in the same
# process -- /usr/bin/time -v avoids that ambiguity entirely, so it is used
# whenever present (checked once per call; the measurement is skipped, not
# faked, when the binary is missing from the node).
TIME_V_BIN = "/usr/bin/time"

# Greedy ".*" so the match backtracks to the LAST "):" on the line -- the
# label itself contains an inner, non-numeric "(h:mm:ss or m:ss):" that a
# lazy ".*?" would stop at instead of the real value that follows it.
TIME_V_WALL_RE = re.compile(r"Elapsed \(wall clock\) time.*\):\s*(\S+)")
TIME_V_MAXRSS_RE = re.compile(r"Maximum resident set size \(kbytes\):\s*(\d+)")
TIME_V_USER_RE = re.compile(r"User time \(seconds\):\s*([\d.]+)")
TIME_V_SYS_RE = re.compile(r"System time \(seconds\):\s*([\d.]+)")

# bin/inference_pysceptre.py prints one "<phase>: <N>s, ..." line per
# discovery/calibration phase (see its main(), e.g. "per-element discovery:
# 64s, 123 targets tested, ..."); this mirrors those three phase names
# exactly so a pipeline print-format change breaks this regex loudly instead
# of silently reporting zero phases.
INFERENCE_PHASE_RE = re.compile(
    r"^(per-element discovery|per-guide discovery|matched calibration): (\d+)s,",
    re.MULTILINE,
)
PHASE_STEP_NAMES = {
    "per-element discovery": "per_element_discovery",
    "per-guide discovery": "per_guide_discovery",
    "matched calibration": "matched_calibration",
}

# Gating thresholds: kappa and BH-call agreement are
# near-exact, so they gate; Spearman of -log10(p) does not, because null-pair
# p-values carry resampling noise from two independent RNGs and low-count
# genes differ slightly in NB dispersion estimation between implementations --
# neither is a parity defect. Pearson(log2_fc) gates instead: it is the
# quantity both methods actually agree on almost exactly once the reference
# formula matches (see --reference-formula below).
KAPPA_THRESHOLD = 0.95
BH_AGREEMENT_THRESHOLD = 0.95
PEARSON_LOG2FC_THRESHOLD = 0.99

ELEMENT_KEY_COLUMNS = [
    "gene_id",
    "intended_target_name",
    "intended_target_chr",
    "intended_target_start",
    "intended_target_end",
]


def log(message: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {message}", flush=True)


def get_pysceptre_version_info() -> dict:
    """pysceptre's own version and git commit, read from this process's environment.

    Correct whenever ``--python`` is this same interpreter (the common
    case: one pysceptre_060 env runs both this script and the CLIs it
    shells out to); if ``--python`` points elsewhere, this still reports
    *this* process's install, not necessarily the subprocess's -- there is
    no cheap way to ask a different interpreter for its package metadata
    without spawning it, which is not worth doing just for a version
    string. Duplicated (not imported) from
    ``build_comparison_report.py``'s identical helper -- these two
    validation scripts are deliberately decoupled (see this script's own
    module docstring and that script's ALPHA/P_FLOOR comment for the same
    policy elsewhere).
    """
    version = None
    commit = None
    try:
        import pysceptre

        version = getattr(pysceptre, "__version__", None)
    except ImportError:
        pass
    try:
        import importlib.metadata

        dist = importlib.metadata.distribution("pysceptre")
        direct_url_text = dist.read_text("direct_url.json")
        if direct_url_text:
            info = json.loads(direct_url_text)
            commit = info.get("vcs_info", {}).get("commit_id")
    except importlib.metadata.PackageNotFoundError:
        pass
    return {"version": version, "commit": commit}


def parse_time_v_elapsed(text: str) -> float:
    """'/usr/bin/time -v' elapsed wall clock time, '[h:]mm:ss[.cc]', to seconds."""
    parts = [float(p) for p in text.strip().split(":")]
    seconds = 0.0
    for part in parts:
        seconds = seconds * 60 + part
    return seconds


def parse_time_v_block(time_v_output: str) -> dict:
    """Wall seconds, CPU seconds (user+sys), and peak RSS (GiB) from '/usr/bin/time -v'.

    ``ru_maxrss``/"Maximum resident set size" from GNU time is in KiB on
    Linux (documented in ``man time``, and confirmed against this node's own
    GNU time 1.7 output) and is this one child's own peak, not a running
    maximum across children -- see the TIME_V_BIN comment above.
    """
    wall_match = TIME_V_WALL_RE.search(time_v_output)
    rss_match = TIME_V_MAXRSS_RE.search(time_v_output)
    user_match = TIME_V_USER_RE.search(time_v_output)
    sys_match = TIME_V_SYS_RE.search(time_v_output)
    if not (wall_match and rss_match and user_match and sys_match):
        raise ValueError(
            "could not parse '/usr/bin/time -v' output (expected a block with "
            "'Elapsed (wall clock) time', 'Maximum resident set size', 'User "
            f"time' and 'System time'); got:\n{time_v_output}"
        )
    return {
        "wall_s": parse_time_v_elapsed(wall_match.group(1)),
        "cpu_s": float(user_match.group(1)) + float(sys_match.group(1)),
        "peak_rss_gb": int(rss_match.group(1)) / 1024**2,
    }


def parse_inference_phase_timings(stdout_text: str) -> dict[str, float]:
    """Per-phase wall seconds from inference_pysceptre.py's own print lines.

    Returns a dict keyed by the clean step name (PHASE_STEP_NAMES), e.g.
    {"per_element_discovery": 64.0}; a phase absent from the text (e.g.
    --per-guide false skips "per-guide discovery") is simply absent from the
    returned dict, not an error.
    """
    return {
        PHASE_STEP_NAMES[match.group(1)]: float(match.group(2))
        for match in INFERENCE_PHASE_RE.finditer(stdout_text)
    }


def run_cli(
    script: str,
    args: list[str],
    cwd: Path,
    python_exe: str,
    measure: bool = False,
) -> dict | None:
    """Run one of the pipeline's bin/ CLIs as a subprocess with PYTHONPATH=bin.

    With ``measure=False`` (the default), behaves exactly as before: output
    streams straight to this process's own stdout/stderr, nothing is
    returned. With ``measure=True``, wraps the command in
    ``/usr/bin/time -v`` when that binary exists on this node (skipped, not
    faked, otherwise) to capture wall time, CPU time and peak RSS of the
    child; stdout/stderr are captured rather than streamed live (needed to
    both parse them and to keep '/usr/bin/time -v''s own stderr block out of
    the child's), then replayed to this process's streams so nothing already
    relied on (log visibility) is lost, just delayed until the subprocess
    exits. Returns a dict with keys ``stdout`` (str) and ``timing`` (the
    ``parse_time_v_block`` dict, or None if '/usr/bin/time' is unavailable).
    """
    cwd.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    existing = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = str(BIN_DIR) + (os.pathsep + existing if existing else "")
    env.setdefault("MPLBACKEND", "Agg")
    base_cmd = [python_exe, str(BIN_DIR / script)] + [str(a) for a in args]
    use_time_v = measure and Path(TIME_V_BIN).exists()
    cmd = ([TIME_V_BIN, "-v"] + base_cmd) if use_time_v else base_cmd
    log(f"running: {' '.join(cmd)} (cwd={cwd})")
    result = subprocess.run(
        cmd, cwd=cwd, env=env, check=False, capture_output=measure, text=True
    )
    if measure:
        if result.stdout:
            sys.stdout.write(result.stdout)
            sys.stdout.flush()
        if result.stderr:
            sys.stderr.write(result.stderr)
            sys.stderr.flush()
    if result.returncode != 0:
        raise RuntimeError(f"{script} exited {result.returncode}")
    if not measure:
        return None
    if not use_time_v:
        log(f"{TIME_V_BIN} not found on this node: {script} ran unmeasured")
        return {"stdout": result.stdout, "timing": None}
    return {"stdout": result.stdout, "timing": parse_time_v_block(result.stderr)}


def kappa_from_sparse(ours, ref) -> dict:
    """Cohen's kappa, percent agreement, and positive counts for two binary matrices.

    ``ours``/``ref`` are same-shape sparse matrices whose nonzero entries mark an
    assigned cell x guide pair (any nonzero value counts as "assigned"; values
    need not be exactly 1). Computed from nonzero counts alone (never densified),
    so this scales to the full reference matrices, not just the smoke subsample.
    """
    ours = sparse.csr_matrix(ours) != 0
    ref = sparse.csr_matrix(ref) != 0
    ours = ours.astype(np.int64)
    ref = ref.astype(np.int64)
    n = ours.shape[0] * ours.shape[1]
    tp = int(ours.multiply(ref).sum())
    n_ours = int(ours.sum())
    n_ref = int(ref.sum())
    tn = n - n_ours - n_ref + tp
    po = (tp + tn) / n if n else float("nan")
    p1, q1 = n_ours / n, n_ref / n
    pe = p1 * q1 + (1 - p1) * (1 - q1)
    kappa = (po - pe) / (1 - pe) if pe < 1 else float("nan")
    return {
        "kappa": kappa,
        "pct_agreement": po,
        "n_cells": ours.shape[0],
        "n_guides": ours.shape[1],
        "n_assigned_ours": n_ours,
        "n_assigned_ref": n_ref,
    }


def subsample_indices(n: int, n_keep: int | None, seed: int) -> np.ndarray | None:
    if n_keep is None or n_keep >= n:
        return None
    rng = np.random.default_rng(seed)
    return np.sort(rng.choice(n, size=n_keep, replace=False))


def compare_assignment_for_set(
    *,
    set_name: str,
    reference_dir: Path,
    work_dir: Path,
    python_exe: str,
    n_jobs: int,
    subsample_cells: int | None,
    seed: int,
) -> tuple[dict, dict | None]:
    """Run pysceptre assignment on one measurement set and score it against R.

    Returns ``(metrics, efficiency_row)``: ``efficiency_row`` is a dict with
    keys ``step, set, n_cpus, wall_s, cpu_s, peak_rss_gb``, or None
    when ``/usr/bin/time -v`` was not available to measure the subprocess.
    """
    prepare_path = reference_dir / "prepare" / f"{set_name}_mudata.h5mu"
    guide_output_path = reference_dir / "guide" / f"{set_name}_mudata_output.h5mu"
    if not prepare_path.exists():
        raise FileNotFoundError(prepare_path)
    if not guide_output_path.exists():
        raise FileNotFoundError(guide_output_path)

    run_dir = work_dir / f"assignment_{set_name}"
    run_dir.mkdir(parents=True, exist_ok=True)

    input_path = prepare_path
    cell_names = None
    idx = None
    mdata = mu.read_h5mu(prepare_path)
    idx = subsample_indices(mdata.n_obs, subsample_cells, seed)
    if idx is not None:
        log(f"{set_name}: subsampling {idx.size}/{mdata.n_obs} cells for assignment")
        mdata = mdata[idx].copy()
        input_path = run_dir / "subsampled_input.h5mu"
        mdata.write(input_path)
    cell_names = mdata.obs_names.to_numpy()
    n_guides_total = mdata.mod["guide"].n_vars
    del mdata

    out_mudata_path = run_dir / "mudata_output.h5mu"
    run_result = run_cli(
        "assign_grnas_pysceptre.py",
        [
            input_path,
            out_mudata_path,
            "--outdir",
            run_dir / "tables",
            "--n-jobs",
            n_jobs,
        ],
        cwd=run_dir,
        python_exe=python_exe,
        measure=True,
    )
    efficiency_row = None
    if run_result["timing"] is not None:
        efficiency_row = {
            "step": "assignment",
            "set": set_name,
            "n_cpus": n_jobs,
            **run_result["timing"],
        }

    ours = mu.read_h5mu(out_mudata_path)
    ours_guide = ours.mod["guide"]
    ours_assignment = sparse.csr_matrix(ours_guide.layers["guide_assignment"])
    ours_guide_names = ours_guide.var_names.to_numpy()

    ref = mu.read_h5mu(guide_output_path, backed="r")
    ref_guide = ref.mod["guide"]
    row_idx = ref_guide.obs_names.get_indexer(cell_names)
    if (row_idx < 0).any():
        raise ValueError(
            f"{set_name}: {int((row_idx < 0).sum())} sampled cell(s) missing from "
            "the reference guide output -- prepare/ and guide/ do not agree on cells"
        )
    col_idx = ref_guide.var_names.get_indexer(ours_guide_names)
    if (col_idx < 0).any():
        raise ValueError(
            f"{set_name}: {int((col_idx < 0).sum())} guide(s) missing from the "
            "reference guide output"
        )
    ref_assignment = sparse.csr_matrix(ref_guide.layers["guide_assignment"])[row_idx][
        :, col_idx
    ]
    file_manager = getattr(ref, "file", None)
    if file_manager is not None:
        file_manager.close()

    metrics = kappa_from_sparse(ours_assignment, ref_assignment)
    metrics.update(
        {
            "set": set_name,
            "n_guides_total": n_guides_total,
            "subsampled": idx is not None,
        }
    )
    log(
        f"{set_name}: kappa={metrics['kappa']:.4f} pct_agreement={metrics['pct_agreement']:.4f} "
        f"n_cells={metrics['n_cells']} n_assigned_ours={metrics['n_assigned_ours']} "
        f"n_assigned_ref={metrics['n_assigned_ref']}"
    )
    return metrics, efficiency_row


def select_gene_subset(
    gene_var_names: pd.Index, pairs_gene_ids, n_genes: int, seed: int
) -> np.ndarray:
    """Up to n_genes gene indices, preferring genes pairs_to_test actually tests.

    Keeping the tested genes in a gene-subsampled smoke run means the smoke run
    still exercises the discovery path instead of dropping every pair to
    ``not_testable_gene_filtered``.
    """
    tested = pd.unique(pd.Series(pairs_gene_ids, dtype=object))
    tested_idx = np.flatnonzero(gene_var_names.isin(tested))
    if tested_idx.size >= n_genes:
        rng = np.random.default_rng(seed)
        return np.sort(rng.choice(tested_idx, size=n_genes, replace=False))
    rng = np.random.default_rng(seed)
    remaining = np.setdiff1d(np.arange(gene_var_names.size), tested_idx)
    n_fill = min(n_genes - tested_idx.size, remaining.size)
    fill = (
        rng.choice(remaining, size=n_fill, replace=False)
        if n_fill
        else np.array([], dtype=int)
    )
    return np.sort(np.concatenate([tested_idx, fill]).astype(int))


def build_sceptre_auto_obs(mdata) -> list[str]:
    """Rebuild obs to match sceptre's own auto formula on this gene panel.

    ``sceptre:::auto_construct_formula_object(cell_covariates,
    include_grna_covariates = FALSE)`` fits
    ``log(response_n_nonzero) + log(response_n_umis)``, computed by sceptre
    itself over the inference input's own genes -- no batch, no gRNA
    covariates. That is what an R run with no ``inference_mode.json`` and an
    empty top-level ``obs`` used (see ``--reference-formula`` in the module
    docstring); the current pipeline's ``prepare_inference.py`` instead
    writes whole-transcriptome totals (from ``gene.obs``, computed before any
    gene-panel restriction) plus ``batch``, a different model. Column names
    are chosen so ``build_design_matrix``'s own log/categorical lists pick
    them up with no further wiring: ``total_gene_umis`` and
    ``num_expressed_genes`` are exactly ``DESIGN_LOG_COLS`` entries, and
    naming neither ``total_guide_umis`` nor ``batch`` means neither term
    enters the design, matching sceptre's auto formula exactly.

    Computed over ``mdata.mod['gene'].X`` as it stands when this is called,
    so call it after any gene subsampling: the point is to condition on
    whatever gene panel this run is actually testing, the same thing
    sceptre's own formula does.
    """
    gene_x = sparse.csr_matrix(mdata.mod["gene"].X)  # cells x genes
    response_n_umis = np.asarray(gene_x.sum(axis=1)).ravel()
    response_n_nonzero = np.asarray((gene_x > 0).sum(axis=1)).ravel()
    mdata.obs = pd.DataFrame(
        {
            "total_gene_umis": response_n_umis.astype(float),
            "num_expressed_genes": response_n_nonzero.astype(float),
        },
        index=mdata.obs_names,
    )
    return ["total_gene_umis", "num_expressed_genes"]


def prepare_inference_input(
    *,
    reference_dir: Path,
    work_dir: Path,
    subsample_cells: int | None,
    subsample_genes: int | None,
    seed: int,
    reference_formula: str,
) -> Path:
    """Adapt R's pooled inference input to the schema inference_pysceptre.py reads.

    ``reference_formula='pipeline'`` materializes the shared top-level obs
    covariates with the pipeline's own ``ensure_inference_covariates`` (never
    reimplemented here): whole-transcriptome totals plus ``batch``.
    ``reference_formula='sceptre_auto'`` (the default) instead rebuilds obs to
    match sceptre's own auto formula over this run's own gene panel, via
    ``build_sceptre_auto_obs`` -- see the README for which R run era used
    which formula and how to tell them apart. Either way this optionally
    subsamples cells and genes for the smoke check, and writes the adapted
    file under work_dir; it never touches the reference directory.
    """
    if reference_formula not in ("pipeline", "sceptre_auto"):
        raise ValueError(f"unknown --reference-formula {reference_formula!r}")

    sys.path.insert(0, str(BIN_DIR))
    from inference_covariates import ensure_inference_covariates

    src = reference_dir / "prepare" / "mudata_inference_input.h5mu"
    log(f"reading {src}")
    mdata = mu.read_h5mu(src)

    written: list[str] | None = None
    if reference_formula == "pipeline":
        written = ensure_inference_covariates(mdata)
        log(f"materialized top-level obs covariates (pipeline formula): {written}")

    # mudata's own obs merging (triggered by `mdata[idx].copy()`,
    # `mu.MuData(...)`, and again by the subprocess's own `read_h5mu`) pulls
    # every gene.obs/guide.obs column into the top-level obs: unprefixed when
    # a column agrees across modalities (e.g. "corrected_barcode", identical
    # by construction), prefixed "gene:"/"guide:" when it does not (e.g.
    # "batch" itself here -- the two modalities name the same measurement-set
    # partition differently, see the README). Either way it reappears in
    # mdata.obs, which is exactly the frame inference_pysceptre.py's
    # build_design_matrix treats as the covariate table: a string column
    # ("gene:batch") crashes it outright, and a numeric duplicate
    # ("gene:total_gene_umis" alongside the canonical "total_gene_umis") would
    # silently add covariates R's formula never had. Neither
    # inference_pysceptre.py nor resolve_inference_mode.py reads gene.obs or
    # guide.obs for anything (both work from mdata.obs and the X matrices/
    # guide_assignment layer alone), so the clean fix is to carry no columns
    # there at all in the adapted copy, in either formula mode.
    mdata.mod["gene"].obs = pd.DataFrame(index=mdata.mod["gene"].obs_names)
    mdata.mod["guide"].obs = pd.DataFrame(index=mdata.mod["guide"].obs_names)

    cell_idx = subsample_indices(mdata.n_obs, subsample_cells, seed)
    if cell_idx is not None:
        log(f"subsampling {cell_idx.size}/{mdata.n_obs} cells for inference")
        mdata = mdata[cell_idx].copy()

    if subsample_genes is not None and subsample_genes < mdata.mod["gene"].n_vars:
        pairs = pd.DataFrame(mdata.uns["pairs_to_test"])
        gene_idx = select_gene_subset(
            mdata.mod["gene"].var_names, pairs["gene_id"], subsample_genes, seed
        )
        log(
            f"subsampling {gene_idx.size}/{mdata.mod['gene'].n_vars} genes for inference"
        )
        gene_subset = mdata.mod["gene"][:, gene_idx].copy()
        rebuilt = mu.MuData({"gene": gene_subset, "guide": mdata.mod["guide"]})
        rebuilt.uns = mdata.uns.copy()
        rebuilt.obs = mdata.obs.copy()
        mdata = rebuilt

    if reference_formula == "sceptre_auto":
        # Computed after cell/gene subsampling, over the gene panel this run
        # actually tests -- the same population sceptre's own auto formula
        # would see on an unsubsampled run.
        written = build_sceptre_auto_obs(mdata)
        log(f"rebuilt top-level obs to match sceptre's auto formula: {written}")

    # Cell (and, via the MuData rebuild above, gene) subsetting re-runs MuData's
    # own common-column detection, which silently pulls any column that happens
    # to agree across modalities -- harmless gene:batch/guide:batch mismatches
    # aside, "corrected_barcode" is identical in both modalities by construction
    # and resurfaces unprefixed in mdata.obs once that happens. inference_pysceptre.py's
    # build_design_matrix treats every mdata.obs column outside the log/categorical
    # lists as an extra numeric covariate, so a stray string column there is a
    # crash, not a silent no-op. Keep only the covariates it is meant to see,
    # once, right before writing.
    mdata.obs = mdata.obs[written].copy()

    out_path = work_dir / "mudata_inference_input_adapted.h5mu"
    work_dir.mkdir(parents=True, exist_ok=True)
    mdata.write(out_path)
    return out_path


def resolve_mode_json(adapted_mudata: Path, work_dir: Path, python_exe: str) -> Path:
    mode_path = work_dir / "inference_mode.json"
    run_cli(
        "resolve_inference_mode.py",
        ["--mudata", adapted_mudata, "--output", mode_path],
        cwd=work_dir,
        python_exe=python_exe,
    )
    mode = json.loads(mode_path.read_text())
    log(
        f"resolved inference mode: analysis_moi={mode.get('analysis_moi')!r} "
        f"sceptre_control_group={mode.get('sceptre_control_group')!r}"
    )
    return mode_path


def run_pysceptre_inference(
    *,
    adapted_mudata: Path,
    mode_json: Path,
    run_dir: Path,
    python_exe: str,
    n_jobs: int,
) -> tuple[Path, list[dict]]:
    """Run inference_pysceptre.py and return (per-element output path, efficiency rows).

    ``efficiency rows`` has one row for the whole subprocess
    (``step="inference_total"``, with measured wall/cpu/peak-RSS) plus one
    row per phase the CLI printed timing for (``per_element_discovery``,
    ``per_guide_discovery``, ``matched_calibration``; wall seconds only --
    CPU time and peak RSS are not separable per phase from one
    '/usr/bin/time -v' measurement of the whole process, so those columns
    are left NaN for phase rows, not estimated). Empty when
    '/usr/bin/time -v' was unavailable.
    """
    run_dir.mkdir(parents=True, exist_ok=True)
    run_result = run_cli(
        "inference_pysceptre.py",
        [
            adapted_mudata,
            "--mode-json",
            mode_json,
            "--outdir",
            run_dir,
            "--n-jobs",
            n_jobs,
            "--min-cells-per-target",
            0,
            "--n-nonzero-trt",
            0,
            "--n-nonzero-cntrl",
            0,
            "--cellwise-source",
            "response_matrix",
        ],
        cwd=run_dir,
        python_exe=python_exe,
        measure=True,
    )
    efficiency_rows: list[dict] = []
    if run_result["timing"] is not None:
        efficiency_rows.append(
            {
                "step": "inference_total",
                "set": "pooled",
                "n_cpus": n_jobs,
                **run_result["timing"],
            }
        )
        phase_wall_s = parse_inference_phase_timings(run_result["stdout"])
        for phase_step, wall_s in phase_wall_s.items():
            efficiency_rows.append(
                {
                    "step": phase_step,
                    "set": "pooled",
                    "n_cpus": n_jobs,
                    "wall_s": wall_s,
                    "cpu_s": float("nan"),
                    "peak_rss_gb": float("nan"),
                }
            )
    return run_dir / "pysceptre_per_element_output.tsv.gz", efficiency_rows


def _neglog10(p: np.ndarray) -> np.ndarray:
    return -np.log10(np.clip(p, P_FLOOR, 1.0))


def compute_agreement_metrics(
    tested: pd.DataFrame,
    *,
    suffix_pysceptre: str = "_pysceptre",
    suffix_r: str = "_r",
) -> dict:
    """Every inference-agreement metric, from one already-tested per-pair table.

    The single implementation both this script's own gating
    (``compare_inference``, below) and ``build_comparison_report.py``'s
    shared report read from: before this, the two
    had separately reimplemented the same math with a subtly different
    BH-agreement definition, so the report could print a different "BH
    agreement" number than the one the gate had actually decided on.

    ``tested`` must already be restricted to the pairs both methods
    tested -- a non-null p-value on both sides (this function does no
    p-value filtering itself, only the metric math; ``len(tested)``
    becomes ``n_tested`` in the returned dict). Column names are
    ``log2_fc{suffix}``, ``p_value{suffix}``, ``q_value{suffix}`` for each
    of ``suffix_pysceptre``/``suffix_r`` -- e.g. "log2_fc_pysceptre" and
    "log2_fc_r" with the defaults, matching both callers' own merge
    suffixes.

    BH agreement definition: a pair counts as BH-tested only when *both*
    sides have a finite (non-NaN) q-value -- a one-sided-missing q-value
    must never silently read as an agreeing "not significant" pair on both
    sides, which comparing ``NaN < alpha`` on only the present side would
    otherwise produce (``NaN < alpha`` is ``False``, the same result a
    genuinely-not-significant q-value gives). Agreement = (both
    significant + both not significant) / n BH-tested, over that same
    BH-tested subset only -- not the possibly-larger p-value-tested subset
    ``n_tested`` counts.

    Spearman of -log10(p) and of log2 fold change are reported but do not
    gate: null-pair p-values carry resampling noise
    from two independent RNGs, and low-count genes differ slightly in NB
    dispersion estimation between implementations, neither a parity defect.
    Pearson(log2_fc) gates instead, since it is close to exact once both
    methods fit the same formula. ``spearman_neglog10p_clean`` restricts the
    -log10(p) correlation to pairs whose |log2_fc delta| is small
    (``CLEAN_DELTA_LOG2FC``), to show the correlation holds once the
    handful of genuinely noisy pairs are set aside.
    """
    log2fc_py_col = f"log2_fc{suffix_pysceptre}"
    log2fc_r_col = f"log2_fc{suffix_r}"
    p_py_col = f"p_value{suffix_pysceptre}"
    p_r_col = f"p_value{suffix_r}"
    q_py_col = f"q_value{suffix_pysceptre}"
    q_r_col = f"q_value{suffix_r}"

    metrics: dict = {
        "n_tested": len(tested),
        "pearson_log2fc": float("nan"),
        "spearman_log2fc": float("nan"),
        "spearman_neglog10p": float("nan"),
        "spearman_neglog10p_clean": float("nan"),
        "median_abs_delta_log2fc": float("nan"),
        "max_abs_delta_log2fc": float("nan"),
        "n_clean_pairs": 0,
        "n_bh_tested": 0,
        "bh_both_significant": float("nan"),
        "bh_only_pysceptre_significant": float("nan"),
        "bh_only_r_significant": float("nan"),
        "bh_neither_significant": float("nan"),
        "bh_agreement_frac": float("nan"),
    }
    if metrics["n_tested"] == 0:
        return metrics

    log2fc_py = tested[log2fc_py_col].to_numpy(dtype=float)
    log2fc_r = tested[log2fc_r_col].to_numpy(dtype=float)
    neglog10p_py = _neglog10(
        pd.to_numeric(tested[p_py_col], errors="coerce").to_numpy()
    )
    neglog10p_r = _neglog10(pd.to_numeric(tested[p_r_col], errors="coerce").to_numpy())
    delta_log2fc = log2fc_py - log2fc_r

    metrics["pearson_log2fc"], _ = stats.pearsonr(log2fc_py, log2fc_r)
    metrics["spearman_log2fc"], _ = stats.spearmanr(log2fc_py, log2fc_r)
    metrics["spearman_neglog10p"], _ = stats.spearmanr(neglog10p_py, neglog10p_r)
    metrics["median_abs_delta_log2fc"] = float(np.median(np.abs(delta_log2fc)))
    metrics["max_abs_delta_log2fc"] = float(np.max(np.abs(delta_log2fc)))

    clean_mask = np.abs(delta_log2fc) < CLEAN_DELTA_LOG2FC
    n_clean = int(clean_mask.sum())
    metrics["n_clean_pairs"] = n_clean
    if n_clean >= 2:
        metrics["spearman_neglog10p_clean"], _ = stats.spearmanr(
            neglog10p_py[clean_mask], neglog10p_r[clean_mask]
        )

    q_py = pd.to_numeric(tested[q_py_col], errors="coerce")
    q_r = pd.to_numeric(tested[q_r_col], errors="coerce")
    bh_mask = (q_py.notna() & q_r.notna()).to_numpy()
    n_bh_tested = int(bh_mask.sum())
    metrics["n_bh_tested"] = n_bh_tested
    if n_bh_tested:
        sig_py = (q_py.to_numpy()[bh_mask] < ALPHA).astype(bool)
        sig_r = (q_r.to_numpy()[bh_mask] < ALPHA).astype(bool)
        both_sig = int((sig_py & sig_r).sum())
        only_py = int((sig_py & ~sig_r).sum())
        only_r = int((~sig_py & sig_r).sum())
        neither = int((~sig_py & ~sig_r).sum())
        metrics["bh_both_significant"] = both_sig
        metrics["bh_only_pysceptre_significant"] = only_py
        metrics["bh_only_r_significant"] = only_r
        metrics["bh_neither_significant"] = neither
        metrics["bh_agreement_frac"] = (both_sig + neither) / n_bh_tested

    return metrics


def compare_inference(ours_path: Path, ref_path: Path) -> tuple[dict, pd.DataFrame]:
    """Score pysceptre's per-element table against R's over their shared pairs.

    The actual metric math is compute_agreement_metrics, above; this
    function is just the IO (reading both per-element tables, merging them
    on the shared key columns) and the mapping onto this validation
    script's own parity_summary.tsv metric names.
    """
    ours = pd.read_csv(ours_path, sep="\t")
    ref = pd.read_csv(ref_path, sep="\t")
    for col in ("intended_target_start", "intended_target_end"):
        ours[col] = pd.to_numeric(ours[col], errors="coerce")
        ref[col] = pd.to_numeric(ref[col], errors="coerce")
    for col in ("gene_id", "intended_target_name", "intended_target_chr"):
        ours[col] = ours[col].astype(str)
        ref[col] = ref[col].astype(str)

    merged = ours.merge(
        ref, on=ELEMENT_KEY_COLUMNS, how="inner", suffixes=("_pysceptre", "_r")
    )
    n_shared = len(merged)

    both_tested = merged["p_value_pysceptre"].notna() & merged["p_value_r"].notna()
    tested = merged.loc[both_tested].copy()
    n_tested = len(tested)
    if n_tested:
        tested["neglog10p_pysceptre"] = _neglog10(
            tested["p_value_pysceptre"].to_numpy()
        )
        tested["neglog10p_r"] = _neglog10(tested["p_value_r"].to_numpy())
        tested["abs_delta_log2fc"] = (
            tested["log2_fc_pysceptre"] - tested["log2_fc_r"]
        ).abs()

    agreement = compute_agreement_metrics(tested)

    metrics = {
        "n_shared_pairs": n_shared,
        "n_shared_pairs_both_tested": agreement["n_tested"],
        "spearman_neglog10p": agreement["spearman_neglog10p"],
        "spearman_log2fc": agreement["spearman_log2fc"],
        "pearson_log2fc": agreement["pearson_log2fc"],
        "median_abs_delta_log2fc": agreement["median_abs_delta_log2fc"],
        "max_abs_delta_log2fc": agreement["max_abs_delta_log2fc"],
        "n_clean_pairs": agreement["n_clean_pairs"],
        "spearman_neglog10p_clean": agreement["spearman_neglog10p_clean"],
        "bh_agreement_frac": agreement["bh_agreement_frac"],
    }
    log(
        f"inference: n_shared={n_shared} n_tested_both={n_tested} "
        f"spearman(-log10 p)={metrics['spearman_neglog10p']:.4f} "
        f"spearman(log2fc)={metrics['spearman_log2fc']:.4f} "
        f"pearson(log2fc)={metrics['pearson_log2fc']:.4f} "
        f"median|d log2fc|={metrics['median_abs_delta_log2fc']:.4f} "
        f"max|d log2fc|={metrics['max_abs_delta_log2fc']:.4f} "
        f"spearman_clean(-log10 p)={metrics['spearman_neglog10p_clean']:.4f} "
        f"(n_clean={agreement['n_clean_pairs']}) "
        f"bh_agreement={metrics['bh_agreement_frac']:.4f} "
        f"(n_bh_tested={agreement['n_bh_tested']})"
    )
    return metrics, tested


def make_scatter_plots(tested: pd.DataFrame, outdir: Path, save: bool) -> None:
    import matplotlib.pyplot as plt
    from plot_style import SINGLE_COLOR, save_figure, set_style

    set_style()

    fig, ax = plt.subplots(1, 1, figsize=(5, 5))
    ax.scatter(
        tested["neglog10p_r"],
        tested["neglog10p_pysceptre"],
        s=12,
        color=SINGLE_COLOR,
        alpha=0.5,
        linewidth=0,
    )
    lo = min(tested["neglog10p_r"].min(), tested["neglog10p_pysceptre"].min())
    hi = max(tested["neglog10p_r"].max(), tested["neglog10p_pysceptre"].max())
    ax.plot([lo, hi], [lo, hi], color="black", linewidth=1, linestyle="--")
    rho, _ = stats.spearmanr(tested["neglog10p_r"], tested["neglog10p_pysceptre"])
    ax.set_xlabel("R SCEPTRE, -log10(p value)")
    ax.set_ylabel("pysceptre, -log10(p value)")
    ax.set_title("Per-element discovery p value, R SCEPTRE versus pysceptre")
    ax.text(
        0.05,
        0.95,
        f"Spearman rho = {rho:.3f}\nn = {len(tested)}",
        transform=ax.transAxes,
        ha="left",
        va="top",
    )
    save_figure(
        fig,
        outdir,
        "neglog10p_scatter",
        tested[ELEMENT_KEY_COLUMNS + ["neglog10p_r", "neglog10p_pysceptre"]],
        save=save,
    )

    fig2, ax2 = plt.subplots(1, 1, figsize=(5, 5))
    ax2.scatter(
        tested["log2_fc_r"],
        tested["log2_fc_pysceptre"],
        s=12,
        color=SINGLE_COLOR,
        alpha=0.5,
        linewidth=0,
    )
    lo2 = min(tested["log2_fc_r"].min(), tested["log2_fc_pysceptre"].min())
    hi2 = max(tested["log2_fc_r"].max(), tested["log2_fc_pysceptre"].max())
    ax2.plot([lo2, hi2], [lo2, hi2], color="black", linewidth=1, linestyle="--")
    rho_fc, _ = stats.spearmanr(tested["log2_fc_r"], tested["log2_fc_pysceptre"])
    ax2.set_xlabel("R SCEPTRE, log2 fold change")
    ax2.set_ylabel("pysceptre, log2 fold change")
    ax2.set_title("Per-element log2 fold change, R SCEPTRE versus pysceptre")
    ax2.text(
        0.05,
        0.95,
        f"Spearman rho = {rho_fc:.3f}\nn = {len(tested)}",
        transform=ax2.transAxes,
        ha="left",
        va="top",
    )
    save_figure(
        fig2,
        outdir,
        "log2fc_scatter",
        tested[ELEMENT_KEY_COLUMNS + ["log2_fc_r", "log2_fc_pysceptre"]],
        save=save,
    )


def assignment_check(set_name: str, metrics: dict) -> tuple[str, float, float, bool]:
    """The one gating check for an assignment-parity run: kappa >= threshold."""
    passed = metrics["kappa"] >= KAPPA_THRESHOLD
    return (f"assignment kappa ({set_name})", metrics["kappa"], KAPPA_THRESHOLD, passed)


def inference_checks(metrics: dict) -> list[tuple[str, float, float, bool]]:
    """The gating checks for an inference-parity run.

    Pearson(log2_fc) and the BH-call agreement fraction gate; Spearman of
    -log10(p) and of log2_fc are reported in parity_summary.tsv but do not
    (see compare_inference's docstring for why).
    """
    pass_pearson_fc = metrics["pearson_log2fc"] >= PEARSON_LOG2FC_THRESHOLD
    pass_bh = metrics["bh_agreement_frac"] >= BH_AGREEMENT_THRESHOLD
    return [
        (
            "inference Pearson(log2_fc)",
            metrics["pearson_log2fc"],
            PEARSON_LOG2FC_THRESHOLD,
            pass_pearson_fc,
        ),
        (
            "inference BH agreement",
            metrics["bh_agreement_frac"],
            BH_AGREEMENT_THRESHOLD,
            pass_bh,
        ),
    ]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--reference-dir",
        required=True,
        help="an R SCEPTRE run's output root (contains prepare/, guide/, inference/)",
    )
    parser.add_argument(
        "--sets",
        required=True,
        help="comma-separated measurement set ids to check assignment parity on "
        "(required: there is no dataset-specific default)",
    )
    parser.add_argument(
        "--outdir", required=True, help="where tables, plots and work files go"
    )
    parser.add_argument("--n-jobs", type=int, default=1)
    parser.add_argument(
        "--subsample-cells",
        type=int,
        default=None,
        help="cap cells per file for a fast smoke check; omit for the full comparison",
    )
    parser.add_argument(
        "--subsample-genes",
        type=int,
        default=None,
        help="cap genes in the inference run (assignment is unaffected)",
    )
    parser.add_argument(
        "--reference-formula",
        choices=("sceptre_auto", "pipeline"),
        default="sceptre_auto",
        help=(
            "inference design to reproduce: sceptre_auto (default) rebuilds obs to "
            "sceptre's own auto formula over this run's gene panel, no batch/gRNA "
            "terms (an R run with an empty top-level obs and no inference_mode.json "
            "used this); pipeline keeps today's whole-transcriptome-totals + batch "
            "design (an R run whose top-level obs already carries those covariates "
            "used this). See the README for how to tell which a given reference run is."
        ),
    )
    parser.add_argument("--skip-assignment", action="store_true")
    parser.add_argument("--skip-inference", action="store_true")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument(
        "--python",
        default=sys.executable,
        help="python interpreter to run the pysceptre CLIs with (default: this interpreter)",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    reference_dir = Path(args.reference_dir)
    outdir = Path(args.outdir)
    work_dir = outdir / "work"
    outdir.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)
    sets = [s.strip() for s in args.sets.split(",") if s.strip()]

    rows = []
    checks = []
    efficiency_rows = []

    # Run metadata: the report builder
    # needs to state which --reference-formula a given parity run actually
    # used, rather than leaving the reader to guess or re-derive it from
    # the schema notes in README.md. "stage"="meta" rows carry strings, not
    # the usual numeric metric values; build_comparison_report.py reads
    # them separately (its load_meta), never through the numeric-only
    # lookups the other stages use.
    version_info = get_pysceptre_version_info()
    for metric, value in (
        ("reference_formula", args.reference_formula),
        ("pysceptre_version", version_info.get("version")),
        ("pysceptre_commit", version_info.get("commit")),
        ("n_jobs", args.n_jobs),
    ):
        rows.append(
            {
                "stage": "meta",
                "set": "run",
                "metric": metric,
                "value": value,
                "threshold": np.nan,
                "pass": np.nan,
            }
        )

    if args.skip_assignment:
        log("--skip-assignment set: no assignment parity computed")
    else:
        for set_name in sets:
            metrics, efficiency_row = compare_assignment_for_set(
                set_name=set_name,
                reference_dir=reference_dir,
                work_dir=work_dir,
                python_exe=args.python,
                n_jobs=args.n_jobs,
                subsample_cells=args.subsample_cells,
                seed=args.seed,
            )
            if efficiency_row is not None:
                efficiency_rows.append(efficiency_row)
            check = assignment_check(set_name, metrics)
            checks.append(check)
            passed = check[3]
            for metric_name, value in [
                ("kappa", metrics["kappa"]),
                ("pct_agreement", metrics["pct_agreement"]),
                ("n_cells", metrics["n_cells"]),
                ("n_guides_total", metrics["n_guides_total"]),
                ("n_assigned_ours", metrics["n_assigned_ours"]),
                ("n_assigned_ref", metrics["n_assigned_ref"]),
                ("subsampled", metrics["subsampled"]),
            ]:
                threshold = KAPPA_THRESHOLD if metric_name == "kappa" else np.nan
                pass_call = passed if metric_name == "kappa" else np.nan
                rows.append(
                    {
                        "stage": "assignment",
                        "set": set_name,
                        "metric": metric_name,
                        "value": value,
                        "threshold": threshold,
                        "pass": pass_call,
                    }
                )

    if args.skip_inference:
        log("--skip-inference set: no inference parity computed")
    else:
        adapted = prepare_inference_input(
            reference_dir=reference_dir,
            work_dir=work_dir,
            subsample_cells=args.subsample_cells,
            subsample_genes=args.subsample_genes,
            seed=args.seed,
            reference_formula=args.reference_formula,
        )
        mode_json = resolve_mode_json(adapted, work_dir, args.python)
        ours_element_path, inference_efficiency_rows = run_pysceptre_inference(
            adapted_mudata=adapted,
            mode_json=mode_json,
            run_dir=work_dir / "inference",
            python_exe=args.python,
            n_jobs=args.n_jobs,
        )
        efficiency_rows.extend(inference_efficiency_rows)
        ref_element_path = (
            reference_dir / "inference" / "sceptre_per_element_output.tsv.gz"
        )
        metrics, tested = compare_inference(ours_element_path, ref_element_path)

        inference_gating = inference_checks(metrics)
        checks.extend(inference_gating)
        gating_by_name = {
            "pearson_log2fc": inference_gating[0][3],
            "bh_agreement_frac": inference_gating[1][3],
        }

        for metric_name in (
            "n_shared_pairs",
            "n_shared_pairs_both_tested",
            "spearman_neglog10p",
            "spearman_log2fc",
            "pearson_log2fc",
            "median_abs_delta_log2fc",
            "max_abs_delta_log2fc",
            "n_clean_pairs",
            "spearman_neglog10p_clean",
            "bh_agreement_frac",
        ):
            threshold = {
                "pearson_log2fc": PEARSON_LOG2FC_THRESHOLD,
                "bh_agreement_frac": BH_AGREEMENT_THRESHOLD,
            }.get(metric_name, np.nan)
            pass_call = gating_by_name.get(metric_name, np.nan)
            rows.append(
                {
                    "stage": "inference",
                    "set": "pooled",
                    "metric": metric_name,
                    "value": metrics[metric_name],
                    "threshold": threshold,
                    "pass": pass_call,
                }
            )

        if len(tested):
            make_scatter_plots(tested, outdir / "plots", save=True)
            # Full per-pair table (both methods' log2fc, p, q and the
            # computed deltas), for build_comparison_report.py's
            # per_pair_comparison.tsv and BH 2x2 heatmap -- the scatter
            # plots' own *_data.tsv only carry the two columns each plot
            # needs, not p/q, so this is the one place those survive the run.
            per_pair_path = outdir / "per_pair_tested.tsv"
            tested.to_csv(per_pair_path, sep="\t", index=False)
            log(f"wrote {per_pair_path}")
        else:
            log("no pair tested on both sides: skipping scatter plots")

    summary = pd.DataFrame(rows)
    summary_path = outdir / "parity_summary.tsv"
    summary.to_csv(summary_path, sep="\t", index=False)
    log(f"wrote {summary_path}")

    if efficiency_rows:
        efficiency_columns = ["step", "set", "wall_s", "cpu_s", "peak_rss_gb", "n_cpus"]
        efficiency_df = pd.DataFrame(efficiency_rows)[efficiency_columns]
        efficiency_path = outdir / "efficiency_pysceptre.tsv"
        efficiency_df.to_csv(efficiency_path, sep="\t", index=False)
        log(f"wrote {efficiency_path}")
    else:
        log(
            f"{TIME_V_BIN} unavailable or both stages skipped: no efficiency_pysceptre.tsv written"
        )

    print("\n=== PASS/FAIL against the parity acceptance thresholds ===")
    overall_pass = True
    for name, value, threshold, passed in checks:
        status = "PASS" if passed else "FAIL"
        overall_pass = overall_pass and bool(passed)
        print(f"{status}: {name} = {value:.4f} (threshold {threshold:.2f})")
    if not checks:
        print("no thresholded metric computed (both stages skipped)")
    print(f"\nOverall: {'PASS' if overall_pass else 'FAIL'}")
    return 0 if overall_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
