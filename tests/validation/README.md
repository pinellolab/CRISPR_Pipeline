# R SCEPTRE versus pysceptre parity check

`compare_sceptre_pysceptre.py` is a validation script, not a CI test. It runs
the current `bin/assign_grnas_pysceptre.py` and `bin/inference_pysceptre.py`
against an *existing* R SCEPTRE run's own inputs, then scores pysceptre's
outputs against R's outputs for that same data. It never regenerates the R
run; `--reference-dir` is read-only throughout.

## Purpose

The pysceptre guide assignment and inference steps need one
piece of evidence before anything downstream trusts them: that pysceptre
reaches materially the same calls as R SCEPTRE on the same cells, guides and
pairs. This script is that evidence, run by hand whenever that needs
re-checking (a pysceptre upgrade, a formula change, a new reference dataset),
not on every push.

## Inputs

An R SCEPTRE run's output directory, with:

```
<reference-dir>/
  prepare/<SET>_mudata.h5mu            per-measurement-set assignment input (one per set)
  guide/<SET>_mudata_output.h5mu       R's guide.layers['guide_assignment']
  prepare/mudata_inference_input.h5mu  pooled inference input, with uns['pairs_to_test']
  inference/sceptre_per_element_output.tsv.gz   R's per-element discovery table
```

Nothing about this path is hardcoded; pass it with `--reference-dir`. The
script was developed and smoke-tested against an older R SCEPTRE run on a
different dataset from the one it will eventually validate against, so no
lab/cluster path to it is written into this repository -- pass it on the
command line.

## Schema notes (what the adaptation step is for)

The reference run predates two things the current pipeline's own
`bin/inference_covariates.py` and `bin/mudata_concat.py` now guarantee:

1. **The pooled inference input's top-level `obs` has no unprefixed
   `total_gene_umis` / `num_expressed_genes` / `total_guide_umis` / `batch`
   columns.** `inference_pysceptre.py` reads exactly those names off
   `mdata.obs`. The script calls the pipeline's own
   `bin/inference_covariates.ensure_inference_covariates` to materialize them
   (never reimplements that logic), the same call `bin/prepare_inference.py`
   makes on every other run.

2. **`gene.obs['batch']` and `guide.obs['batch']` disagree.** They are a 1:1
   relabeling of the same 8-way measurement-set partition (verified by
   crosstab: each gene-side id maps onto exactly one guide-side id and vice
   versa), not a different grouping of cells -- the RNA and guide-capture
   libraries for one measurement set simply carry different IGVF dataset
   accessions. `ensure_inference_covariates` resolves this by taking the
   `batch` value from whichever modality carries it first (gene, by its own
   convention); either choice encodes the same cell groups, so this does not
   change what the design matrix fits.

   A consequence of (1) and (2) together: once MuData re-derives the joint
   `obs` (on any `mdata[idx].copy()`, on building a fresh `MuData(...)`, and
   again on the next `read_h5mu`, all of which this script's adaptation step
   does at least once), every `gene.obs` / `guide.obs` column resurfaces in
   the top-level `obs` -- unprefixed where the two modalities agree
   (`corrected_barcode`, `concat_batch`: identical by construction) and
   prefixed `gene:` / `guide:` where they do not (`batch` itself, here).
   `inference_pysceptre.py`'s `build_design_matrix` treats every `mdata.obs`
   column outside its known log/categorical lists as an extra numeric
   covariate, so a stray `gene:batch` string column there is a crash, not a
   no-op, and a stray `gene:total_gene_umis` duplicate would silently add a
   covariate R's formula never had. The script's `prepare_inference_input`
   step works around this by clearing `gene.obs` and `guide.obs` down to just
   their index in the adapted copy it writes: neither
   `inference_pysceptre.py` nor `resolve_inference_mode.py` reads those
   frames for anything else, only the top-level `obs` and the `X` matrices /
   `guide_assignment` layer.

3. **No `inference_mode.json` ships with the reference run.** The script runs
   `bin/resolve_inference_mode.py` on the adapted inference input to derive
   `analysis_moi` and `sceptre_control_group` from the assignments actually
   present, the same way every other run does; nothing is hardcoded. On the
   reference data this resolves to `analysis_moi='high'`,
   `sceptre_control_group='complement'`, as expected from
   `max(guides per cell) > 1`.

4. **A genuine `inference_pysceptre.py` bug, not a schema issue:**
   `--cellwise-source response_matrix` (required for an apples-to-apples
   comparison with R's own cellwise QC population) called
   `pd.Index(...).isin(...).to_numpy()`; `Index.isin` already returns an
   `ndarray`, so the chained `.to_numpy()` raised `AttributeError` on any use
   of this flag, with or without this script. Fixed in
   `bin/inference_pysceptre.py` (one line, `git diff` shows only that line).

5. **Which inference design the reference R run actually fit --
   `--reference-formula`.** Point (1) above is about where the covariates
   *live* (`mdata.obs`); this is about what they actually *are*. A full,
   unsubsampled comparison on this reference run found the schema fixes
   above were not enough: the resulting Spearman(-log10 p) was only ~0.58.
   The root cause was a design mismatch, not a bug -- this reference R run
   (pipeline commit `3e89106`) fitted sceptre's own auto formula,
   `sceptre:::auto_construct_formula_object(cell_covariates,
   include_grna_covariates = FALSE)` = `log(response_n_nonzero) +
   log(response_n_umis)`, with those two response totals computed by
   sceptre itself over the inference input's own genes (734 here) and no
   `batch` or gRNA term at all, because this run's top-level `obs` was
   completely empty. `ensure_inference_covariates` instead reproduces the
   *current* pipeline's design: whole-transcriptome totals (from
   `gene.obs`, computed before any gene-panel restriction -- see
   `bin/inference_covariates.py`'s own docstring) plus `batch`. The two
   designs condition on different numbers for every cell, which is enough
   to move per-pair test statistics around even when both methods are
   otherwise correct.

   `--reference-formula` picks which design `prepare_inference_input`
   builds:
   - `sceptre_auto` (default): rebuilds `obs` to exactly sceptre's auto
     formula, via `build_sceptre_auto_obs` -- the per-cell UMI sum and
     nonzero-gene count over *this run's own* `gene.X` (so computed after
     any `--subsample-genes`, deliberately: the point is to condition on
     whatever gene panel this run is actually testing), no `batch`, no gRNA
     covariate. Closes the gap: a hypothesis test with this exact
     adaptation (`runs/parity/hypothesis_r_formula.py`) measured Spearman
     0.938, Pearson(log2_fc) 0.997, median \|delta log2_fc\| 0.006, BH
     agreement 1.0 on the full reference run.
   - `pipeline`: today's `ensure_inference_covariates` behaviour (point 1
     above), for a reference run whose own top-level `obs` already carries
     `total_gene_umis`/`batch` -- i.e. one that was itself produced by a
     pipeline commit at or after the point `bin/mudata_concat.py` started
     writing those columns.

   **How to tell which a given reference run needs:** open
   `prepare/mudata_inference_input.h5mu` and check `mdata.obs.columns`
   (`mu.read_h5mu(path, backed="r").obs.columns`). Empty, or missing
   `total_gene_umis`/`batch` entirely -> `sceptre_auto`. Already carries
   `total_gene_umis` and `batch` -> `pipeline`. When in doubt, the
   Spearman/Pearson numbers in `parity_summary.tsv` are also diagnostic: a
   correct formula choice on a real reference run should land well above
   0.9 on both; a wrong choice typically does not.

6. **Matching element results across schemas.** Per-element rows are keyed on
   `(gene_id, intended_target_name, intended_target_chr,
   intended_target_start, intended_target_end)` -- the columns pysceptre's and
   R's per-element tables share verbatim, because both trace back to the same
   `uns['pairs_to_test']` table (no Ensembl-version stripping is needed here,
   unlike `inference_pysceptre.py`'s own internal gene-id matching, which
   has to cope with a *different* mudata whose gene ids may carry a version
   suffix). Non-targeting guides never appear as rows in R's per-element or
   per-guide tables (R only tests targeting elements for discovery), so no
   NT-label reconciliation is needed for this join; it would only matter for a
   calibration-level comparison, which is out of scope here.

## What it computes

- **Assignment parity**, per measurement set in `--sets`: pysceptre's mixture
  assignment is run on that set's own `prepare/<SET>_mudata.h5mu` (matching
  R, which also assigned per set) with no extra covariates -- each per-set
  file's `batch` column is constant across its own cells, so it drops out of
  the design automatically, the same way a single-level categorical always
  does in `build_design_matrix`. The resulting `guide.layers['guide_assignment']`
  is compared cell-by-guide against R's own `guide/<SET>_mudata_output.h5mu`:
  Cohen's kappa (computed from sparse nonzero counts, never densified, so it
  scales to the full reference matrices), percent agreement, and the number
  of cells assigned at least one guide on each side.

- **Inference parity**, once, on the pooled `mudata_inference_input.h5mu`
  (adapted to R's actual design via `--reference-formula`, see schema note 5
  above): pysceptre's per-element discovery is run with R's settings
  (`--n-nonzero-trt 0 --n-nonzero-cntrl 0 --min-cells-per-target 0
  --cellwise-source response_matrix`, `side=both`, `skew_normal`, discovery
  only -- everything else at its pipeline default, which already matches the
  pysceptre reference values). Over the pairs both sides tested: Pearson and
  Spearman correlation of log2 fold change, Spearman correlation of
  -log10(p) (both over every tested pair and restricted to the pairs whose
  \|log2_fc delta\| is small, `spearman_neglog10p_clean`), the median and
  max absolute log2 fold-change delta, and the fraction of
  Benjamini-Hochberg calls (q < 0.05) that agree.

Both stages can be skipped independently (`--skip-assignment`,
`--skip-inference`) to rerun just one half or to regenerate the summary table
from a previous run's intermediate files.

## Outputs

Under `--outdir`:

- `parity_summary.tsv`: one row per metric, long format
  (`stage, set, metric, value, threshold, pass`). Thresholds and pass/fail are
  only populated for the metrics that actually gate (assignment kappa per
  set, inference Pearson(log2_fc), inference BH agreement; see "Acceptance
  thresholds" below for why); every other metric -- including both Spearman correlations,
  `spearman_neglog10p_clean`, the median/max \|delta log2_fc\|, percent
  agreement, and the various pair/cell counts -- is informational only and
  carries `NaN` in those columns. A `stage="meta"` block additionally records `reference_formula`, `pysceptre_version`,
  `pysceptre_commit` and `n_jobs` for this run, each as its own row with
  `set="run"` and a *string* `value` (not a metric, so not numeric);
  `build_comparison_report.py`'s `load_meta` reads these separately from
  the numeric metric lookups the other stages use, and states
  "not recorded" explicitly in its README when they are absent (an older
  parity run).
- `per_pair_tested.tsv`: every pair both methods tested, with both
  methods' full per-element columns (log2_fc, p_value, q_value, ...,
  suffixed `_r`/`_pysceptre`) plus the computed `neglog10p_r`/
  `_pysceptre` and `abs_delta_log2fc`. Only written when at least one pair
  was tested on both sides; `build_comparison_report.py` reads this for its
  `tables/per_pair_comparison.tsv` and the BH 2x2 heatmap.
- `efficiency_pysceptre.tsv`: `step, set, wall_s, cpu_s,
  peak_rss_gb, n_cpus` -- see "Timing and memory measurement" below for
  what each row means and how it is measured. Only written when
  `/usr/bin/time` exists on the node this script ran on; otherwise absent
  (not faked), and downstream consumers (`build_comparison_report.py`) are
  expected to treat that as "not measured", not an error.
- `plots/neglog10p_scatter.{png,pdf}` and `plots/log2fc_scatter.{png,pdf}`,
  each with its plotted values alongside as `plots/<stem>_data.tsv`, via the
  shared `bin/plot_style.set_style` / `save_figure`.
- `work/`: every intermediate file (adapted mudata, resolved
  `inference_mode.json`, each CLI's own per-run `outdir`), kept for
  inspection; this is scratch, not a deliverable, and is not cleaned up
  automatically.

## Timing and memory measurement

Every call to `assign_grnas_pysceptre.py` and `inference_pysceptre.py` is
wrapped in `GNU /usr/bin/time -v` (checked for at the path `/usr/bin/time`,
not just `time` off `$PATH`, so a shell builtin can never silently stand in
for it) rather than `resource.getrusage(RUSAGE_CHILDREN)`. The reason is
`ru_maxrss`: it is a running maximum over *every* child the calling process
has reaped so far, not resettable between calls and not per-child, so when
assignment runs once per measurement set in the same Python process,
`getrusage` after the second set's subprocess would report whichever of the
two sets used more memory, not that set's own peak. `/usr/bin/time -v`
instead reports one child's own wall clock time, user+system CPU seconds,
and "Maximum resident set size" (KiB on Linux, confirmed against this
node's own GNU time 1.7 output) in one block per call, with no accumulation
issue. When `/usr/bin/time` is missing from a node, the measurement is
skipped for that run (`efficiency_pysceptre.tsv` is not written, or is
written without that step's row), never approximated from `getrusage`
instead -- a partial, honestly-labelled measurement beats a technically
present but structurally wrong one.

`inference_pysceptre.py` additionally prints its own per-phase wall time
(`per-element discovery: <N>s, ...`, `per-guide discovery: <N>s, ...`,
`matched calibration: <N>s, ...`); this script parses those lines from the
subprocess's captured stdout (`parse_inference_phase_timings`) to add
phase-level rows to `efficiency_pysceptre.tsv` alongside the
whole-subprocess row. CPU time and peak RSS are not split across phases
(not separable from one `/usr/bin/time -v` measurement of the whole
process), so those columns are `NaN` for phase rows -- only wall time and
the whole-subprocess row carry them.

Measuring a subprocess (`run_cli(..., measure=True)`) changes one thing
about how its output is shown: instead of streaming straight to this
script's own stdout/stderr live, it is captured (needed to both parse it
and keep `/usr/bin/time -v`'s own stderr block separate from the child's),
then printed once the subprocess exits. Log lines still appear, just
delayed until that step finishes rather than line by line.

## Building a shareable comparison report

`build_comparison_report.py` turns one parity-check output directory (this
script's `--outdir`) plus the reference R run's Nextflow
`pipeline_info/execution_trace.txt` into a single, self-contained folder
meant to be copied and shared as-is -- tables, plots and a README/
CONCLUSIONS.txt, with every path inside written relative to that folder
(never an absolute path from this cluster). See that script's own
docstring for the full list of files it writes.

```bash
PYTHONPATH=bin MPLBACKEND=Agg \
  "<pysceptre_060_conda_env>/bin/python" \
  tests/validation/build_comparison_report.py \
  --parity-dir <scratch_outdir_from_the_parity_run_above> \
  --reference-trace <reference_dir>/../pipeline_info/execution_trace.txt \
  --outdir <shareable_report_dir>
```

It is read-only on both inputs and never re-runs the parity check itself.
A parity directory from an older version of the parity script (no
`efficiency_pysceptre.tsv`, no `per_pair_tested.tsv`) still produces every file; the pysceptre rows in
`tables/efficiency.tsv` are marked `measured = False` instead, and
`tables/per_pair_comparison.tsv`/the BH heatmap fall back to the scatter
plots' own saved data (log2fc and -log10(p) only, no raw p/q) or are
skipped with a logged reason, never crashing or fabricating a number.

The script also prints a PASS/FAIL line per thresholded metric and exits 1 if
any of them fails.

## Acceptance thresholds

| Metric                                | Threshold | Gates? |
| -------------------------------------- | --------- | ------ |
| Assignment Cohen's kappa, per set       | >= 0.95   | yes    |
| Inference BH (q < 0.05) call agreement  | >= 0.95   | yes    |
| Inference Pearson(log2_fc)              | >= 0.99   | yes    |
| Inference Spearman(-log10 p)            | reported  | no     |
| Inference Spearman(log2_fc)             | reported  | no     |
| Inference Spearman(-log10 p), clean subset (\|delta log2_fc\| < 0.01) | reported | no |
| Inference median / max \|delta log2_fc\| | reported  | no     |

Kappa and BH-call agreement are near-exact once the two methods see the same
cells, guides and design, so they gate. Spearman(-log10 p) and
Spearman(log2_fc) do not: null-pair p-values carry resampling noise from two
independent RNGs (pysceptre's and sceptre's resampling approximations draw
different random numbers for the same test), and low-count genes differ
slightly in negative-binomial dispersion estimation between the two
implementations -- neither is a parity defect, and either can pull a rank
correlation down without the methods actually disagreeing about anything
that matters. Pearson(log2_fc) gates instead: on the reference run (with the
correct `--reference-formula`, see schema note 5) it reached 0.997, the
quantity the two methods actually agree on almost exactly. The clean-subset
Spearman and the \|delta log2_fc\| summaries exist to show *why* the raw
Spearman can look lower than the methods' real agreement: on the reference
run, median \|delta log2_fc\| was 0.006 and restricting to the pairs within
that band brought Spearman(-log10 p) back up near 0.94.

A gating metric below threshold is a stop-and-investigate signal for the
pipeline, not a script bug by itself -- but see "Reading a smoke run's
numbers" below before concluding that from a subsampled run, and see schema
note 5 before concluding that from a run that used the wrong
`--reference-formula`.

## How to run

### Interactive smoke check (subsampled, a few minutes)

Use `--subsample-cells` and `--subsample-genes` to cut runtime down for a
quick correctness check of the script itself -- on an interactive node this
keeps the whole run (assignment + inference, both subprocesses) well under
20 minutes. `--n-jobs` should not exceed the CPUs on the node/allocation
actually running this (3 on a typical interactive session).

```bash
PYTHONPATH=bin MPLBACKEND=Agg \
  "<pysceptre_060_conda_env>/bin/python" \
  tests/validation/compare_sceptre_pysceptre.py \
  --reference-dir /path/to/an/r_sceptre_run \
  --sets IGVFDS3689MIZU \
  --outdir "<scratch_dir>/pysceptre_parity_smoke/run1" \
  --n-jobs 2 \
  --subsample-cells 4000 \
  --subsample-genes 150 \
  --seed 0
```

`<pysceptre_060_conda_env>` is the conda environment pinned by
`modules/local/guide_assignment_pysceptre/environment.yml` (pysceptre 0.6.0,
python 3.11); resolve it the same way the pipeline's own config does, rather
than hardcoding a path here.

The default `--reference-formula sceptre_auto` is right for the reference
run this script was developed against (no `inference_mode.json`, empty
top-level `obs`); pass `--reference-formula pipeline` instead if the
reference run's own `mudata_inference_input.h5mu` already carries
`total_gene_umis`/`batch` in its top-level `obs` (schema note 5 above).

### Full comparison (sbatch)

Omit `--subsample-cells` / `--subsample-genes` for the full comparison -- on
the full `prepare/mudata_inference_input.h5mu` (~205k cells x 734 genes) and
the largest per-set assignment files (up to ~1.6 GB each), this needs real
memory and a job, not an interactive session. Submit one job per measurement
set you want assignment parity for, or list them together in `--sets`
(comma-separated) to run them from a single job sequentially; inference runs
once regardless of how many sets `--sets` names.

```bash
#!/bin/bash
#SBATCH --job-name=pysceptre-parity
#SBATCH --time=04:00:00          # adjust from the smoke run's per-stage timing
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --partition=<partition>
#SBATCH --output=<logs_dir>/pysceptre-parity-%j.log

set -euo pipefail
cd <repo_root>
export PYTHONPATH=bin
export MPLBACKEND=Agg

"<pysceptre_060_conda_env>/bin/python" \
  tests/validation/compare_sceptre_pysceptre.py \
  --reference-dir <reference_dir> \
  --sets IGVFDS3689MIZU,IGVFDS2013SMCO,IGVFDS2018NMHT,IGVFDS2164WYWS,IGVFDS3967WXNG,IGVFDS5559ISZQ,IGVFDS6808AMLY,IGVFDS9742IXST \
  --outdir <scratch_outdir> \
  --reference-formula sceptre_auto \
  --n-jobs "$SLURM_CPUS_PER_TASK"
```

(`--reference-formula` defaults to `sceptre_auto` and is spelled out here only for clarity; pass `pipeline` instead if this reference run's own top-level `obs` already carries `total_gene_umis`/`batch`, per schema note 5.)

Request memory from what the largest reference `prepare/<SET>_mudata.h5mu`
and `prepare/mudata_inference_input.h5mu` need loaded whole (a few times the
file's on-disk size is a safe starting point for a MuData with several dense
`obs` columns plus its sparse matrices); >= 64 GB is a reasonable floor
for this step on the full reference.

## Reading a smoke run's numbers

A subsampled run's PASS/FAIL line is not the acceptance gate -- the
thresholds assume the full reference population, where there are enough
cells per target and enough tested pairs for Pearson(log2_fc) and the BH
agreement fraction to be meaningful. At `--subsample-cells 4000
--subsample-genes 150` on the smallest reference set, typically only a
double-digit number of pairs pass pairwise QC on both sides, nowhere near
enough for a reliable correlation; a smoke run reporting a low
Pearson/Spearman or an unstable kappa is expected and does not by itself
indicate a problem with pysceptre or with this script. What the smoke run is
actually for is confirming that:

- both subprocesses run to completion against this reference data's schema
  (no crash, no silently-wrong design matrix);
- `parity_summary.tsv` and both plots are written with the right columns and
  shapes;
- the printed PASS/FAIL table reads as expected, given the smoke sample size.

Treat a crash or a missing output file as a real finding from a smoke run;
treat the metric values themselves as not yet meaningful until the full run.
