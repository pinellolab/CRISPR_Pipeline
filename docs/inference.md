# Inference, covariates, and calibration

The default inference runs local/cis R SCEPTRE, local/cis PerTurbo and global/trans PerTurbo from the same final raw-count, guide-assigned MuData. The current PerTurbo local path passes explicit `--pairs-to-test`; the global path tests its full configured universe. A pair absent from local results may have been excluded by distance, missing guide/element metadata, gene filtering, or insufficient supporting cells—it is not automatically a negative result.

`INFERENCE_target_guide_pairing_strategy` selects the local candidate pairs; `INFERENCE_max_target_distance_bp` defaults to 1 Mb. `QC_min_cells_per_gene` is a **fraction** of retained cells (default 0.05), not a count, and acts after cell QC. `QC_target_gene_rescue` can retain sufficiently observed intended target genes under explicit support thresholds. Changes to these settings change the tested universe and FDR family; record them before comparing methods or published results.

The shared covariate design includes log RNA depth and, by default, batch, detected genes and log guide UMIs. Optional mitochondrial fraction, ribosomal fraction, and assigned guide count are configurable. `cov_*` samplesheet columns are measurement-set covariates; `external_*` continuation columns are per-cell numeric covariates. Both methods receive validated requested terms. A set-level `cov_day` is typically collinear with the full measurement-set batch effect, so the pipeline rejects that design rather than silently dropping it. See [covariates](samplesheet_covariates.md) and [inference parameters](configuration.md#inference-design-local-pairs-and-control-calibration).

## Choose the control contrast

The shared resolver measures guide assignments before inference. It determines
the control pool from the declared MOI, whether the observed design is
singleton, and whether the dataset contains cells carrying only non-targeting
guides. It records the selected design, counts and reason in
`pipeline_outputs/inference_mode.json`.

| `INFERENCE_control_group` | When to use it | SCEPTRE | PerTurbo CRT pool |
|---|---|---|---|
| `auto` | Default. Uses the non-targeting contrast for a low-MOI or observed singleton design with control-only cells. Otherwise uses the complement. | `nt_cells` or `complement` | `control-anchored` or `all-cells` |
| `nt_cells` | A low-MOI design with control-only cells. | `nt_cells` | `control-anchored` |
| `complement` | Compare with the complement of each perturbation. | `complement` | `all-cells` |

Check control-only cell counts by measurement set before using a
non-targeting contrast. On the TAP-seq chr8 run almost all control-only cells
came from one lane. The complement avoided using that lane as the control
population for every comparison. A low-MOI SCEPTRE fit can exclude
multi-guide cells while the PerTurbo all-cells pool retains them. Review
the method-specific notes in `inference_mode.json`.

Leave the legacy method-specific settings at
`INFERENCE_PERTURBO_CRT_POOL='from-moi'` and
`INFERENCE_SCEPTRE_control_group='complement'` to use the shared resolver.
Changing either legacy override applies to that method alone and the
pipeline records the difference. Older SCEPTRE runs that always used the
complement can differ from current low-MOI runs.

## Non-targeting calibration

When `ENABLE_NTC_CALIBRATION=true` and both methods are run, a separate non-targeting pseudo-element pass evaluates empirical behavior without changing the main result tables or BH families. Its QQ, p-value, method-agreement and direct-target-versus-control precision–recall figures are published under `pipeline_outputs/calibration/` and shown in the live dashboard's Inference block. A skipped calibration reports why; it must not be interpreted as evidence of calibrated p-values. Compare methods on the same tested pair set and report the threshold and universe alongside AUROC/AUPRC or hit counts.

## Experimental: high-MOI assignment with single-guide inference

`INFERENCE_single_guide_cells_only` defaults to `false`. Set it to `true` to
run low-MOI inference on the cells of a high-MOI screen that carry one guide,
selected at the inference boundary from the existing binary `guide_assignment`
layer and the raw guide counts, over every guide and before local/cis feature
subsetting. A cell is kept when it has **exactly one positive assignment
call**, that guide carries at least `INFERENCE_single_guide_min_umis` raw UMIs
(default 5) and at least `INFERENCE_single_guide_min_ratio` times the UMIs of
the strongest other guide in the cell (default 3). Raw guide UMIs are never
used as assignments; zero-guide and multi-guide cells, cells under the UMI
floor and cells with a competing guide are removed only here. RNA counts,
guide counts, guide identities and existing assignment calls are preserved;
no reassignment, guide collapsing, RNA thinning or new upstream QC occurs. The
selected cohort is passed to **both** SCEPTRE and PerTurbo and to calibration.

The two thresholds exist because the mixture model and a share rule fail in
opposite places. The mixture model scores each guide against its own
background, so it rejects a real second infection even when that guide is a
small fraction of a deep top guide, but on an almost empty guide profile a
single call can be noise. A share of total guide UMIs cannot tell a second
real guide from the diffuse one-UMI background of a low-depth guide library.
The ratio to the next-strongest guide is depth-independent: fourteen one-UMI
background guides under a 22-UMI top guide pass it, a 150-UMI second guide
under a 600-UMI top guide does not. Setting both thresholds to 0 reduces the
selection to "exactly one assigned guide".

Keep `Multiplicity_of_infection = 'high'` and `GUIDE_ASSIGNMENT_method = 'sceptre'`
for upstream mixture assignment. The selected inference cohort is treated as
low MOI independently of that upstream parameter. Set
`INFERENCE_control_group = 'nt_cells'` to compare with non-targeting singleton
cells for both methods; this fails if there are no control cells. Avoid stale
method-specific overrides. The default `auto` resolves from the selected cohort;
`complement` remains an explicit alternative contrast.

The pipeline publishes `inference_cell_filter/inference_single_guide_filter.json`
(retained cells, cells removed at each of the four conditions, the thresholds,
the median assigned-guide UMIs and ratio of the kept cells, and signatures of the
preserved guide matrices) and `inference_single_guide_cells.tsv`. Selection fails
if assignments are absent, nonbinary, misaligned, or no cell passes. The default
path does not add a filter process or change existing results. Enabling the
option requires fresh pair preparation, inference, calibration, evaluation and
dashboards; preprocessing and high-MOI assignments can be reused when their
exact final cell eligibility and raw counts match. Do not reuse an earlier
concatenation that precedes the parent's final QC.

A single-guide cohort can have zero control-only cells. If the resolved CRT
pool is all-cells and no control guides are assigned, PerTurbo fits its
baseline on all analysed cells without loading a separate control matrix.

## Balanced raw-count reruns

The optional `BALANCED_source_mudata` route supports explicit cell/RNA-count
subsampling without weakening checkpoint continuation's raw-count immutability
checks. Set `ANALYSIS_mode=full`, default inference/pairing, and provide
`BALANCED_parent_inference`, `BALANCED_dataset`, positive `BALANCED_cells` and
`BALANCED_rna_umis`, and `BALANCED_seed`. The source contains the full-transcriptome
raw RNA and assigned guides; the parent inference object defines eligible cells
and the frozen analysis gene universe. Guide counts and calls must match.

Cells are selected deterministically without replacement; RNA is thinned with a
seeded joint multivariate hypergeometric draw before restricting genes. Guides
are unchanged. Both inference backends, calibration, evaluation, visualization-only
normalization, TF benchmarking and dashboards are recomputed. No old p-values
are reused. Targets must be attainable from retained cells and raw counts; a
stricter initial UMI floor may require a smaller common target. The UMI floor is
`QC_min_counts_per_cell` and applies before this optional thinning. It is not
reapplied to the downsampled counts. Inherited HTO/doublet eligibility is recorded;
subsampling does not recall doublets or guide assignment.

A single-chunk SCEPTRE handoff is copied through a temporary file, SHA-256 checked,
and atomically published. Optional additional-QC inputs have distinct staging
names, so inherited/skipped stages can safely use the same empty placeholder.
These compatibility changes preserve raw counts, assignments and tested pairs.

IGVF packaging captures the requested output mode at workflow initialization
and checks the workflow status in the module binding at completion.

When the configured cell filter retains genuine zero-guide cells, both inference
backends use `log(max(total_guide_umis, 1))` for guide-depth adjustment. Negative
or non-finite guide counts remain errors; RNA depth and detected-gene counts
must be positive. This does not assign a guide to a zero-guide cell or relax
perturbation eligibility. Raw counts and assignment layers remain unchanged.

## pysceptre (`INFERENCE_method='pysceptre'`)

**Experimental.** Both Python options were added after `v1.1.0`. For a standard
run, keep `GUIDE_ASSIGNMENT_method='sceptre'` and `INFERENCE_method='default'`.
The first uses R SCEPTRE. The second runs local R SCEPTRE and local and global
PerTurbo when inference is enabled. The default checkpoint stops before inference.

| Option | Scope |
|---|---|
| `GUIDE_ASSIGNMENT_method='pysceptre'` | Python assignment pools measurement sets. R assignment processes them separately. Selecting Python here leaves inference unchanged. |
| `INFERENCE_method='pysceptre'` | Python-only local inference in a full run. Assignment stays unchanged. Select `'sceptre'` for R-only local inference. |

Checkpoint continuation and direct MuData inference require the default
inference and pairing settings. The IGVF package requires default inference.
The shared non-targeting calibration workflow requires both methods
(`default` or `sceptre,perturbo`). Python inference instead writes its own
matched calibration results to `pysceptre_inference/calibration_summary.tsv`.
Check `n_groups_shortfall` for requested groups that could not be formed.

Record the pipeline commit, the resolved target identifiers and the seed.
pySCEPTRE uses each identifier to seed resampling. Renaming a target can change
its p-value even when counts and effect sizes agree. Comparisons with the R
implementation should use the same inputs and tested pairs.

**CPU reproducibility.** On the synthetic regression fixture, pySCEPTRE
0.6.0 selected different dispersion estimates across CPU math libraries
even with identical inputs and seeds. Some p-values and adjusted values
changed. Record the CPU, NumPy, SciPy and BLAS versions and the active
BLAS kernel when comparing runs. The Linux x86-64 CPU test job uses
`OPENBLAS_CORETYPE=Sandybridge` to compare against the stored reference
with its original tolerances. This setting applies only to CI. It does
not establish agreement across hardware or with R SCEPTRE.

Python assignment reads `GUIDE_ASSIGNMENT_PYSCEPTRE_covariates` from `obs`
and writes the `guide_assignment` layer. Python inference reads
`mudata_inference_input.h5mu` and `inference_mode.json`. It uses
`INFERENCE_SCEPTRE_side` and `INFERENCE_SCEPTRE_resampling_approximation`
and reports per-element and optional per-guide tests.

### Software environment

No container is built for pysceptre. `guide_assignment_pysceptre` and `inference_pysceptre` declare `conda "modules/local/guide_assignment_pysceptre/environment.yml"`, which pins pysceptre to a commit (it has no PyPI release yet). With conda enabled, Nextflow builds that environment on first use. To reuse a prebuilt environment while the rest of the pipeline runs in containers, add to your site config:

```groovy
process {
    withName: 'guide_assignment_pysceptre|inference_pysceptre' {
        conda = '/path/to/pysceptre_env'   // built from environment.yml
        container = null                   // run these two processes outside the container
    }
}
conda {
    enabled = true
}
```

Both scripts fork `task.cpus` single-threaded workers, so request CPUs for these two processes accordingly.

| Parameter | Default | Description |
| --- | --- | --- |
| `INFERENCE_PYSCEPTRE_min_cells_per_target` | `50` | Minimum cells carrying a target's (or, per-guide, one guide's) assigned guides for pysceptre to test it; below this the target is reported `below_min_cells`. |
| `INFERENCE_PYSCEPTRE_n_nonzero_trt_thresh` | `7` | Pairwise QC: minimum nonzero-response treated cells. |
| `INFERENCE_PYSCEPTRE_n_nonzero_cntrl_thresh` | `7` | Pairwise QC: minimum nonzero-response control cells. |
| `INFERENCE_PYSCEPTRE_cellwise_qc_range` | `0.01,0.99` | Quantile range for sceptre's cellwise QC on response UMIs and detected genes. |
| `INFERENCE_PYSCEPTRE_alpha` | `0.05` | Benjamini-Hochberg threshold for the discovery and calibration families. |
| `INFERENCE_PYSCEPTRE_seed` | `4` | Seed for resampling and matched-calibration group draws. |
| `INFERENCE_PYSCEPTRE_per_guide` | `true` | Also test each targeting guide as a singleton target. |
| `INFERENCE_PYSCEPTRE_calibration_group_size` | `6` | Non-targeting guides per synthetic calibration target. |
| `INFERENCE_PYSCEPTRE_calibration_groups_per_gene` | `3` | Synthetic calibration targets drawn per tested response gene. |

Each distinct target–gene or guide–gene pair in `uns['pairs_to_test']` gets
one output row. A missing gene at this stage is flagged
`not_testable_gene_filtered`. A target or guide with insufficient support is
flagged `below_min_cells`. Both carry a missing p-value. Benjamini–Hochberg
adjustment uses the tested pairs in each family separately.

**Reconciling a predefined CSV.** Before inference, the pipeline matches
supplied identifiers against the input MuData. It writes unmatched data records
to `inference/excluded_predefined_pairs.tsv`, with `input_record` (one-based,
excluding the header), `guide_id`, `gene_name` and `reason`. The reasons are
`gene_not_found`, `guide_not_found` and `gene_and_guide_not_found`.
An empty report has a header only. If no rows match, preparation fails and
the report is in the task work directory. This report applies to all methods
using predefined pairs. It does not change which pairs enter analysis.

**Counting guides.** In `pysceptre_inference/inference_summary.tsv`,
`n_guides_tested` counts unique guides with at least one valid raw p-value.
`n_guide_pairs` counts all reported guide–gene rows, including untested rows.
Older summaries counted every reported guide as tested. To audit an older
run, count distinct `guide_id` values with a finite `p_value` in [0, 1]
in `pysceptre_per_guide_output.tsv.gz`.

Outputs, published under `${outdir}/inference/`:

- `pysceptre_per_element_output.tsv.gz` — one row per (target, gene) pair, in the R SCEPTRE schema: `gene_id`, `intended_target_name`, `intended_target_chr`, `intended_target_start`, `intended_target_end`, `fold_change`, `se_fold_change`, `log2_fc`, `p_value`, `q_value` (BH), then `n_nonzero_trt`, `n_nonzero_cntrl`, `n_cells_target`, `pass_qc`, `test_status`.
- `pysceptre_per_guide_output.tsv.gz` — one row per (guide, gene) pair: `gene_id`, `guide_id`, `p_value`, `q_value`, `fold_change`, `se_fold_change`, `log2_fc`, then the same five QC/status columns. Empty (header only) when `INFERENCE_PYSCEPTRE_per_guide=false`.
- `pysceptre_inference/discovery_results.tsv` — the per-element results in pysceptre's own column names: `response_id` (gene-matrix row; empty when the gene is absent), `grna_target` (`intended_target_key`), `intended_target_name`, `n_nonzero_trt`, `n_nonzero_cntrl`, `pass_qc`, `n_cells_target`, `fold_change`, `log_2_fold_change`, `p_value`, `p_value_bh`, `significant`, `test_status`.
- `pysceptre_inference/cells_per_target.tsv` — one row per target: `intended_target_name`, `n_guides`, `n_cells_target`, `status` (`not_testable_gene_filtered` only when none of the target's genes is in the gene matrix).
- `pysceptre_inference/calibration_matched.tsv`, `calibration_summary.tsv`, `inference_summary.tsv` and `plots/`.

`test_status` is one of `not_testable_gene_filtered`, `below_min_cells`, `failed_pairwise_qc`, `significant` or `not_significant`.

The Python process passes `inference_mudata.h5mu` to downstream tasks in the Nextflow work directory. It publishes the two compressed result tables and the `pysceptre_inference/` directory under `inference/`. The H5MU stays in the work directory and may disappear when that directory is cleaned.

In the H5MU, `uns['per_element_results']` and `uns['per_guide_results']` correspond to the compressed tables. Their annotated copies are `uns['local_analysis_per_element_results']` and `uns['local_analysis_per_guide_results']`. The file records `uns['inference_method'] = 'pysceptre'`.

## Choosing inference covariates

`INFERENCE_COV_*` controls what `bin/inference_covariates.py`'s `materialize_shared_covariates` writes into both inference methods' design; `bin/prepare_inference.py` converts each parameter into a `--cov-*` CLI flag with the exact same meaning, so the table below is also the parameter's behavior as a flag.

| Parameter | Default | Term it adds | Turn it off when | Turn it on when |
| --- | --- | --- | --- | --- |
| `INFERENCE_COV_MITOCHONDRIAL` | `false` | `percent_mito` (pre-feature-filter mitochondrial fraction) | Default off: it is a post-treatment covariate (see warning below). | A sensitivity analysis specifically wants a mitochondrial-fraction term, and the calibration sweep below supports it. |
| `INFERENCE_COV_BATCH` | `true` | `batch`, the measurement-set factor (categorical) | A custom covariate (`cov_*`) is set at measurement-set level and would be collinear with full batch adjustment (e.g. `cov_day`, `cov_sub`, `cov_rep` defined once per measurement set); see [samplesheet covariates](samplesheet_covariates.md). | Default on; leave on unless a documented collinearity forces it off. |
| `INFERENCE_COV_RIBOSOMAL` | `false` | `percent_ribo` (pre-feature-filter ribosomal fraction) | Default off; also off if the column is absent (the pipeline fails loudly rather than silently skipping it). | Same reasoning as mitochondrial fraction: opt-in sensitivity analysis, and it is also a post-treatment quantity. |
| `INFERENCE_COV_DETECTED_GENES` | `true` | `log num_expressed_genes` (full gene matrix) | Rarely; this is part of the PR #101 default depth model. | Default on. |
| `INFERENCE_COV_GUIDE_COUNT` | `false` | `assigned_guide_count` (from `guide.layers['guide_assignment']`) | Default off. | Opt-in sensitivity analysis for MOI-related confounding. |
| `INFERENCE_COV_GUIDE_UMIS` | `true` | `log total_guide_umis` (raw guide matrix) | Rarely; part of the PR #101 default depth model. | Default on. |
| `INFERENCE_COV_CUSTOM` | `'auto'` | One term per selected `cov_*` samplesheet column (numeric as-is; categorical as reference-coded dummies) | `'none'` when no `cov_*` column should enter the model, or when an `auto`-selected column would be constant or collinear with batch (see below). | `'auto'` (every `cov_*` column) or an explicit comma-separated list, e.g. `'cov_sub,cov_rep'`. |

`log total_gene_umis` (RNA library size) is always in the design; it is PerTurbo's size-factor key as well as a covariate, and none of the switches above disable it.

**Post-treatment covariates.** Mitochondrial and ribosomal fraction are measured after the perturbation, not before it: a knockdown can itself change % mito (e.g. through stress or metabolic shifts), which makes `percent_mito` a potential collider rather than a clean confounder. NTC calibration cannot detect this kind of bias, because non-targeting-control cells are never perturbed — adding `percent_mito` can look perfectly calibrated under NTC calibration and still bias on-target effect estimates. Treat `INFERENCE_COV_MITOCHONDRIAL`/`INFERENCE_COV_RIBOSOMAL` as sensitivity analyses to report alongside the default model, not silent replacements for it.

**`INFERENCE_COV_CUSTOM` and samplesheet `cov_*` columns.** Any samplesheet column named `cov_*` is measurement-set-level metadata (see [samplesheet covariates](samplesheet_covariates.md)); `'auto'` includes every one of them, `'none'` disables all of them (while they remain available as PCA/UMAP overlays), and a comma-separated list selects specific ones. A requested or auto-selected column that is constant, has more than 15 levels, or is collinear with another selected term (most commonly `batch`) fails the run before inference rather than being silently dropped — except a *constant* `batch` or depth term, which is the one case the pipeline drops automatically, because a single-measurement-set run cannot estimate a batch effect at all. In particular, a `cov_day`, `cov_sub` or `cov_rep` column recorded once per measurement set is collinear with `batch`; for a single-day (or otherwise single-batch) run, set `INFERENCE_COV_CUSTOM='none'` (or `INFERENCE_COV_BATCH=false` if the finer covariate is the one you actually want) rather than leaving `'auto'` to fail the run.

**Difference from `GUIDE_ASSIGNMENT_PYSCEPTRE_covariates`.** That parameter is a separate, earlier step: pysceptre's mixture-based guide *assignment* reads the named columns directly from `obs` (falling back to `gene.obs`) and treats them as categorical (dummy-coded) terms in the assignment model, before any guide is assigned. `INFERENCE_COV_*` instead governs the *inference* design, built afterward by `materialize_shared_covariates` from the assignment-layer-aware MuData; the two are independent and may name different covariates (for example, assignment conditioning on `batch` alone while inference also adds `INFERENCE_COV_GUIDE_COUNT`).

### Selecting a design by NTC calibration (no discovery)

`bin/sweep_inference_covariates.py` scores candidate `INFERENCE_COV_*` designs by matched NTC calibration only — the same cellwise QC and matched-negative-control-group check `inference_pysceptre.py` runs, via its `--calibration-only` flag, which skips discovery entirely and writes just `calibration_matched.tsv`, `calibration_summary.tsv` and `inference_summary.tsv`. Selecting a design from calibration behavior alone (never from how many discovery hits a design produces) avoids p-hacking the covariate choice: calibration behavior is a property of the model, not of the biology being tested.

`assets/covariate_sweep_designs.tsv` ships five designs to compare:

| Design | What it tests |
| --- | --- |
| `counts_only` | Depth and detected genes only (no batch, no guide UMIs) — the pre-PR #101 sceptre auto formula. |
| `pipeline_default_no_custom` | The current pipeline defaults except `INFERENCE_COV_CUSTOM='none'` (the pipeline default is `'auto'`), so no samplesheet `cov_*` column enters the model. |
| `default_plus_mito` | Defaults plus mitochondrial fraction. |
| `default_plus_ribo` | Defaults plus ribosomal fraction. |
| `counts_sub_rep` | No batch term; `cov_sub,cov_rep` instead, for runs where batch is collinear with a finer samplesheet covariate. |

Worked example, on a pre-inference checkpoint MuData (`ANALYSIS_mode='checkpoint'` writes `preinference_mudata.h5mu`; a `mudata_inference_input.h5mu` with `guide.layers['guide_assignment']` already present also works):

```bash
python bin/sweep_inference_covariates.py preinference_mudata.h5mu \
    --pairs pairs_to_test.csv \
    --designs assets/covariate_sweep_designs.tsv \
    --mode-json inference_mode.json \
    --outdir covariate_sweep \
    --n-jobs 8
```

This writes, under `covariate_sweep/`:

- `<design>/` — the `--calibration-only` run for that design.
- `covariate_sweep_summary.tsv` — one row per design: `status` (`ok`, or `failed` when the design could not run, e.g. it names `INFERENCE_COV_CUSTOM` columns the MuData lacks), `error` (the failure message, else empty), `n_design_columns`, `n_calibration_pairs`, `lambda_gc` (genomic-control inflation; want close to 1), `frac_p_lt_0.05` (want close to 0.05), `n_bh_rejections` (want 0 among negative controls), plus a one-sample Kolmogorov-Smirnov statistic/p-value of the calibration p-values against Uniform(0, 1).
- `covariate_sweep_qq.png`/`.pdf`/`_data.tsv` — one QQ panel per design that ran, with λ_GC in the title.
- `recommended_config.txt` — ready-to-paste `INFERENCE_COV_*` lines for the recommended design, or a comment explaining that none qualified.

A failed design does not stop the sweep: the remaining designs still run, the failure is recorded in the summary with `NaN` metrics, and a failed design is never recommended. The script exits non-zero only when every design fails.

The recommendation rule, applied to `covariate_sweep_summary.tsv` and never to a discovery result: among designs with `n_bh_rejections == 0`, `abs(lambda_gc - 1) <= 0.1` and `frac_p_lt_0.05 <= 0.075`, pick the one with the fewest design columns (the simplest model that still calibrates); ties go to the design with `lambda_gc` closest to 1. If no design qualifies, `recommended_config.txt` says so instead of guessing, and the summary and QQ figure are still worth reading by hand — a borderline `lambda_gc` paired with a reasonable `frac_p_lt_0.05` may still be an acceptable, documented choice.
