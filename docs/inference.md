# Inference, covariates, and calibration

The default run uses R SCEPTRE for guide assignment
(`GUIDE_ASSIGNMENT_method='sceptre'`) and stops at a checkpoint before inference.
A full run uses `INFERENCE_method='default'` unless you select another method.

Default inference runs local/cis R SCEPTRE, local/cis PerTurbo and global/trans PerTurbo from the same final raw-count, guide-assigned MuData. The current PerTurbo local path passes explicit `--pairs-to-test`; the global path tests its full configured universe. A pair absent from local results may have been excluded by distance, missing guide/element metadata, gene filtering, or insufficient supporting cells—it is not automatically a negative result.

`INFERENCE_target_guide_pairing_strategy` selects the local candidate pairs; `INFERENCE_max_target_distance_bp` defaults to 1 Mb. Distance-based pairing uses the strand-aware transcription start site from each GTF gene record (`start` on `+`, `end` on `-`) and the absolute genomic distance to the guide, so the configured window extends equally upstream and downstream. A declared intended target is also retained when its name resolves unambiguously to a GTF gene ID or gene name and the complete guide interval lies inside the declared target interval. This preserves intended alternative-promoter tests without expanding the distance window for unrelated genes; coordinate-named elements and mismatched intervals do not acquire a gene pair. `QC_min_cells_per_gene` is a **fraction** of retained cells (default 0.05), not a count, and acts after cell QC. `QC_target_gene_rescue` can retain sufficiently observed intended target genes under explicit support thresholds. Changes to these settings change the tested universe and FDR family; record them before comparing methods or published results.

The shared covariate design includes log RNA depth and, by default, batch, detected genes and log guide UMIs. Optional mitochondrial fraction, ribosomal fraction, and assigned guide count are configurable. `cov_*` samplesheet columns are measurement-set covariates; `external_*` continuation columns are per-cell numeric covariates. Both methods receive validated requested terms. A set-level `cov_day` is typically collinear with the full measurement-set batch effect, so the pipeline rejects that design rather than silently dropping it. See [covariates](samplesheet_covariates.md) and [inference parameters](configuration.md#inference-design-local-pairs-and-control-calibration).

[Checkpoint continuation](preinference_checkpoint_user_guide.md) and direct
MuData inference require the default inference and pairing settings.
Only full runs with default inference support the [IGVF package](output.md#igvf-upload-layout).
See [other inference methods](output.md#other-inference-methods) for differences
in which files are published.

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

When `ENABLE_NTC_CALIBRATION=true` and both methods run (`INFERENCE_method='default'` or `'sceptre,perturbo'`), a separate non-targeting pseudo-element pass evaluates empirical behavior without changing the main result tables or BH families. Its QQ, p-value, method-agreement and direct-target-versus-control precision–recall figures are published under `pipeline_outputs/calibration/` and shown in the live dashboard's Inference block. A skipped calibration reports why; it must not be interpreted as evidence of calibrated p-values. Compare methods on the same tested pair set and report the threshold and universe alongside AUROC/AUPRC or hit counts.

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

## Choosing inference covariates

`INFERENCE_COV_*` controls what `bin/inference_covariates.py`'s `materialize_shared_covariates` writes into both inference methods' design; `bin/prepare_inference.py` converts each parameter into a `--cov-*` CLI flag with the exact same meaning, so the table below is also the parameter's behavior as a flag.

| Parameter | Default | Term it adds | Turn it off when | Turn it on when |
| --- | --- | --- | --- | --- |
| `INFERENCE_COV_MITOCHONDRIAL` | `false` | `percent_mito` (pre-feature-filter mitochondrial fraction) | Default off: it is a post-treatment covariate (see warning below). | A sensitivity analysis specifically includes mitochondrial fraction. |
| `INFERENCE_COV_BATCH` | `true` | `batch`, the measurement-set factor (categorical) | A custom covariate (`cov_*`) is set at measurement-set level and would be collinear with full batch adjustment (e.g. `cov_day`, `cov_sub`, `cov_rep` defined once per measurement set); see [samplesheet covariates](samplesheet_covariates.md). | Default on; leave on unless a documented collinearity forces it off. |
| `INFERENCE_COV_RIBOSOMAL` | `false` | `percent_ribo` (pre-feature-filter ribosomal fraction) | Default off; also off if the column is absent (the pipeline fails loudly rather than silently skipping it). | Same reasoning as mitochondrial fraction: opt-in sensitivity analysis, and it is also a post-treatment quantity. |
| `INFERENCE_COV_DETECTED_GENES` | `true` | `log num_expressed_genes` (full gene matrix) | Rarely; this is part of the PR #101 default depth model. | Default on. |
| `INFERENCE_COV_GUIDE_COUNT` | `false` | `assigned_guide_count` (from `guide.layers['guide_assignment']`) | Default off. | Opt-in sensitivity analysis for MOI-related confounding. |
| `INFERENCE_COV_GUIDE_UMIS` | `true` | `log total_guide_umis` (raw guide matrix) | Rarely; part of the PR #101 default depth model. | Default on. |
| `INFERENCE_COV_CUSTOM` | `'auto'` | One term per selected `cov_*` samplesheet column (numeric as-is; categorical as reference-coded dummies) | `'none'` when no `cov_*` column should enter the model, or when an `auto`-selected column would be constant or collinear with batch (see below). | `'auto'` (every `cov_*` column) or an explicit comma-separated list, e.g. `'cov_sub,cov_rep'`. |

`log total_gene_umis` (RNA library size) is always in the design; it is PerTurbo's size-factor key as well as a covariate, and none of the switches above disable it.

**Post-treatment covariates.** Mitochondrial and ribosomal fraction are measured after the perturbation, not before it: a knockdown can itself change % mito (e.g. through stress or metabolic shifts), which makes `percent_mito` a potential collider rather than a clean confounder. NTC calibration cannot detect this kind of bias, because non-targeting-control cells are never perturbed — adding `percent_mito` can look perfectly calibrated under NTC calibration and still bias on-target effect estimates. Treat `INFERENCE_COV_MITOCHONDRIAL`/`INFERENCE_COV_RIBOSOMAL` as sensitivity analyses to report alongside the default model, not silent replacements for it.

**`INFERENCE_COV_CUSTOM` and samplesheet `cov_*` columns.** Any samplesheet column named `cov_*` is measurement-set-level metadata (see [samplesheet covariates](samplesheet_covariates.md)); `'auto'` includes every one of them, `'none'` disables all of them (while they remain available as PCA/UMAP overlays), and a comma-separated list selects specific ones. A requested or auto-selected column that is constant, has more than 15 levels, or is collinear with another selected term (most commonly `batch`) fails the run before inference rather than being silently dropped — except a *constant* `batch` or depth term, which is the one case the pipeline drops automatically, because a single-measurement-set run cannot estimate a batch effect at all. In particular, a `cov_day`, `cov_sub` or `cov_rep` column recorded once per measurement set is collinear with `batch`; for a single-day (or otherwise single-batch) run, set `INFERENCE_COV_CUSTOM='none'` (or `INFERENCE_COV_BATCH=false` if the finer covariate is the one you actually want) rather than leaving `'auto'` to fail the run.
