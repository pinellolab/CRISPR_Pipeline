# Output files

## Find your results

The default run stops at a **checkpoint**. Start with the row that matches
your invocation. Paths below are relative to `--outdir`.

| Invocation | Files to open |
|---|---|
| Checkpoint | `preinference_checkpoint/<run_name>/preinference_mudata.h5mu`, `preinference_manifest.json` and `checkpoint_qc/` in the same folder. Preserve all three for [continuation](preinference_checkpoint_user_guide.md). |
| Full run with default inference | `pipeline_outputs/inference_mudata.h5mu`, the [six result tables](#final-inference-outputs) and, when enabled, the [IGVF package](#igvf-upload-layout). |
| Continuation | `external_mudata/analysis_input.h5mu` and `external_mudata/external_mudata_report.json`, the default inference outputs, `checkpoint_dashboard/` and the updated `pipeline_dashboard/`. |
| Direct MuData inference | The default inference outputs. This entry skips the original samplesheet, mapping reports and checkpoint handoff. |

**Directory convention.** With `--outdir /study/run1`, the analysis files
are in `/study/run1/pipeline_outputs/`. If the output directory itself is named
`pipeline_outputs` (including the default `./pipeline_outputs`), look directly
inside it for every path below that starts with `pipeline_outputs/`. All other
paths still start at the output directory. Use a separate directory for each run.

For an overview of completed tasks and QC, open
`pipeline_dashboard/execution_dashboard.html` when the
[dashboard observer](live_wandb_execution_dashboard.md) is active. Checkpoint runs produce QC reports and a handoff.
An empty `evaluation_output/` or `benchmark_output/` folder does not indicate
that inference or evaluation ran.

When reading Parquet output, treat text labels as dictionary-encoded strings.
A label column that mixes numbers and text is written as text, with missing
values kept separate from empty strings. For example, `8` and `"8"` share the
same label, while `"chr8"` remains distinct. The pandas export to MuData
uses an empty string for missing text in the result tables.

## IGVF upload layout

`OUTPUT_IGVF_PACKAGE=true` is the default for a complete `ANALYSIS_mode=full`
run with `INFERENCE_method=default`.
The bundled `nf-crispr-dashboard` plugin is required and is loaded by the pipeline's
default configuration. `OUTPUT_IGVF_TSV=true` (default) streams the four canonical
inference tables from Parquet or compressed TSV to plain TSV inside the pinned base
container. This does not change the inference or its Parquet working outputs.

On a fresh successful full run with both export options enabled,
`results/pipeline_results/` contains `execution_dashboard.html` (the self-contained plugin HTML, including
embedded figures), `inference_mudata.h5mu`, four local/global per-element/per-guide
`*_output.tsv` tables, `nextflow.log`, the original samplesheet
(`samplesheet.csv` or `samplesheet.tsv`, preserving its format),
`full_run_config.json` (resolved parameters, Nextflow version, declared pipeline
version, Git commit and branch, command and source manifest), and `pipeline_qc_metrics.json`.
The packager checks provenance records in subdirectories of `pipeline_info/`
and embeds matching config sources if their SHA-256 still matches. It redacts
some credential settings in these sources. The copied Nextflow config, resolved
parameters, command, samplesheet, logs and dashboard may contain private paths
or credentials. Review the entire package before sharing. Creating this directory
does not transfer files to the portal.

Catalog tables are not part of this upload set. The MuData, log, samplesheet and QC
JSON are hard-linked from their original locations, so they consume no second copy
of the file content. `results/results_extra_files/` contains symlinks to all the
other published top-level result directories/files, preserving existing paths and
avoiding duplication. Upload `pipeline_results/` rather than the symlinked extra
tree. If `OUTPUT_IGVF_TSV=false`, the upload package is incomplete by design;
the original Parquet or compressed TSV tables remain available under `pipeline_outputs/`.

Packaging uses local hard links and symbolic links. The original files and
their hard links must be on the same filesystem. Keep only the original
samplesheet for the current run in `pipeline_info/`. If both extensions are
present or the package contains a conflicting samplesheet, verify the run
provenance and preserve the previous files separately before retrying.

Checkpoint runs stop before inference; the current continuation-only and
MuData-only entry paths do not assemble the complete final QC/dashboard bundle,
so they do not claim to create an upload-ready package. Other inference methods
likewise do not have the four canonical local/global tables. These modes retain
their usual outputs without an IGVF package.

For a previously completed run, generate the four TSVs with the pinned base
container, then use `-entry PACKAGE_EXISTING_IGVF_RESULTS --outdir <completed-outdir>`
to create only the package; no mapping or inference runs. On Nextflow 26.04.6,
set `NXF_SYNTAX_PARSER=v1` and [install the bundled plugin](plugin-installation.md).
Pass `-c tests/igvf_packaging_smoke.config` when repackaging to keep the live
observer from overwriting the completed dashboard. A run that stopped at
packaging because the original input was a TSV can use this entry once the
required files are present, including `pipeline_info/original_samplesheet.tsv`.

See the [file locations by run mode](mudata_schema.md#find-the-file) and the [real result gallery](output-gallery.md) for annotated plots and an example package.

See the [MuData field reference](mudata_schema.md) for the internal schema of
`inference_mudata.h5mu` and descriptions of its modalities, matrices,
annotations, assignment layers, and inference-result fields.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps. See [tools and modules](tool-and-module-map.md) for the implementation map and upstream documentation.

| Directory | Main artifact | Use it for |
|---|---|---|
| `pipeline_outputs/` | With default inference, `inference_mudata.h5mu`, local/global/catalog tables | Reanalysis of cells, guides, and tested pairs. |
| `pipeline_outputs/calibration/` | NTC tables and plots, if enabled and feasible | Checking negative-control behavior. |
| `pipeline_dashboard/` | `execution_dashboard.html`, figures | Browsing workflow status and QC; not the canonical data tables. |
| `pipeline_info/` | Original samplesheet, invocation metadata and [run records](#pipeline-information) when available | Checking which revision and settings produced the files. |

### Final inference outputs

The following inventory applies to `INFERENCE_method='default'` after inference.
The checkpoint alone does not generate these files. See [other methods](#other-inference-methods)
for their publication paths.

- `pipeline_outputs/`
    - `inference_mudata.h5mu`: Final MuData object containing processed modalities and inference results.
    - `local_analysis_per_element_output.<ext>`: Local-analysis element-level inference results.
    - `local_analysis_per_guide_output.<ext>`: Local-analysis guide-level inference results.
    - `global_analysis_per_element_output.<ext>`: Global-analysis element-level inference results.
    - `global_analysis_per_guide_output.<ext>`: Global-analysis guide-level inference results.
    - `catalog_per_element_output.<ext>`: Per-element table with local SCEPTRE, local PerTurbo and global PerTurbo metrics.
    - `catalog_per_guide_output.<ext>`: Per-guide table with the same metric groups and guide metadata.
    - `inference_mode.json`: Resolved inference/control regime.

`<ext>` is `parquet` by default (`INFERENCE_PERTURBO_GLOBAL_RESULTS_FORMAT='parquet'`) or `tsv.gz` when that format is selected. The local-analysis tables contain guide-gene or target-element-gene tests restricted to the configured pairing strategy. The global-analysis tables contain all-by-all PerTurbo tests. Element-level tables aggregate guides by intended target fields: `intended_target_name`, `intended_target_chr`, `intended_target_start`, and `intended_target_end`.

#### Analysis table columns

The four analysis tables below are also stored in `MuData.uns`. Replace
`_output.<ext>` with `_results` to get the corresponding key. For example,
`local_analysis_per_guide_output.parquet` maps to
`local_analysis_per_guide_results`. The [field dictionary](mudata_schema.md#result-columns)
describes the fields and their availability.

| Table stem | Core columns | Groups in file order |
|---|---:|---|
| `local_analysis_per_guide` | 26 | Guide key, SCEPTRE, PerTurbo, Guide annotations |
| `local_analysis_per_element` | 25 | Element key, SCEPTRE, PerTurbo, Element annotations |
| `global_analysis_per_guide` | 21 | Guide key, PerTurbo, Guide annotations |
| `global_analysis_per_element` | 20 | Element key, PerTurbo, Element annotations |

| Group | Columns in file order |
|---|---|
| Guide key | `gene_id`, `guide_id` |
| Element key | `gene_id`, `intended_target_name`, `intended_target_chr`, `intended_target_start`, `intended_target_end` |
| SCEPTRE | `sceptre_log2_fc`, `sceptre_p_value`, `sceptre_q_value`, `sceptre_fc_se`, `sceptre_negLog10p` |
| PerTurbo | `perturbo_log2_fc`, `perturbo_p_value`, `perturbo_q_value`, `perturbo_fc_se`, `perturbo_negLog10p` |
| Guide annotations | `guide_sequence`, `guide_type`, `targeting`, `guide_chr`, `guide_start`, `guide_end`, `guide_strand`, `pam`, `intended_target_name`, `intended_target_chr`, `intended_target_start`, `intended_target_end`, `gene_name`, `nPerturbedCells` |
| Element annotations | `genomic_element_id`, `genomic_element_type`, `genomic_element_chr`, `genomic_element_start`, `genomic_element_end`, `genomic_element_name`, `guide_ids`, `num_guides`, `gene_name`, `nPerturbedCells` |

To match a guide row to its element row within the same analysis, use
`gene_id` and all four `intended_target_*` fields. Normalize missing
coordinates consistently before joining. Several guides can share an
element. The element row lists distinct guide IDs separated by semicolons
in `guide_ids`. Membership comes from the guide metadata, so the list can
include guides without a reported test for that gene. Both
`genomic_element_id` and `genomic_element_name` copy `intended_target_name`
and can repeat at different coordinates.

The core counts assume the default merger with both methods available.
Read the header by name. Some values can be missing when a method has no
result for a pair. The `*_q_value` fields carry BH-adjusted values when
available. Each `*_negLog10p` uses the raw p-value with a floor of `1e-300`.
Extra columns follow the core fields. Older output specifications used
`element_*` for the six `genomic_element_*` annotations. This change
applies to result tables only. Source metadata retains its original names.

When PerTurbo emits them, its per-pair CRT diagnostics also ride along in the local and global per-guide and per-element result tables under a `perturbo_crt_` prefix (`perturbo_crt_low_information`, `perturbo_crt_observed_nonzero`, `perturbo_crt_expected_nonzero`, `perturbo_crt_saddlepoint_valid`, and the tail-policy columns `perturbo_crt_tail_failure_reason`, `perturbo_crt_used_chernoff`, `perturbo_crt_used_conservative_one`, `perturbo_crt_root_residual_null_sd`). They record how much data a call rests on and how its tail probability was obtained; none of them filters a row, and the catalog tables below do not carry them.

#### Catalog columns

Both catalogs start with the same **15 metric columns**, in the order shown
below. The `perturbo_cis_` columns come from the local table. The `perturbo_`
columns without `cis_` come from the global table. Their adjusted p-values
cover different sets of tests. Local values can be missing for global-only pairs.

| Source | Columns in file order |
|---|---|
| Local SCEPTRE | `sceptre_log2_fc`, `sceptre_p_value`, `sceptre_q_value`, `sceptre_fc_se`, `sceptre_negLog10p` |
| Local PerTurbo | `perturbo_cis_log2_fc`, `perturbo_cis_p_value`, `perturbo_cis_q_value`, `perturbo_cis_fc_se`, `perturbo_cis_negLog10p` |
| Global PerTurbo | `perturbo_log2_fc`, `perturbo_p_value`, `perturbo_q_value`, `perturbo_fc_se`, `perturbo_negLog10p` |

**Per-element catalog** (`catalog_per_element_output.<ext>`, 26 columns).
Each row represents a retained element–gene pair. The remaining columns are
`genomic_element_id`, `genomic_element_type`, `genomic_element_chr`,
`genomic_element_start`, `genomic_element_end`, `genomic_element_name`,
`guide_ids`, `num_guides`, `gene_name`, `gene_id`, `nPerturbedCells`.

**Per-guide catalog** (`catalog_per_guide_output.<ext>`, 31 columns).
Each row represents a retained guide–gene pair. The remaining columns are
`guide_id`, `guide_sequence`, `guide_type`, `targeting`, `guide_chr`,
`guide_start`, `guide_end`, `guide_strand`, `pam`, `intended_target_name`,
`intended_target_chr`, `intended_target_start`, `intended_target_end`,
`gene_name`, `gene_id`, `nPerturbedCells`.

The catalogs exclude recognized control rows. Use the original analysis
tables and calibration outputs when auditing controls. The catalog builders
join local and global results on `gene_id` plus the intended-target fields
for elements or `guide_id` for guides. They can read annotations from MuData
when the tables alone lack the required metadata.

#### Other inference methods

A Nextflow task can pass a file to later tasks without publishing it to
`--outdir`. Only the default inference method calls the
final merger and both catalog builders. All methods publish `inference_mode.json`
in the analysis directory.

| Method | Additional publication behavior under the root configuration |
|---|---|
| `sceptre` or `sceptre,perturbo` | The merged H5MU and method tables are task outputs used downstream. The root configuration does not publish them as a standalone set. |
| `perturbo` | The process publishes `perturbo_local_analysis_per_*_output.tsv.gz` and `perturbo_global_analysis_per_*_output.<ext>`. Its H5MU is optional and `INFERENCE_PERTURBO_WRITE_MUDATA` defaults to `false`. |

For predefined input pairs, `inference/excluded_predefined_pairs.tsv` records
unmatched input records. A header-only report means no exclusions. If preparation
fails because no records match, the report stays in the task work directory.

### Non-targeting calibration and the inference mode

- `pipeline_outputs/inference_mode.json`: the mode both methods received, settled once from the guide assignments: the declared and analysis MOI, the observed assignment counts, SCEPTRE's `control_group`, PerTurbo's `--crt-pool`, and how multi-guide cells are handled.
- `pipeline_outputs/calibration/` (when `ENABLE_NTC_CALIBRATION` is on and both methods ran)
    - `ntc_calibration_per_guide.tsv.gz`, `ntc_calibration_per_element.tsv.gz`: the matched non-targeting pairs with both methods' p-values and log2 fold changes, the pair set, the bucket, cell counts, and PerTurbo's `perturbo_crt_*` diagnostics when present. No q-values: the calibration family is not a discovery family.
    - `ntc_calibration_summary.tsv`, `ntc_calibration_summary.json`: per level, pair set and method, pairs, pairs tested, fractions below 0.01/0.05/0.10, KS distance against the uniform, median p; plus `perturbo_global_all`, PerTurbo's non-targeting rows over every gene.
    - `ntc_method_agreement.tsv`: Pearson on log10 p, Spearman on p, Jaccard at p<0.05 on the pairs both methods tested.
    - `ntc_aucpr_summary.tsv`: direct-target rows against non-targeting rows on the same genes, scored by 1 minus p, AUPRC and AUROC for both methods at both levels, twice: with the negatives drawn 1:1 (`matched_1to1`, the controls evaluation's convention) and with every available negative (`all`), whose precision-recall baseline is the real positive rate. Both methods score the same pairs: a pair either method left without a p-value is dropped for both, and the 1:1 draw is made once and scored by both.
    - `ntc_aucpr_pairs.tsv` (when pair records are available): the pairs behind those numbers, per level: every direct-target pair and every non-targeting pair on the scored direct targets' genes, with both p-values, whether the pair was scored and whether it fell in the 1:1 draw.
    - `ntc_cell_count_summary.tsv`, `ntc_calibration_notes.txt`: cells per guide and per element by role, with a warning when the non-targeting median falls outside 0.5x to 2x the targeting median; the regime, the reference pool and the self-inclusion share.
    - Plots: `ntc_calibration_qq_{guide,element}.png`, `ntc_calibration_pvalue_hist_{guide,element}.png`, `ntc_method_scatter_{guide,element}.png`, `ntc_perturbo_global_qq.png`, `ntc_aucpr_curves_{guide,element}.png`, `ntc_cells_per_{guide,element}.png`.
    - A skipped pass writes `ntc_calibration_skipped.txt`, notes and cell-count summaries instead of the full report. If calibration was disabled or the method does not support it, no pass runs.
- During a full run, the dashboard also copies available calibration files to `pipeline_dashboard/benchmark_output/calibration/`. This copy can exist even if the optional benchmark was disabled.

### Pipeline dashboard

Open `pipeline_dashboard/execution_dashboard.html` for the live or final
execution report. The observer also writes a compatibility copy to
`pipeline_dashboard/dashboard.html` on final render and may preserve the
earlier static page as `legacy_dashboard.html`. The observer's task history
is in `pipeline_dashboard/.live/nextflow_trace.tsv`.

The dashboard task assembles `pipeline_dashboard.tar.gz` separately.
After extracting it, open `pipeline_dashboard/dashboard.html` with its assets
alongside it. This snapshot can predate the final observer render. Keep
`execution_dashboard.html` separately if you need the final task history.

| QC or report | Where to look |
|---|---|
| Run-level QC values | `pipeline_qc_metrics.json` for checkpoint and full runs. The [flat QC catalog](qc_outputs.md) defines the fields. Source paths in that catalog refer to the dashboard task's inputs and working files. |
| Per-measurement-set QC | `measurement_set_qc/figures/measurement_set_qc_metrics.tsv` and `measurement_set_qc_filter_flow.tsv` in the same directory. The dashboard copies these and associated plots to `pipeline_dashboard/figures/`. |
| Mapping and assignment | `pipeline_dashboard/additional_qc/guide_mapping_qc/` and `pipeline_dashboard/additional_qc/guide_assignment_filter/` when available. |
| Other QC | See `pipeline_dashboard/additional_qc/` for gene, guide and optional hashing, clone, saturation and embedding reports. |
| Read structure | `pipeline_dashboard/guide_seqSpec_plots/` and, with hashing, `pipeline_dashboard/hashing_seqSpec_plots/`. |
| Evaluation and benchmarks | `pipeline_dashboard/evaluation_output/` and `pipeline_dashboard/benchmark_output/` when the corresponding steps produce files. |

Some stages create empty directories or pass internal placeholders to preserve
the workflow structure. Check for the named files and recorded task status.
Stub runs can create empty files for testing. Use the published analysis tables
and MuData for reanalysis.

### Pipeline information

For a standard samplesheet invocation, check `pipeline_info/` for the following
records. Direct inference and continuation bypass the original initialization
step, so some records only exist in the parent run.

- `original_samplesheet.csv` or `original_samplesheet.tsv` preserves the input.
- `params_*.json` records resolved pipeline parameters. `nextflow.config` is a
  copy of the **last config file loaded** and may contain only an overlay.
- `pipeline_manifest.config` records the revision, command, Nextflow version and
  run status at completion. The completion hook copies `.nextflow.log` from the
  launch directory to `nextflow.log` when available.
- The software version collection uses `nf_core_pipeline_software_versions.yml`.
  The optional email reporting path can add `pipeline_report.html` and
  `pipeline_report.txt`.

For a reproducible citation, record the full Git revision as well as the
declared software version. The run manifest and packaged `full_run_config.json`
distinguish these fields.

| Run manifest | Packaged JSON | Meaning |
|---|---|---|
| `pipeline_version` | `pipeline_version` | Version declared in `conf/provenance.config`. Several commits can share this version. |
| `full_commit` | `pipeline_commit` | Full Git hash. The legacy manifest `version` field keeps the shortened hash for compatibility. |
| `pipeline_branch` | `pipeline_branch` | Checked-out Git branch. A detached checkout has no current branch. |

Missing values appear as `unavailable`. Repackaging reads the original run
manifest and leaves unknown values unresolved. Older manifests may contain only
a short hash in `version` and a default branch in `defaultBranch`. Neither
identifies the release version or proves which branch was checked out.
The original manifest remains available under `source_manifest`.

The root configuration disables Nextflow's own trace, report and timeline by
default. It does not request a DAG. A site config or explicit reporting flags
can change the output paths. For example, the CC overlay configures
`pipeline_info/execution_trace.txt`, `execution_report.html` and
`execution_timeline.html` in the same directory. These reports are separate
from the dashboard observer's trace. See the [Nextflow reporting guide](https://www.nextflow.io/docs/latest/tracing.html).
