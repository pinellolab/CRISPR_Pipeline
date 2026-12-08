# Start here

By default, CRISPR Pipeline stops at a checkpoint after mapping, quality control and guide assignment. A full run continues to inference with R SCEPTRE and PerTurbo by default. Start with a **modality-aware samplesheet**. The older nf-core `sample,fastq_1,fastq_2` format is incompatible. Read the [samplesheet contract](samplesheet.md) before launching.

## Prerequisites

- Nextflow **26.04.6** with `NXF_SYNTAX_PARSER=v1`, and a container runtime appropriate for your site. The integrated dashboard uses Apptainer by default. See [plugin setup](plugin-installation.md) for a Singularity-only launcher.
- A clean, pinned pipeline checkout and persistent work directory. Use absolute input paths; for SLURM, every compute node must see the same work and input paths.
- A complete samplesheet, RNA and guide SeqSpec YAMLs, guide metadata, barcode onlist, and a compatible GTF/genome build. HTO assays also need an HTO SeqSpec and metadata.
- Enough space for references, container images, work files and results. Check the [resource requirements](run-recipes.md#validate-and-size-your-configuration) against your machine or cluster.

## Install and check the launcher

Use a shell with Git, Bash, Java (tested with Java 21), Nextflow, `unzip`
and either `sha256sum` or `shasum`. The checks below work without sequencing
data. Choose a persistent, writable plugin directory on the launch
host. On a cluster, use the shared paths in the [Slurm recipe](run-recipes.md#slurm-configuration).

```bash
git clone --branch main https://github.com/pinellolab/CRISPR_Pipeline.git
cd CRISPR_Pipeline
git rev-parse HEAD
export NXF_VER=26.04.6
export NXF_SYNTAX_PARSER=v1
export NXF_PLUGINS_DIR="$HOME/.nextflow/plugins"
bash run_support/install_dashboard_plugin.sh
nextflow -version
nextflow config . -profile local -flat > /dev/null
```

Save the commit printed by Git. The manifest still reports `1.1.0` for
post-tag changes on `main`, so that version number alone is ambiguous. To reproduce a run, use `git checkout --detach <commit>`
in a clean clone before installing its [bundled plugin](plugin-installation.md).
The installer should report a successful or existing installation, Nextflow
should print 26.04.6 and the config check should exit successfully. This checks
the launcher and configuration only. Container access and input files still
need to be checked on your execution host.

**Before your first run**, review [monitoring settings](telemetry.md).
For a local dashboard without W&B upload, set `params.DASHBOARD_PLUGIN.upload = false`
in your site config. Leave `TOWER_ACCESS_TOKEN` unset to keep automatic Seqera
tracking off.

## Prepare your inputs

The [current examples](examples.md) include complete study samplesheets, metadata, and SeqSpecs. Resolve their paths to files accessible to each execution node. For new assays, check guide sequences, read orientation, barcode chemistry, and reference build.

Review the [basic and advanced configuration guide](configuration.md) for the
run, assay, and QC settings to check before launch.

## Choose the run mode

`ANALYSIS_mode` defaults to `checkpoint` on both `main` and `v1.1.0`. It completes mapping, QC, and guide assignment, then publishes a pre-inference MuData without running inference. Use `full` for an unattended end-to-end analysis, or `continue` to validate an edited checkpoint and run inference. These are distinct Nextflow invocations. `-resume` only retries cached tasks in an invocation; it does not convert a checkpoint into a continuation.

The following template requests **full** analysis on a single host. Replace
all paths, including the site resource config. The default full run requests
GPU resources for PerTurbo. Check [site resources](run-recipes.md#validate-and-size-your-configuration)
before launch. Choose `checkpoint` for a first run that stops at QC.

```bash
nextflow run /absolute/path/CRISPR_Pipeline/main.nf \
  -profile local \
  -c /absolute/path/resources.config \
  --input /absolute/path/samplesheet.csv \
  --outdir /absolute/path/results_full \
  --ANALYSIS_mode full \
  --REFERENCE_gtf_local_path /absolute/path/reference.gtf.gz \
  -work-dir /absolute/path/work_full \
  -name example_full_01
```

The `-profile` value and resource config are site-specific. The `local` profile is suitable only when running directly on one machine; the `slurm` profile requires a site-specific executor/partition config and shared paths. Singularity containers are enabled in the current pipeline config. For a dataset-specific reproducible run, use a params file and the [run recipes](run-recipes.md), including the required provenance and container-storage checks on the Pinello server.

## The first checks

Before paying for a full run, verify that the SeqSpecs extract the intended cell barcode, UMI, cDNA and guide sequence; that guide metadata has unique IDs, exact captured spacer sequences and the correct coordinate build; and that RNA and guide mapping recover overlapping barcodes. `DEMO_MODE=true` selects one complete measurement set for a small pre-run check, but its outputs are **not** full-dataset results.

After launch, inspect the live [execution dashboard](live_wandb_execution_dashboard.md). Each measurement set has its own mapping and preprocessing QC. The final [MuData dictionary](mudata_schema.md), [output guide](output.md) and [configuration guide](configuration.md) explain the resulting data.

## What happens next

1. SeqSpec validation and reference preparation.
2. RNA, guide, and optional HTO mapping, followed by per-measurement-set RNA cell calling and QC.
3. RNA/guide barcode intersection, guide assignment, optional HTO singlet and clone filters, then post-concatenation mitochondrial/gene QC.
4. A default run stops at the checkpoint. Full runs and continuations perform inference using the **raw-count** MuData; temporary normalized PCA/UMAP data are visualization-only.
5. Full runs and continuations publish the selected inference results and diagnostics.

See [current QC and filtering order](postconcat_embedding_qc.md) and [inference](inference.md) for the exact behavior and configurable exceptions.
