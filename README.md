# UniPerturb

<a name="crispr-pipeline"></a>

<p align="center">
  <a href="https://pinellolab.github.io/CRISPR_Pipeline/">
    <img src="images/uniperturb.svg" width="260" alt="UniPerturb unicorn with a DNA double-helix horn and a mane of guide RNA hairpins">
  </a>
</p>

UniPerturb is the official IGVF Perturb-seq pipeline.
This Nextflow workflow turns raw single-cell CRISPR
screen reads into quality-controlled count matrices and perturbation results.
It supports transcriptome-wide and targeted assays with RNA, guide RNA, and
optional hashtag oligo (HTO) libraries.

[![UniPerturb workflow, from sequencing and metadata to count matrices, quality control, inference, and reports](images/crispr_pipeline.png)](https://pinellolab.github.io/CRISPR_Pipeline/)

**[Documentation](https://pinellolab.github.io/CRISPR_Pipeline/)** ·
**[Install and verify](https://pinellolab.github.io/CRISPR_Pipeline/usage/#install-and-check-the-launcher)**

**Release candidate v1.2.0-rc.1** · [Installation instructions for this version](docs/usage.md#install-and-check-the-launcher)

The website and downloadable examples follow `main`. Use the examples in your
checkout or source archive to match your version. Record the Git commit with
`git rev-parse HEAD` or keep the archive checksum when sharing results.
The [v1.1.0 tag](https://github.com/pinellolab/CRISPR_Pipeline/tree/v1.1.0)
predates the current example bundles and Nextflow startup fixes.

By default, R SCEPTRE assigns guides and the pipeline stops at a checkpoint.
Full runs continue to [inference with R SCEPTRE and PerTurbo](https://pinellolab.github.io/CRISPR_Pipeline/inference/).

The repository and checkout directory retain the name `CRISPR_Pipeline` so
existing links and installations keep working.

## What it does

- **Map and quantify** RNA, guides, and optional HTOs using SeqSpec-defined read structure.
- **Apply QC and call guides**, with optional HTO demultiplexing. Collect raw counts, annotations, and guide assignments in MuData.
- **Review QC before inference.** The default checkpoint publishes a dashboard and MuData handoff. Full runs add local SCEPTRE and PerTurbo tests and global PerTurbo tests.

## Start here

| Task | Guide |
| --- | --- |
| Install and run | [Quick start](https://pinellolab.github.io/CRISPR_Pipeline/usage/) · [Slurm setup](https://pinellolab.github.io/CRISPR_Pipeline/run-recipes/#slurm-configuration) |
| Prepare inputs | [Dataset examples](https://pinellolab.github.io/CRISPR_Pipeline/examples/) · [Basic and advanced configuration](https://pinellolab.github.io/CRISPR_Pipeline/configuration/) |
| Reproduce a published result | [Check the source data, run record and code revision](docs/reproducibility.md) |
| Review results | [Dashboard](https://pinellolab.github.io/CRISPR_Pipeline/live_wandb_execution_dashboard/) · [Output files](https://pinellolab.github.io/CRISPR_Pipeline/output/) |

[GitHub Issues](https://github.com/pinellolab/CRISPR_Pipeline/issues) · [Citations](CITATIONS.md)
