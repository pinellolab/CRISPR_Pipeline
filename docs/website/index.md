# UniPerturb

<span id="crispr-pipeline"></span>

<p align="center">
  <img src="../../images/uniperturb.svg" width="200" alt="UniPerturb unicorn in IGVF teal">
</p>

UniPerturb is the official IGVF Perturb-seq pipeline.
It turns RNA, guide and optional hashtag reads from
single-cell perturbation screens into quality-controlled count matrices and
perturbation results. It records what changed at each stage, from SeqSpec
validation and mapping through guide assignment and inference.

The GitHub repository and documentation URLs still use `CRISPR_Pipeline`.
This site follows [`main`](https://github.com/pinellolab/CRISPR_Pipeline/tree/main).
For a new installation, [record the exact commit](../usage.md#install-and-check-the-launcher)
and use the examples from that checkout. The older
[`v1.1.0` tag](https://github.com/pinellolab/CRISPR_Pipeline/tree/v1.1.0)
has different defaults and lacks the current study bundles.

The default run uses R SCEPTRE for guide assignment and stops at a checkpoint.
Full runs continue to [inference with R SCEPTRE and PerTurbo](../inference.md).

## Start running

- [Install and prepare inputs](../usage.md), including the
  [samplesheet](../samplesheet.md), [SeqSpec](../seqspec.md), and [guide/HTO metadata](../guide-metadata.md).
- [Run on Slurm](../run-recipes.md#slurm-configuration) with Nextflow 26.04.6 and
  the [bundled execution dashboard plugin](../plugin-installation.md).
- [Choose basic and advanced settings](../configuration.md) for your assay, QC, and inference.
- [Download current configs and study examples](../examples.md), including
  CC-Perturb-seq, TAP-seq, Gasperini, Replogle, and the Gary Hon TF benchmark.
- [Stop at Post Concatenation QC and continue later](../preinference_checkpoint_user_guide.md).
  The default checkpoint publishes the QC report and a MuData handoff.

## Understand results

- [Verify a published result](../reproducibility.md) by matching its source data, run record and code revision.

- [Current QC order](../postconcat_embedding_qc.md) explains when cells enter and leave each stage.
  The [older filtering diagrams](../filtering_workflow.md) document historical runs.
- [Inference and calibration](../inference.md) cover local SCEPTRE/PerTurbo tests,
  transcriptome-wide PerTurbo tests, and the non-targeting-control diagnostic.
- [Outputs](../output.md), [MuData fields](../mudata_schema.md), and the
  [configuration guide](../configuration.md) describe the outputs and the settings that affect them.
- [Results gallery](../output-gallery.md) shows real figures and dashboards.
  [Temporary benchmark review](../temporary-benchmarks.md)

## Project and support

[Source](https://github.com/pinellolab/CRISPR_Pipeline) ·
[Changelog](https://github.com/pinellolab/CRISPR_Pipeline/blob/main/CHANGELOG.md) ·
[Report an issue](https://github.com/pinellolab/CRISPR_Pipeline/issues) ·
[Tool and method citations](https://github.com/pinellolab/CRISPR_Pipeline/blob/main/CITATIONS.md)

Parameter and MuData
references are generated from the checked-in schema and field catalog.
