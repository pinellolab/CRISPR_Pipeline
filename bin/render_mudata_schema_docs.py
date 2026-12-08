#!/usr/bin/env python3
"""Render docs/mudata_schema.md from the canonical MuData field catalog."""

from __future__ import annotations

import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
CATALOG = ROOT / "docs" / "mudata_schema_catalog.tsv"
OUTPUT = ROOT / "docs" / "mudata_schema.md"


def esc(value: str) -> str:
    return value.replace("|", "\\|").replace("\n", " ")


def main(output: Path = OUTPUT) -> None:
    with CATALOG.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    sections: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        sections.setdefault(row["sheet"], []).append(row)

    lines = [
        "# MuData field reference",
        "",
        "A MuData file stores one row per retained cell. The `gene` and `guide` modalities hold raw counts in `.X`. Binary calls are stored separately in `guide.layers['guide_assignment']`. Runs with hashing also contain a `hashing` modality.",
        "",
        "## Find the file",
        "",
        "| Run | Published files relative to the output directory |",
        "|---|---|",
        "| Checkpoint (default) | `preinference_checkpoint/<run-name>/preinference_mudata.h5mu` and `preinference_manifest.json` in the same directory. This stage precedes inference. |",
        "| Default inference | `pipeline_outputs/inference_mudata.h5mu` contains the annotated local and global tables in `MuData.uns`. If the output directory is already named `pipeline_outputs`, look directly inside it. |",
        "| Experimental Python inference | The [Python result tables and plots](inference.md#pysceptre-inference_methodpysceptre) appear under `inference/`. The process passes its H5MU to downstream tasks and leaves it in the Nextflow work directory. |",
        "",
        "Download the [field dictionary](mudata_schema_catalog.tsv) as a tab-separated file. The `sheet` column identifies each section. This page is generated from the same file with `python3 bin/render_mudata_schema_docs.py`.",
        "",
        "## Scope and stability",
        "",
        "**Always** refers to the standard samplesheet workflow after the producing stage. Imported files and synthetic inputs that bypass preprocessing can omit those fields. Additional `guide.var` columns can come from input metadata. The default merger removes older `cis_*` and `trans_*` aliases and the unannotated `per_*_results` keys. Python inference writes unannotated and annotated local tables with unprefixed metrics and produces no global tables.",
        "",
        "During configured inference, the pipeline replaces the top-level `MuData.obs` with the selected design. Look in each modality’s `.obs` for earlier QC annotations. Check `MuData.uns['inference_continuous_covariates']` and `MuData.uns['inference_batch_covariate']` for retained terms. A constant batch can be dropped even when requested.",
        "",
        "The catalog began with an audit of `dev` commit `33d068dad7f8163c313bd6fa62aa45c6b35bffa2` and completed SCEPTRE, CLEANSER, enhancer-screen, Gasperini, and Replogle outputs. Optional fields vary by assay. For a particular run, inspect its H5MU and recorded pipeline commit.",
        "",
        "Samplesheet `cov_*` fields are measurement-set-level annotations. Checkpoint `external_*` fields are per-cell numeric annotations. The selected inference design is recorded in `MuData.uns`; review it before comparing runs.",
        "",
    ]
    for section, group in sections.items():
        lines += [f"## {section}", "", "| Path | Field | Type | Availability | Description | Producer/source |", "|---|---|---|---|---|---|"]
        for row in group:
            lines.append("| " + " | ".join(esc(row[key]) for key in ("path", "field", "type", "availability", "description", "producer_or_source")) + " |")
        lines.append("")
    output.write_text("\n".join(lines))
    print(f"Wrote {output} with {len(rows)} catalog rows")


if __name__ == "__main__":
    main()
