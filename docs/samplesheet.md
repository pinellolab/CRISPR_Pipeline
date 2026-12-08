# Samplesheet

The pipeline reads a CSV or TSV with one row per modality/read-pair (and, when relevant, lane) within a `measurement_sets` ID. RNA and guide rows belonging to the same biological measurement must share that ID. A hash row is required when `ENABLE_DATA_HASHING=true`. Do not substitute the old nf-core three-column samplesheet.

```csv
R1_path,R2_path,file_modality,measurement_sets,sequencing_run,lane,seqspec,barcode_onlist,guide_design,barcode_hashtag_map
/data/SET1_RNA_R1.fastq.gz,/data/SET1_RNA_R2.fastq.gz,scRNA,SET1,RUN1,1,/refs/rna_seqspec.yml,/refs/barcodes.txt,/refs/guide_metadata.tsv,
/data/SET1_GUIDE_R1.fastq.gz,/data/SET1_GUIDE_R2.fastq.gz,gRNA,SET1,RUN1,1,/refs/guide_seqspec.yml,/refs/barcodes.txt,/refs/guide_metadata.tsv,
```

Replace the illustrative paths with files accessible to every execution node.
The row validator requires **eight headers**. Supply values on every row for
`R1_path`, `file_modality`, `measurement_sets`, `sequencing_run`, `seqspec`,
`barcode_onlist` and `guide_design`. The `lane` header is required, but its values may be blank.

**Use one shared set of references per run.** The workflow takes the first
SeqSpec for each modality, the first RNA barcode onlist, the first guide design
and, when enabled, the first HTO metadata table. Different paths on later rows do not
select different references for those sets. Repeat the same onlist and guide
design across all rows. Keep the modality spelling and capitalization
consistent across lanes.

| Column | Meaning |
|---|---|
| `R1_path`, `R2_path` | FASTQ paths for that modality/read pair. Preserve correct R1/R2 orientation and lane pairing. |
| `file_modality` | `scRNA`, `gRNA`, or `hash`. |
| `measurement_sets` | Stable join key for RNA/guide/optional HTO from the same measurement set; used for per-set QC and batch labeling. |
| `sequencing_run`, `lane` | Run and lane labels. The workflow groups rows by modality and measurement set, then sorts the file pairs by run, lane and paths. |
| `seqspec` | SeqSpec YAML for this modality. |
| `barcode_onlist` | RNA cell-barcode whitelist/onlist, matching the chemistry. |
| `guide_design` | Tab-separated [guide metadata](guide-metadata.md) with a header. |
| `barcode_hashtag_map` | Tab-separated HTO metadata with `hash_id` and `sequence` headers for `hash` rows when hashing is enabled. |
| `cov_*` | Optional measurement-set covariates, for example `cov_day`, `cov_replicate`, `cov_pool`. They must be consistent and nonempty on all rows of the set; see [covariates](samplesheet_covariates.md). |

The row parser accepts an empty `R2_path`, but the guide and HTO checks require
paired reads. Supply both paths for those modalities. Within one modality and
measurement set, mixing single-end and paired-end rows fails validation.
For runs without hashing, `barcode_hashtag_map` may be empty or omitted.
Unrelated extra columns do not enter the model.

`DEMO_MODE=true` deterministically chooses one complete eligible measurement set, retaining all of its lanes; its output is a diagnostic only. Download the [current format example](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/samplesheet.csv) and replace its illustrative paths before running.

Before launch, check that each set has RNA and guide rows; that the HTO row and mapping exist if requested; that `seqspec` and metadata files resolve; and that barcode onlist, barcode replacement (if used), and guide orientation agree across modalities. The dashboard's mapping overlap QC is the first run-time check of those assumptions.

For an HTO assay, compare the [three-modality example](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/hashing_samplesheet.csv) and set `ENABLE_DATA_HASHING=true`. The current validator still expects core fields on every HTO row; supply the same onlist and guide design path used by the set, as well as `barcode_hashtag_map`.
