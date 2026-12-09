# Example configs and datasets

The website builds these downloads from `main`. For a new installation,
[check the launcher](usage.md#install-and-check-the-launcher) and use the
examples from the same checkout. For `v1.2.0-rc.1`, use the copies in
`examples/datasets/` from that release candidate. The older `v1.1.0` tag lacks the
`examples/` directory and its preparation script. Each website ZIP includes
its own copy of the script. Reads and barcode allowlists are separate downloads.

For a published figure, [check which run and revision produced it](reproducibility.md) before using these templates.

## Configuration downloads

Choose an assay overlay or Slurm template from the [configuration downloads](configuration.md#config-downloads).
The same page explains its basic and advanced parameters.

## Study inputs

**Check access before downloading.** The Gasperini and Replogle input notes
link to public study records. The Gary Hon bundle contains metadata and file
identifiers, but its three IGVF measurement sets currently require access.
To explore results without credentials, see the [results gallery](output-gallery.md)
or the [dashboard snapshots](temporary-benchmarks.md).

Each ZIP contains the assay config, samplesheet, measurement-set
metadata, guide metadata, and modality SeqSpecs. The Gary Hon example also
includes HTO metadata and a FASTQ accession manifest. Get the reads and cell-barcode
allowlist from the sources in the dataset README. The file layout in each
samplesheet preserves the corresponding run's modality and lane pairing.

| Dataset | Measurements | Downloads |
|---|---:|---|
| Gasperini at-scale K562 CRISPRi | 32 sets · 388 rows | [ZIP](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/gasperini_at_scale.zip) · [Config](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/gasperini_at_scale/nextflow.config) · [Samplesheet](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/gasperini_at_scale/samplesheet.csv) · [Input notes](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/gasperini_at_scale/) |
| Replogle K562 day-6 essential genes | 48 GEM groups · 576 rows | [ZIP](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/replogle_k562_essential.zip) · [Config](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/replogle_k562_essential/nextflow.config) · [Samplesheet](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/replogle_k562_essential/samplesheet.csv) · [Input notes](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/replogle_k562_essential/) |
| Gary Hon WTC11 TF benchmark | 3 sets · 12 rows | [ZIP](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/gary_hon_tf_benchmark.zip) · [Config](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/gary_hon_tf_benchmark/nextflow.config) · [Samplesheet](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/gary_hon_tf_benchmark/samplesheet.csv) · [Input notes](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/gary_hon_tf_benchmark/) |

The [examples directory on GitHub](https://github.com/pinellolab/CRISPR_Pipeline/tree/main/examples)
also contains these files. In a clone, the shared helper is
`examples/prepare_samplesheet.py`. In a ZIP, it is next to `samplesheet.csv`.

### Verify your download

Save [SHA256SUMS](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/SHA256SUMS)
and the [source revision](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/source-revision.txt)
alongside the ZIP from the same website build. Compare the output of
`sha256sum <filename>.zip` (macOS `shasum -a 256 <filename>.zip`) with the
line for that filename. If you downloaded all three ZIPs, run
`sha256sum -c SHA256SUMS` in their directory. If a check fails, download
the archive and checksums again before using the files.

The revision identifies the checkout that packaged these examples. It says
`unknown` when Git metadata is unavailable or the packaging inputs have local
changes. The checksums cover only the ZIPs. Neither file establishes which
revision or external data produced a manuscript figure.

### Resolve the samplesheet

Each ZIP includes `prepare_samplesheet.py`. Run it against the supplied
samplesheet with the local directories containing the reads and allowlist.
The script resolves the included metadata and SeqSpecs inside the example
directory and checks that each nonempty file path resolves to a file.
It does not download inputs or verify their contents or checksums. Keep the
relative subdirectories shown in the template under the two supplied roots.
Choose a new output filename. The helper refuses to overwrite existing files.

```bash
python3 /path/to/example/prepare_samplesheet.py /path/to/example/samplesheet.csv \
  --fastq-dir /shared/data/reads --barcode-dir /shared/data/allowlists \
  --output /shared/run/samplesheet.csv

nextflow -c /path/to/example/nextflow.config -c /path/to/site.config \
  run main.nf -profile slurm \
  --input /shared/run/samplesheet.csv --outdir /shared/run/results \
  --ANALYSIS_mode checkpoint -work-dir /shared/run/work
```

Run Nextflow from your pinned checkout. Set your site's Slurm queue, container
runtime and shared cache using the [Slurm recipe](run-recipes.md#slurm-configuration).
Use `--ANALYSIS_mode full` for inference in the same invocation. The checkpoint
is the recommended first run for input and cohort review.

## Input formats

For smaller format references, see the [minimal RNA/guide samplesheet](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/samplesheet.csv),
[hashing samplesheet](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/hashing_samplesheet.csv),
[RNA SeqSpec](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/rna_seqspec.yml),
[guide SeqSpec](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/guide_seqspec.yml),
[HTO SeqSpec](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/hash_seqspec.yml),
[guide metadata](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/guide_metadata.tsv), and
[HTO metadata](https://pinellolab.github.io/CRISPR_Pipeline/downloadable-examples/hash_metadata.tsv).

## Completed benchmark output

The [Gary Hon full-depth benchmark on Synapse (access required)](https://www.synapse.org/Synapse:syn78349990)
contains the completed inference MuData, Parquet tables, QC archive, dashboard,
and run provenance. See the [results gallery](output-gallery.md) for plots
and the [output guide](output.md) for file definitions.
