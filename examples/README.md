# CRISPR Pipeline examples

The examples are distributed with `main` and as ZIP files on the website. The older `v1.1.0` tag predates this directory. See the
[website's examples guide](https://pinellolab.github.io/CRISPR_Pipeline/examples/)
for downloads and launch instructions.

See [what the examples cover](../docs/reproducibility.md#what-the-examples-cover) before comparing an archived result.

- [Gasperini at-scale K562 CRISPRi](datasets/gasperini_at_scale/)
- [Replogle K562 day-6 essential genes](datasets/replogle_k562_essential/)
- [Gary Hon WTC11 TF benchmark](datasets/gary_hon_tf_benchmark/)

Supply FASTQs and the cell-barcode allowlists separately. From the repository
root, run `python3 examples/prepare_samplesheet.py --help` to localize a
samplesheet. Each assay config inherits defaults and containers from the
pipeline root. Site profiles and resource settings are documented on the site.
