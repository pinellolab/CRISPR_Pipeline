# Clone filtering and sequencing-saturation QC

Both analyses run in the pipeline base container. Clone filtering is disabled
by default, while sequencing-saturation QC is enabled by default. They can be
configured independently.

## Guide-barcode clone detection

Enable clone detection after guide assignment and before inference:

```groovy
params {
    ENABLE_CLONE_REMOVAL = true
    CLONE_REMOVAL_action = 'drop_clonal'
    CLONE_REMOVAL_alpha = 0.05
    CLONE_REMOVAL_min_clone_size = 2
}
```

The implementation follows the agglomerative hypergeometric method described
by Wang et al. and its MIT-licensed reference implementation:

- Paper: https://doi.org/10.1186/s12864-022-08359-1
- Reference scripts: https://github.com/yihan1119/Group_clone/tree/main/Scripts
- Copied license: `third_party/Group_clone_LICENSE`

For every cell, the set of positive values in
`guide.layers['guide_assignment']` is treated as its guide barcode. The cell is
compared with the representative cell of each previously identified clone.
The overlap is tested with `scipy.stats.hypergeom.sf(overlap - 1, M, n, N)`
and the alpha is Bonferroni-corrected over all possible cell pairs. A cell
matching no clone starts a clone, a cell matching one clone joins it, and a
cell matching multiple clones is labeled ambiguous/doublet.

Like the reference implementation, grouping is sequential and therefore uses
the first cell of each discovered group as its representative. The pipeline
makes the traversal deterministic by preserving the MuData cell order and
writes every assignment to an audit table.

Actions are:

- `mark_only`: preserve every cell, including ambiguous ones, and annotate
  the retained MuData with each cell's clone status instead of removing
  anything.
- `drop_clonal`: remove every member of clone groups at least
  `CLONE_REMOVAL_min_clone_size`, plus ambiguous cells.
- `keep_representative`: retain the cell with the largest RNA UMI total in
  each detected clone and remove its other members plus ambiguous cells.

### Obs annotations

Every retained cell in `obs`, `gene.obs`, and `guide.obs` of the output
MuData gets:

- `clone_id`: the detected clone label (`clone_<n>`) or `ambiguous`.
- `clone_size`: number of cells in that clone (`1` for ambiguous cells).
- `clone_representative`: whether the cell is the clone's representative
  (highest RNA UMI total).
- `clone_status`: a pandas category with levels `non_clonal`,
  `clonal_retained`, `clonal_removed`, `ambiguous_retained`, and
  `ambiguous_removed`. Removed cells are excluded from the output MuData
  for every action, so `clonal_removed`/`ambiguous_removed` never appear in
  these obs columns; they only appear in `clone_cell_assignments.tsv`
  (the full per-cell audit table, which covers removed cells too). The
  category dtype on the output obs still carries all five levels.
- `is_clonal`: boolean, `clone_size >= CLONE_REMOVAL_min_clone_size`. This is
  independent of ambiguity: an ambiguous cell has `clone_size == 1` and is
  therefore never `is_clonal`.

With `mark_only`, these columns let downstream QC (notably the post-clone
UMAP/PCA panels, which colour by `is_clonal` and `clone_size` when present)
show clonal and ambiguous cells without having removed them from the
dataset.

This method is not a generic low-MOI duplicate detector. The source paper used
approximately 20,000 guides and a median of 32 guides per cell and recommends
at least 1,000 guides and at least 10 guides per cell. The pipeline therefore
keeps it opt-in and reports `low_power_warning` in the dashboard when that rule
of thumb is not met.

Outputs are published under `clone_removal/` and copied into the dashboard:

- `clone_cell_assignments.tsv`: every input cell, clone, status, and retention.
- `clone_groups.tsv`: clone sizes and retained counts.
- `clone_metrics.tsv` and `.json`: run-level filtering and applicability QC.
- `clone_filter_summary.png`: clone-size and filter-outcome visualization.

## 10x-style sequencing saturation

RNA saturation curves are enabled by default:

```groovy
params {
    ENABLE_SEQUENCING_SATURATION = true
    SATURATION_downsample_fractions = '0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0'
}
```

The implementation reads each mapping batch's corrected and sorted
`output.unfiltered.bus`. It restricts the calculation to cell barcodes retained
by RNA preprocessing and to equivalence classes mapping unambiguously to one
gene. For a molecule supported by `r` usable reads, its probability of being
observed at read fraction `p` is calculated analytically as
`1 - (1 - p)^r`. No downsampled FASTQs are written.

At each depth, sequencing saturation is:

```text
1 - expected unique (cell barcode, UMI, gene) molecules / expected usable reads
```

This matches the duplicate-read definition documented by 10x Genomics. The
curves also report median and mean expected UMIs and genes per retained
cell. These are RNA mapping curves; the pipeline does not substitute RNA
saturation for guide capture saturation.

Outputs are published under `sequencing_saturation/` and copied into the
dashboard:

- `sequencing_saturation_curve.tsv`: aggregate and per-batch rarefaction
  data, with `mean_umis_per_cell` and `mean_genes_per_cell` alongside the
  existing `median_umis_per_cell`/`median_genes_per_cell` columns. For the
  combined "all" batch, the means are computed from the pooled per-cell
  expected-UMI and expected-gene matrices across measurement sets, not an
  average of each set's own mean.
- `sequencing_saturation_metrics.tsv`: full-depth endpoint metrics.
- `sequencing_saturation_curve.png`: saturation, UMI, and gene curves.
- `sequencing_saturation_mean_reads_vs_umis.{png,pdf}` plus
  `sequencing_saturation_mean_reads_vs_umis_data.tsv`: mean gene reads per
  cell versus mean UMIs per cell, one line per measurement set plus the
  combined "all" curve, with a dashed `y = x` reference line.
- `sequencing_saturation_method.json`: exact population and mapping rules.

10x definitions:

- https://www.10xgenomics.com/support/software/cell-ranger/9.0/analysis/outputs/cr-3p-outputs-metrics-count
- https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/analysis/web-summary
