#!/usr/bin/env python3
"""Raw-count post-concatenation QC, with visualization-only Scanpy normalization.

No normalized matrix, PCA, or neighbor graph is written into the output MuData.
"""
import argparse
import json
import re
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import mudata as md
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from plot_style import (
    CMAP_POSITIVE,
    DAY_COLORS,
    MIN_FONTSIZE,
    SINGLE_COLOR,
    TWO_CATEGORY_COLORS,
    categorical_palette,
    light_first_order,
    save_figure,
    scatter_edge_kwargs,
    set_style,
)


CONTROL_TYPES = {'safe-targeting', 'non-targeting', 'negative control'}


def vector(x):
    return np.asarray(x).ravel()


def normalize_gene_id(value):
    """Normalize versioned Ensembl IDs while leaving symbols unchanged."""
    text = str(value).strip()
    if text.upper().startswith('ENSG'):
        return text.split('.', 1)[0]
    return text


def boolean_series(values):
    return values.map(
        lambda value: bool(value) if isinstance(value, (bool, np.bool_))
        else str(value).strip().lower() in {'true', '1', 't', 'yes'}
    )


def target_gene_assignment_support(mdata, gene):
    """Count unique assigned cells for canonical non-control target genes."""
    guide = mdata.mod['guide']
    if 'guide_assignment' not in guide.layers:
        raise ValueError("Target-aware gene rescue requires guide.layers['guide_assignment']")
    required = {'intended_target_name', 'targeting'}
    missing = required.difference(guide.var.columns)
    if missing:
        raise ValueError(f'Target-aware gene rescue missing guide metadata: {sorted(missing)}')

    targeting = boolean_series(guide.var['targeting'])
    guide_type = guide.var.get('type', pd.Series('', index=guide.var_names)).astype(str).str.strip().str.lower()
    canonical = targeting & ~guide_type.isin(CONTROL_TYPES)

    gene_ids = pd.Index([normalize_gene_id(value) for value in gene.var_names])
    id_to_position = {value: index for index, value in enumerate(gene_ids)}
    symbol_to_position = {}
    symbols = pd.Index(gene_symbols(gene)).astype(str)
    symbol_counts = pd.Series(symbols).value_counts()
    for index, symbol in enumerate(symbols):
        if symbol and symbol_counts.get(symbol, 0) == 1:
            symbol_to_position[symbol] = index

    guide_positions = []
    gene_positions = []
    matched_by_id = matched_by_symbol = 0
    for guide_position in np.flatnonzero(canonical.to_numpy()):
        target = normalize_gene_id(guide.var.iloc[guide_position]['intended_target_name'])
        gene_position = id_to_position.get(target)
        if gene_position is not None:
            matched_by_id += 1
        else:
            gene_position = symbol_to_position.get(target)
            if gene_position is not None:
                matched_by_symbol += 1
        if gene_position is not None:
            guide_positions.append(guide_position)
            gene_positions.append(gene_position)

    support = np.zeros(gene.n_vars, dtype=np.int64)
    intended = np.zeros(gene.n_vars, dtype=bool)
    if guide_positions:
        unique_gene_positions = np.array(sorted(set(gene_positions)), dtype=np.int64)
        compact = {position: index for index, position in enumerate(unique_gene_positions)}
        guide_to_target = sp.csr_matrix(
            (
                np.ones(len(guide_positions), dtype=np.int32),
                (guide_positions, [compact[position] for position in gene_positions]),
            ),
            shape=(guide.n_vars, len(unique_gene_positions)),
        )
        assignment = sp.csr_matrix(guide.layers['guide_assignment'])
        assignment = assignment.astype(bool).astype(np.int32)
        cell_by_target = assignment @ guide_to_target
        compact_support = vector((cell_by_target > 0).sum(axis=0)).astype(np.int64)
        support[unique_gene_positions] = compact_support
        intended[unique_gene_positions] = True

    details = {
        'canonical_targeting_guides': int(canonical.sum()),
        'matched_guides_by_gene_id': matched_by_id,
        'matched_guides_by_unique_symbol': matched_by_symbol,
        'unmatched_canonical_targeting_guides': int(canonical.sum()) - len(guide_positions),
        'canonical_intended_target_genes': int(intended.sum()),
    }
    return intended, support, details


def gene_filter_decisions(mdata, gene, global_fraction, rescue_enabled,
                          rescue_min_assigned_cells, rescue_min_detected_fraction):
    if not 0 <= global_fraction < 1 or not 0 <= rescue_min_detected_fraction < 1:
        raise ValueError('Gene-support fractions must be in [0, 1)')
    if rescue_min_assigned_cells < 1:
        raise ValueError('Target rescue minimum assigned cells must be positive')
    support = vector((gene.X > 0).sum(0)).astype(np.int64)
    detected_fraction = support / gene.n_obs
    required = max(1, int(np.ceil(gene.n_obs * global_fraction)))
    global_keep = support >= required
    intended = np.zeros(gene.n_vars, dtype=bool)
    assigned_cells = np.zeros(gene.n_vars, dtype=np.int64)
    target_details = {}
    rescue_keep = np.zeros(gene.n_vars, dtype=bool)
    if rescue_enabled:
        intended, assigned_cells, target_details = target_gene_assignment_support(mdata, gene)
        rescue_keep = (
            intended
            & (assigned_cells >= rescue_min_assigned_cells)
            & (detected_fraction >= rescue_min_detected_fraction)
        )
    keep = global_keep | rescue_keep
    reason = np.full(gene.n_vars, 'removed', dtype=object)
    reason[rescue_keep & ~global_keep] = 'target_aware_rescue'
    reason[global_keep] = 'global_prevalence'
    table = pd.DataFrame({
        'gene_id': gene.var_names.astype(str),
        'gene_symbol': gene_symbols(gene),
        'detected_cells': support,
        'detected_fraction': detected_fraction,
        'canonical_intended_target': intended,
        'assigned_target_positive_cells': assigned_cells,
        'passes_global_prevalence': global_keep,
        'passes_target_aware_rescue': rescue_keep,
        'keep_gene': keep,
        'keep_reason': reason,
    })
    return keep, required, table, target_details


def slug(x):
    return re.sub(r'[^A-Za-z0-9_.-]', '_', str(x))


def save(fig, path):
    fig.tight_layout()
    fig.savefig(path, dpi=150, facecolor='white', bbox_inches='tight')
    plt.close(fig)


def plot_postconcat_qc_flow(labels, outpath):
    fig, ax = plt.subplots(figsize=(10, 7))
    ax.axis('off')
    for index, label in enumerate(labels):
        y = 0.9 - index * 0.24
        ax.text(.5, y, label, ha='center', va='center', fontsize=MIN_FONTSIZE,
                bbox=dict(boxstyle='round,pad=.6', facecolor='#f0f9ff', edgecolor='#0284c7'))
        if index:
            ax.annotate('', xy=(.5, y+.075), xytext=(.5, y+.16), arrowprops=dict(arrowstyle='->'))
    save(fig, outpath)


def qc_observations(mdata, batch_key):
    gene = mdata.mod['gene']
    obs = gene.obs.copy()
    obs['total_counts'] = vector(gene.X.sum(axis=1))
    obs['n_genes_by_counts'] = vector((gene.X > 0).sum(axis=1))
    # These percentages are calculated before feature filtering upstream.
    # Recalculating after gene filtering would change the denominator.
    for key in ('pct_counts_mt', 'percent_mito'):
        if key in obs:
            obs['pct_counts_mt'] = pd.to_numeric(obs[key], errors='coerce')
            break
    else:
        raise ValueError('Missing pre-feature-filter mitochondrial percentage')
    if batch_key not in obs:
        if batch_key in mdata.obs:
            obs[batch_key] = mdata.obs[batch_key].reindex(obs.index)
        elif batch_key in mdata.mod['guide'].obs:
            obs[batch_key] = mdata.mod['guide'].obs[batch_key].reindex(obs.index)
        else:
            obs[batch_key] = 'all'
    assignment = mdata.mod['guide'].layers['guide_assignment']
    obs['n_guides_assigned'] = vector((assignment > 0).sum(axis=1))
    for name in (column for column in obs if column.startswith('cov_')):
        values = obs[name].astype(str)
        numeric = pd.to_numeric(values, errors='coerce')
        if numeric.notna().all() and not values.str.match(r'[+-]?0\d+').any():
            obs[name] = numeric.astype(float)
    return obs


def measurement_panels(before, after, batch_key, cutoff, outdir):
    rows = []
    for number, label in enumerate(sorted(before[batch_key].astype(str).unique())):
        pre = before.loc[before[batch_key].astype(str) == label]
        post = after.loc[after[batch_key].astype(str) == label]
        fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharex='col', sharey='col')
        for row, data, title in ((0, pre, 'Before mitochondrial filter'), (1, post, 'After mitochondrial filter')):
            ax = axes[row, 0]
            points = ax.scatter(np.log1p(data.total_counts), np.log1p(data.n_genes_by_counts),
                                c=data.pct_counts_mt, vmin=0, vmax=100, s=3, rasterized=True)
            fig.colorbar(points, ax=ax, label='Mitochondrial counts (%)')
            ax.set(xlabel='log1p RNA UMIs', ylabel='log1p detected genes', title=f'{title}: {len(data):,} cells')
            axes[row, 1].hist(data.pct_counts_mt, bins=np.linspace(0, 100, 51), color='#0284c7')
            axes[row, 1].axvline(cutoff, color='#dc2626', linestyle='--')
            axes[row, 1].set(xlabel='Mitochondrial counts (%)', ylabel='Cells')
            if len(data):
                axes[row, 2].boxplot([np.log1p(data.total_counts), np.log1p(data.n_genes_by_counts)],
                                    tick_labels=['RNA UMIs', 'Detected genes'], showfliers=False)
            axes[row, 2].set(ylabel='log1p value')
        fig.suptitle(f'{label}: post-concatenation QC, MT ≤ {cutoff:g}% | {len(pre):,} → {len(post):,} cells')
        save(fig, outdir / f'measurement_{number}_{slug(label)}_qc.png')
        rows.append(dict(measurement_set=label, cells_before=len(pre), cells_after=len(post),
                         cells_removed=len(pre)-len(post), threshold=cutoff, filter='pct_counts_mt <= threshold'))
    pd.DataFrame(rows).to_csv(outdir / 'measurement_filter_flow.tsv', sep='\t', index=False)


def gene_symbols(adata):
    """Return one symbol per feature without changing the delivered feature index."""
    for key in ('symbol', 'gene_symbol', 'gene_name'):
        if key in adata.var:
            values = adata.var[key].astype(object).fillna('').astype(str).to_numpy()
            return np.where(values != '', values, adata.var_names.astype(str))
    return adata.var_names.astype(str).to_numpy()


def score_cell_cycle(temp, args):
    result = dict(requested=args.cell_cycle, reference=args.reference, tapseq_mode=args.tapseq_mode,
                  status='skipped')
    if args.cell_cycle == 'off':
        result['reason'] = 'disabled by QC_EMBEDDING_cell_cycle'
        return result
    if args.tapseq_mode and args.cell_cycle != 'on':
        result['reason'] = 'automatic scoring disabled for targeted TAP-seq panels'
        return result
    if args.reference not in ('human', 'mouse'):
        result['reason'] = f'no packaged markers for reference={args.reference}'
        return result
    markers = [line.strip() for line in args.cell_cycle_genes.read_text().splitlines() if line.strip()]
    if len(markers) < 97:
        raise ValueError(f'Expected 97 Regev cell-cycle markers, found {len(markers)}')
    s_markers, g2m_markers = markers[:43], markers[43:]
    if args.reference == 'mouse':
        s_markers = [gene.title() for gene in s_markers]
        g2m_markers = [gene.title() for gene in g2m_markers]
        result['marker_conversion'] = 'human symbols converted to mouse-style capitalization'
    symbols = pd.Index(gene_symbols(temp))
    # A dedicated temporary view lets Scanpy match symbols while the pipeline's
    # raw-count MuData retains stable Ensembl feature identifiers.
    score_names = symbols.where(symbols.notna() & (symbols != ''), temp.var_names.astype(str))
    score_names = pd.Index(score_names).astype(str)
    score_view = ad.AnnData(X=temp.X, obs=temp.obs.copy(), var=pd.DataFrame(index=score_names))
    score_view.var_names_make_unique()
    s_present = [gene for gene in s_markers if gene in score_view.var_names]
    g2m_present = [gene for gene in g2m_markers if gene in score_view.var_names]
    result.update(marker_source=str(args.cell_cycle_genes), s_markers_total=len(s_markers),
                  g2m_markers_total=len(g2m_markers), s_markers_present=len(s_present),
                  g2m_markers_present=len(g2m_present))
    if min(len(s_present), len(g2m_present)) < args.min_cell_cycle_genes:
        result['reason'] = (f'only {len(s_present)} S and {len(g2m_present)} G2M markers present; '
                            f'minimum is {args.min_cell_cycle_genes} per phase')
        return result
    sc.tl.score_genes_cell_cycle(score_view, s_genes=s_present, g2m_genes=g2m_present,
                                 use_raw=False, random_state=args.seed)
    for key in ('S_score', 'G2M_score', 'phase'):
        temp.obs[key] = score_view.obs[key].to_numpy()
    counts = temp.obs['phase'].value_counts().reindex(['G1', 'S', 'G2M'], fill_value=0)
    pd.DataFrame({'phase': counts.index, 'cells': counts.values,
                  'fraction': counts.values / temp.n_obs}).to_csv(
                      args.outdir / 'cell_cycle_phase_counts.tsv', sep='\t', index=False)
    table = pd.crosstab(temp.obs[args.batch_key].astype(str), temp.obs['phase'], normalize='index')
    table = table.reindex(columns=['G1', 'S', 'G2M'], fill_value=0)
    ax = table.plot.bar(stacked=True, figsize=(max(8, .45 * len(table)), 5),
                        color=['#64748b', '#0ea5e9', '#f97316'])
    ax.set(xlabel='Measurement set', ylabel='Fraction of cells', ylim=(0, 1),
           title=f'{args.stage}: cell-cycle phase by measurement set')
    ax.legend(title='Phase', bbox_to_anchor=(1.01, 1), loc='upper left')
    save(ax.figure, args.outdir / 'cell_cycle_by_measurement_set.png')
    result.update(status='completed', phase_counts={str(k): int(v) for k, v in counts.items()})
    return result


def panel_categorical_palette(labels):
    """categorical_palette(labels), falling back to a cycling tab20+tab20b palette beyond 40 levels.

    Used for measurement-set facet/overlay colouring, where a fixed-size
    legend is not required and cycling colours for very large label counts
    is preferable to raising.
    """
    try:
        return categorical_palette(labels)
    except ValueError:
        base = list(plt.get_cmap("tab20").colors) + list(plt.get_cmap("tab20b").colors)
        return {label: base[i % len(base)] for i, label in enumerate(labels)}


def _is_categorical_key(series):
    """True if an obs column should be coloured as categories, not a colour ramp.

    pandas' is_numeric_dtype treats bool columns as numeric, which would
    otherwise plot them as a 0/1 colour ramp instead of the two-category
    palette.
    """
    return not pd.api.types.is_numeric_dtype(series) or pd.api.types.is_bool_dtype(series)


def resolve_embedding_palette(key, series):
    """Palette, legend location and overflow note for one embedding colour key.

    Numeric (non-boolean) keys get no categorical palette here; the caller
    applies CMAP_POSITIVE ("Blues") as a colour ramp instead. diff_day/cov_day
    use DAY_COLORS when every observed level is in d0..d3. A True/False key
    uses TWO_CATEGORY_COLORS, with True as the dark colour. Other
    categoricals use categorical_palette (tab20, then tab20+tab20b above 20
    levels). Beyond categorical_palette's 40-level limit, this falls back to
    no palette and no legend, with a note for the panel, instead of raising.
    """
    if not _is_categorical_key(series):
        return None, "right margin", None
    levels = sorted(series.astype(str).unique())
    n_levels = len(levels)
    if key in ("diff_day", "cov_day") and set(levels) <= set(DAY_COLORS):
        palette = DAY_COLORS
    elif set(levels) <= {"False", "True"}:
        palette = dict(zip(["False", "True"], TWO_CATEGORY_COLORS))
    elif n_levels <= 40:
        palette = categorical_palette(levels)
    else:
        return None, "none", f"{n_levels} levels; too many to colour distinctly"
    legend_loc = "right margin" if n_levels <= 20 else "none"
    return palette, legend_loc, None


def build_embedding_data(adata, basis, colors, seed=0, max_cells=200_000):
    """Coordinates and colour-key values plotted in one PCA/UMAP QC panel.

    Subsamples to at most max_cells rows (fixed seed) when there are more
    cells than that, so the saved _data.tsv stays small for large runs; the
    rendered panel itself always uses every cell. Returns a DataFrame with
    one row per (subsampled) cell: the barcode, the two embedding
    coordinates, and every colour key's value.
    """
    xy = adata.obsm[f"X_{basis}"][:, :2]
    data = pd.DataFrame(
        {f"{basis}_1": xy[:, 0], f"{basis}_2": xy[:, 1]}, index=adata.obs_names
    )
    for key in colors:
        data[key] = adata.obs[key].to_numpy()
    data = data.rename_axis("cell_barcode").reset_index()
    if len(data) > max_cells:
        print(
            f"{basis}_qc_panel: subsampling {len(data):,} cells to {max_cells:,} "
            f"(seed {seed}) for the data sibling"
        )
        data = data.sample(n=max_cells, random_state=seed).reset_index(drop=True)
    return data


def draw_categorical_embedding_panel(ax, xy, values, palette, size=5, basis="umap"):
    """Manual per-category scatter for a two-category-colored embedding panel.

    sc.pl.embedding has no per-category marker styling, so a panel whose
    resolved palette is exactly the light/dark two-category palette (e.g.
    is_clonal, or any categorical colour key with only 2 observed levels)
    is drawn by hand instead: light_first_order draws TWO_CATEGORY_COLORS[0]
    first and TWO_CATEGORY_COLORS[1] on top of it, and scatter_edge_kwargs
    gives the light category a thin mid-gray edge so it stays visible
    against the white background.
    """
    prefix = "PC" if basis == "pca" else basis.upper()
    for level in light_first_order(palette.keys(), palette):
        mask = values == level
        scatter_kwargs = {"linewidths": 0, **scatter_edge_kwargs(palette[level])}
        ax.scatter(
            xy[mask, 0], xy[mask, 1], s=size, color=palette[level], label=level,
            rasterized=True, **scatter_kwargs,
        )
    ax.set_xlabel(f"{prefix}1")
    ax.set_ylabel(f"{prefix}2")
    ax.legend(frameon=False, markerscale=2, bbox_to_anchor=(1.01, 1), loc="upper left")


def faceted_measurement_pca(temp, args):
    save_plots = getattr(args, "save_plots", True)
    labels = sorted(temp.obs[args.batch_key].astype(str).unique())
    palette = panel_categorical_palette(labels)
    cols = min(5, max(1, len(labels)))
    rows = int(np.ceil(len(labels) / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(4.5 * cols, 4.5 * rows), squeeze=False,
                             sharex=True, sharey=True)
    xy = temp.obsm['X_pca'][:, :2]
    values = temp.obs[args.batch_key].astype(str).to_numpy()
    for ax, label in zip(axes.ravel(), labels):
        selected = values == label
        ax.scatter(xy[:, 0], xy[:, 1], s=.35, c="lightgray", alpha=.12, linewidths=0, rasterized=True)
        facet_kwargs = {"linewidths": 0, **scatter_edge_kwargs(palette[label])}
        ax.scatter(xy[selected, 0], xy[selected, 1], s=.8, color=palette[label], alpha=.6,
                   rasterized=True, **facet_kwargs)
        ax.set_title(f"{label}, n={selected.sum():,}")
        ax.set_xlabel('PC1')
        ax.set_ylabel('PC2')
    for ax in axes.ravel()[len(labels):]:
        ax.axis('off')
    fig.suptitle(f'{args.stage}: global PCA highlighted by measurement set')
    fig.tight_layout()
    facet_data = (
        pd.DataFrame({"pc1": xy[:, 0], "pc2": xy[:, 1], args.batch_key: values}, index=temp.obs_names)
        .rename_axis("cell_barcode")
        .reset_index()
    )
    save_figure(fig, args.outdir, "pca_by_measurement_set", facet_data, save=save_plots)
    plt.close(fig)
    # Dedicated pooled view in the visual style of the reference QC: every
    # retained high-quality cell is shown and colored by measurement set.
    fig, ax = plt.subplots(figsize=(8, 8))
    order = np.random.default_rng(args.seed).permutation(temp.n_obs)
    for label in light_first_order(labels, palette):
        selected = order[values[order] == label]
        pooled_kwargs = {"linewidths": 0, **scatter_edge_kwargs(palette[label])}
        ax.scatter(xy[selected, 0], xy[selected, 1], s=1.2, color=palette[label], alpha=.48,
                   rasterized=True, label=f'{label} (n={len(selected):,})', **pooled_kwargs)
    ax.set(xlabel='PC1', ylabel='PC2',
           title=f"{args.stage}: all n={temp.n_obs:,} high-quality cells colored by measurement set")
    if len(labels) <= 20:
        ax.legend(title="Measurement set", bbox_to_anchor=(1.01, 1), loc="upper left", markerscale=5, frameon=False)
    fig.tight_layout()
    save_figure(ax.figure, args.outdir, "pca_measurement_sets_colored", facet_data, save=save_plots)
    plt.close(ax.figure)


def run_leiden_sweep(temp, args):
    save_plots = getattr(args, "save_plots", True)
    result = dict(enabled=args.enable_leiden, requested_resolutions=args.leiden_resolutions,
                  diagnostic_resolution=args.leiden_diagnostic_resolution,
                  n_iterations=args.leiden_n_iterations, implementation='python-igraph community_leiden')
    if not args.enable_leiden:
        result.update(status='skipped', reason='disabled')
        return result
    import igraph as ig
    adjacency = sp.csr_matrix(temp.obsp['connectivities'])
    graph = ig.Graph.Weighted_Adjacency(adjacency, mode='undirected', attr='weight', loops=False)
    rows = []
    keys = []
    for resolution in args.leiden_resolutions:
        key = f'leiden_res_{resolution:g}'
        partition = graph.community_leiden(objective_function='modularity', weights='weight',
                                           resolution=resolution, n_iterations=args.leiden_n_iterations,
                                           beta=0.01, initial_membership=None)
        labels = pd.Categorical(np.asarray(partition.membership).astype(str))
        temp.obs[key] = labels
        sizes = pd.Series(labels).value_counts()
        rows.append(dict(resolution=resolution, clusters=len(sizes), smallest_cluster=int(sizes.min()),
                         median_cluster=float(sizes.median()), largest_cluster=int(sizes.max()),
                         modularity=float(partition.modularity)))
        keys.append(key)
    pd.DataFrame(rows).to_csv(args.outdir / 'leiden_resolution_summary.tsv', sep='\t', index=False)
    temp.obs[[args.batch_key] + keys].to_csv(args.outdir / 'leiden_assignments.tsv.gz', sep='\t')
    sweep = pd.DataFrame(rows)
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.5))
    axes[0].plot(sweep.resolution, sweep.clusters, "o-", color=SINGLE_COLOR)
    axes[0].set(xlabel="Leiden resolution", ylabel="Number of clusters")
    axes[1].plot(sweep.resolution, sweep.modularity, "o-", color=SINGLE_COLOR)
    axes[1].set(xlabel="Leiden resolution", ylabel="Modularity")
    fig.tight_layout()
    save_figure(fig, args.outdir, "leiden_resolution_sweep", sweep, save=save_plots)
    plt.close(fig)
    cols = min(4, len(keys))
    grid_rows = int(np.ceil(len(keys) / cols))
    fig, axes = plt.subplots(grid_rows, cols, figsize=(4.5 * cols, 4.5 * grid_rows), squeeze=False)
    for ax, key, resolution in zip(axes.ravel(), keys, args.leiden_resolutions):
        sc.pl.umap(temp, color=key, ax=ax, show=False, size=4, legend_loc="none",
                   title=f"Leiden resolution {resolution:g}")
    for ax in axes.ravel()[len(keys):]:
        ax.axis("off")
    fig.suptitle(f"{args.stage}: n={temp.n_obs:,} cells; Leiden resolution sweep")
    fig.tight_layout()
    sweep_umap_data = build_embedding_data(temp, "umap", keys, seed=args.seed)
    save_figure(fig, args.outdir, "leiden_sweep_umap", sweep_umap_data, save=save_plots)
    plt.close(fig)
    diagnostic_index = int(np.argmin(np.abs(np.asarray(args.leiden_resolutions) - args.leiden_diagnostic_resolution)))
    diagnostic_key = keys[diagnostic_index]
    composition = pd.crosstab(temp.obs[diagnostic_key], temp.obs[args.batch_key].astype(str), normalize='index')
    measurement_sets = list(composition.columns)
    palette = panel_categorical_palette(measurement_sets)
    fig, ax = plt.subplots(figsize=(max(6, .5 * len(composition)), 6))
    composition.plot.bar(stacked=True, ax=ax, color=[palette[s] for s in measurement_sets])
    ax.set(xlabel=f"Leiden cluster ({diagnostic_key})", ylabel="Measurement-set fraction", ylim=(0, 1),
           title=f"{args.stage}: measurement-set composition by Leiden cluster")
    if len(measurement_sets) <= 20:
        ax.legend(title=args.batch_key, bbox_to_anchor=(1.01, 1), loc="upper left")
    else:
        legend = ax.get_legend()
        if legend is not None:
            legend.remove()
    fig.tight_layout()
    composition_data = composition.reset_index()
    save_figure(fig, args.outdir, "leiden_measurement_set_composition", composition_data, save=save_plots)
    plt.close(fig)
    result.update(status='completed', effective_diagnostic_resolution=args.leiden_resolutions[diagnostic_index],
                  diagnostic_key=diagnostic_key, diagnostic_clusters=int(temp.obs[diagnostic_key].nunique()))
    return result


def embedding_color_keys(args, obs):
    """Ordered, de-duplicated obs columns to colour PCA/UMAP panels by."""
    optional_keys = ('pct_counts_ribo', 'doublet_score', 'rep', 'well', 'diff_day', 'guide_category',
                      'S_score', 'G2M_score', 'is_clonal', 'clone_size')
    return list(dict.fromkeys([args.batch_key, 'total_counts', 'n_genes_by_counts', 'pct_counts_mt', 'n_guides_assigned'] +
                 [k for k in optional_keys if k in obs] +
                 sorted(k for k in obs if k.startswith('cov_'))))


def embedding_plots(raw, obs, args):
    save_plots = getattr(args, "save_plots", True)
    # Construct an independent temporary object, not a view of delivered counts.
    temp = ad.AnnData(X=sp.csr_matrix(raw.X, dtype=np.float32).copy(), obs=obs.copy(), var=raw.var.copy())
    temp = temp[vector(temp.X.sum(1)) > 0, vector((temp.X > 0).sum(0)) > 0].copy()
    result = dict(cells=temp.n_obs, genes=temp.n_vars, requested_pcs=args.n_pcs,
                  requested_neighbors=args.n_neighbors, seed=args.seed,
                  normalization='normalize_total(target_sum=None); log1p', batch_correction=False)
    if min(temp.shape) < 3:
        result.update(status='skipped', reason='Fewer than three nonzero cells or genes')
        return result
    result['normalization_target_sum'] = float(np.median(vector(temp.X.sum(1))))
    original_totals = vector(temp.X.sum(1))
    sc.pp.normalize_total(temp, target_sum=None)
    sc.pp.log1p(temp)
    result['cell_cycle'] = score_cell_cycle(temp, args)
    normalized_totals = vector(temp.X.sum(1))
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.5))
    axes[0].hist(original_totals, bins=60, color=SINGLE_COLOR)
    axes[0].set(title=f"Raw RNA counts, n={temp.n_obs:,}", xlabel="UMIs per cell", ylabel="Cells")
    axes[1].hist(normalized_totals, bins=60, color=SINGLE_COLOR)
    axes[1].set(title="Median-depth normalization, log1p", xlabel="Sum of log-normalized expression", ylabel="Cells")
    fig.tight_layout()
    normalization_data = pd.DataFrame(
        {"raw_total_counts": original_totals, "normalized_total_counts": normalized_totals}
    )
    save_figure(fig, args.outdir, "normalization_check", normalization_data, save=save_plots)
    plt.close(fig)
    if args.hvg_batch_key and args.hvg_batch_key not in temp.obs:
        raise ValueError(f'HVG batch key is unavailable: {args.hvg_batch_key}')
    if temp.n_vars > args.n_top_genes:
        sc.pp.highly_variable_genes(temp, flavor='seurat', n_top_genes=args.n_top_genes,
                                   batch_key=args.hvg_batch_key or None)
        temp.var.to_csv(args.outdir / 'hvg_selection.tsv', sep='\t')
        hvg = temp.var["highly_variable"].to_numpy()
        fig, ax = plt.subplots(figsize=(4.5, 4.5))
        ax.scatter(temp.var["means"][~hvg], temp.var["dispersions_norm"][~hvg], s=4,
                   color="lightgray", label="Other genes", rasterized=True)
        ax.scatter(temp.var["means"][hvg], temp.var["dispersions_norm"][hvg], s=4,
                   color=SINGLE_COLOR, label="Highly variable", rasterized=True)
        ax.set(xlabel="Mean expression, log1p", ylabel="Normalized dispersion",
               title=f"{int(hvg.sum())} highly variable genes of {temp.n_vars}")
        ax.legend(frameon=False, markerscale=3)
        fig.tight_layout()
        hvg_data = (
            temp.var[["means", "dispersions", "dispersions_norm", "highly_variable"]]
            .rename_axis("gene_id")
            .reset_index()
        )
        save_figure(fig, args.outdir, "highly_variable_genes", hvg_data, save=save_plots)
        plt.close(fig)
        temp = temp[:, temp.var.highly_variable].copy()
        result['feature_selection'] = 'seurat HVG'
    else:
        result['feature_selection'] = 'all expressed genes (panel smaller than HVG limit)'
    # Constant genes cannot contribute to PCA and can cause numerical failures.
    means = vector(temp.X.mean(0))
    variance = vector(temp.X.multiply(temp.X).mean(0)) - means ** 2
    temp = temp[:, variance > 1e-8].copy()
    pcs = min(args.n_pcs, temp.n_obs - 1, temp.n_vars - 1)
    if pcs < 2:
        result.update(status='skipped', reason='Fewer than two usable PCA dimensions')
        return result
    # Scaling densifies HVGs, so fail clearly instead of silently subsampling cells.
    required_gb = temp.n_obs * temp.n_vars * 4 / 1e9
    if required_gb > args.max_dense_gb:
        raise ValueError(f'Scaled HVG array requires {required_gb:.2f} GB; increase QC_EMBEDDING_max_dense_gb and task memory')
    sc.pp.scale(temp, max_value=10)
    sc.pp.pca(temp, n_comps=pcs, svd_solver='arpack', random_state=args.seed)
    faceted_measurement_pca(temp, args)
    vr = temp.uns['pca']['variance_ratio']
    pc = np.arange(1, len(vr) + 1)
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.5))
    axes[0].plot(pc, vr, "o", color=SINGLE_COLOR)
    axes[0].set_yscale("log")
    axes[0].set(xlabel="Principal component", ylabel="Variance ratio", title=f"n={temp.n_obs:,} cells")
    axes[1].plot(pc, np.cumsum(vr), "o-", color=SINGLE_COLOR)
    axes[1].set(xlabel="Principal component", ylabel="Cumulative variance ratio")
    fig.tight_layout()
    pca_variance_data = pd.DataFrame(
        {"pc": pc, "variance_ratio": vr, "cumulative_variance_ratio": np.cumsum(vr)}
    )
    save_figure(fig, args.outdir, "pca_variance_ratio", pca_variance_data, save=save_plots)
    plt.close(fig)
    neighbors = min(args.n_neighbors, temp.n_obs-1)
    sc.pp.neighbors(temp, n_neighbors=neighbors, n_pcs=pcs, random_state=args.seed)
    sc.tl.umap(temp, random_state=args.seed)
    result['leiden'] = run_leiden_sweep(temp, args)
    colors = embedding_color_keys(args, temp.obs)
    cols = 3
    panel_rows = int(np.ceil(len(colors) / cols))
    for basis in ('pca', 'umap'):
        fig, axes = plt.subplots(panel_rows, cols, figsize=(4.5 * cols, 4.5 * panel_rows), squeeze=False)
        for ax, key in zip(axes.ravel(), colors):
            series = temp.obs[key]
            if _is_categorical_key(series):
                temp.obs[key] = series.astype(str).astype('category')
            palette, legend_loc, note = resolve_embedding_palette(key, temp.obs[key])
            two_category = palette is not None and set(palette.values()) == set(TWO_CATEGORY_COLORS)
            if two_category:
                # sc.pl.embedding has no per-category marker styling, so the
                # light/dark two-category palette is drawn by hand instead
                # (light drawn first, with a visible edge, so it is not hidden).
                xy = temp.obsm[f"X_{basis}"][:, :2]
                values = temp.obs[key].astype(str).to_numpy()
                draw_categorical_embedding_panel(ax, xy, values, palette, size=5, basis=basis)
                ax.set_title(key)
            else:
                embedding_kwargs = dict(basis=basis, color=key, ax=ax, show=False, size=5, legend_loc=legend_loc)
                if not _is_categorical_key(temp.obs[key]):
                    embedding_kwargs["cmap"] = CMAP_POSITIVE
                elif palette is not None:
                    embedding_kwargs["palette"] = palette
                sc.pl.embedding(temp, **embedding_kwargs)
            if note:
                ax.text(0.02, 0.98, note, transform=ax.transAxes, ha="left", va="top", fontsize=MIN_FONTSIZE)
        for ax in axes.ravel()[len(colors):]:
            ax.axis('off')
        fig.suptitle(f"{args.stage}: n={temp.n_obs:,} cells; {pcs} PCs; {neighbors} neighbors; no batch correction")
        fig.tight_layout()
        panel_data = build_embedding_data(temp, basis, colors, seed=args.seed)
        save_figure(fig, args.outdir, f"{basis}_qc_panel", panel_data, save=save_plots)
        plt.close(fig)
    result.update(status='completed', effective_pcs=pcs, effective_neighbors=neighbors, pca_features=temp.n_vars,
                  omitted_covariates=[k for k in ('pct_counts_ribo', 'S_score', 'G2M_score') if k not in temp.obs])
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input_mudata')
    p.add_argument('--output', default='postconcat_filtered.h5mu')
    p.add_argument('--outdir', type=Path, default=Path('embedding_qc'))
    p.add_argument('--stage', default='before_clone')
    p.add_argument('--pct-mito', type=float, default=25)
    p.add_argument('--min-cells-fraction', type=float, default=0.05)
    p.add_argument('--target-gene-rescue', action=argparse.BooleanOptionalAction, default=False)
    p.add_argument('--target-gene-min-assigned-cells', type=int, default=20)
    p.add_argument('--target-gene-min-detected-fraction', type=float, default=0.001)
    p.add_argument('--n-pcs', type=int, default=50)
    p.add_argument('--n-neighbors', type=int, default=15)
    p.add_argument('--n-top-genes', type=int, default=6000)
    p.add_argument('--hvg-batch-key', default='')
    p.add_argument('--batch-key', default='batch')
    p.add_argument('--seed', type=int, default=0)
    p.add_argument('--max-dense-gb', type=float, default=16)
    p.add_argument('--reference', choices=('human', 'mouse'), default='human')
    p.add_argument('--tapseq-mode', action=argparse.BooleanOptionalAction, default=False)
    p.add_argument('--cell-cycle', choices=('auto', 'on', 'off'), default='auto')
    p.add_argument('--cell-cycle-genes', type=Path, required=True)
    p.add_argument('--min-cell-cycle-genes', type=int, default=10)
    p.add_argument('--enable-leiden', action=argparse.BooleanOptionalAction, default=True)
    p.add_argument('--leiden-resolutions', default='0.0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0,1.1,1.2')
    p.add_argument('--leiden-diagnostic-resolution', type=float, default=0.5)
    p.add_argument('--leiden-n-iterations', type=int, default=2)
    p.add_argument(
        "--no-save-plots", dest="save_plots", action="store_false", default=True,
        help="Skip writing QC plot png/pdf/data files (plots are saved by default)",
    )
    args = p.parse_args()
    set_style()
    try:
        args.leiden_resolutions = [float(value) for value in args.leiden_resolutions.split(',') if value.strip()]
    except ValueError as error:
        p.error(f'Invalid Leiden resolution list: {error}')
    if (not 0 <= args.pct_mito <= 100 or not 0 <= args.min_cells_fraction < 1
            or not 0 <= args.target_gene_min_detected_fraction < 1):
        p.error('MT must be in [0,100], gene fraction in [0,1)')
    if args.target_gene_min_assigned_cells < 1:
        p.error('Target gene minimum assigned cells must be positive')
    if min(args.n_pcs, args.n_neighbors, args.n_top_genes) < 2 or args.max_dense_gb <= 0:
        p.error('PCA/neighbors/HVG limits must be >=2 and memory limit positive')
    if args.min_cell_cycle_genes < 1 or args.leiden_n_iterations < 1 or not args.leiden_resolutions:
        p.error('Cell-cycle minimum and Leiden iterations/resolution list must be positive/nonempty')
    if min(args.leiden_resolutions) < 0 or args.leiden_diagnostic_resolution < 0:
        p.error('Leiden resolutions must be nonnegative')
    args.outdir.mkdir(parents=True, exist_ok=True)
    mdata = md.read_h5mu(args.input_mudata)
    for mod in mdata.mod.values():
        if not mod.obs_names.equals(mdata.obs_names):
            raise ValueError('Modalities must share the same ordered cell intersection')
    obs = qc_observations(mdata, args.batch_key)
    keep = np.isfinite(obs.pct_counts_mt) & (obs.pct_counts_mt <= args.pct_mito)
    measurement_panels(obs, obs.loc[keep], args.batch_key, args.pct_mito, args.outdir)
    filtered = mdata[keep.to_numpy()].copy()
    if filtered.n_obs == 0:
        raise ValueError('No cells remain after mitochondrial QC')
    summary = embedding_plots(filtered.mod['gene'], obs.loc[keep], args)
    gene = filtered.mod['gene']
    gene_keep, required, decisions, target_details = gene_filter_decisions(
        filtered, gene, args.min_cells_fraction, args.target_gene_rescue,
        args.target_gene_min_assigned_cells, args.target_gene_min_detected_fraction,
    )
    decisions.to_csv(args.outdir / 'gene_filter_decisions.tsv.gz', sep='\t', index=False)
    rescued = decisions['passes_target_aware_rescue'] & ~decisions['passes_global_prevalence']
    summary.update(stage=args.stage, input_cells=mdata.n_obs, retained_cells=filtered.n_obs,
                   mito_cutoff=args.pct_mito, genes_before=gene.n_vars, minimum_gene_cells=required,
                   genes_after=int(gene_keep.sum()), normalized_matrix_saved=False,
                   target_gene_rescue_enabled=args.target_gene_rescue,
                   target_gene_min_assigned_cells=args.target_gene_min_assigned_cells,
                   target_gene_min_detected_fraction=args.target_gene_min_detected_fraction,
                   target_aware_genes_rescued=int(rescued.sum()), **target_details)
    retained_gene = gene[:, gene_keep].copy()
    retained_decisions = decisions.loc[gene_keep].reset_index(drop=True)
    for column in ('detected_cells', 'detected_fraction', 'canonical_intended_target',
                   'assigned_target_positive_cells', 'keep_reason'):
        retained_gene.var[column] = retained_decisions[column].to_numpy()
    filtered.mod['gene'] = retained_gene
    if filtered.mod['gene'].n_vars == 0:
        raise ValueError('No genes remain after fractional gene-support QC')
    from concat_preprocessed_rna import recompute_gene_metrics
    recompute_gene_metrics(filtered.mod['gene'])
    labels = [f'{args.stage}: {mdata.n_obs:,} qualified raw-count cells',
            f'MT ≤ {args.pct_mito:g}% → {filtered.n_obs:,} cells',
            f'Temporary median-depth normalization → log1p → PCA → UMAP\n{summary["status"]}; no normalized matrix saved',
            (f'Raw counts: global support ≥ {required:,} cells'
             + (f' OR canonical target support ≥ {args.target_gene_min_assigned_cells:,} assigned cells'
                f' and RNA detection ≥ {100 * args.target_gene_min_detected_fraction:g}%'
                f' ({int(rescued.sum()):,} rescued genes)' if args.target_gene_rescue else '')
             + f'\n{gene.n_vars:,} → {filtered.mod["gene"].n_vars:,} genes')]
    plot_postconcat_qc_flow(labels, args.outdir / 'postconcat_qc_flow.png')
    filtered.update()
    filtered.write_h5mu(args.output)
    (args.outdir / 'embedding_qc_metrics.json').write_text(json.dumps(summary, indent=2)+'\n')


if __name__ == '__main__':
    main()
