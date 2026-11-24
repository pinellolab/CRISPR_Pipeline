"""Shared matplotlib style, save and panel helpers for the pipeline's plots.

Provides a consistent rcParams style, a save-figure-plus-data helper, a
helper that writes labels above plotted elements with enough headroom, a
box plot and a violin plot with jittered points keyed by an arbitrary group
column, a categorical color palette, and QQ plot points with a Beta
confidence band. All hex color codes used across the plotting scripts live
in this module.
"""

from __future__ import annotations

import gzip
import io
from collections.abc import Sequence
from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd
from matplotlib import colormaps
from matplotlib.colors import to_hex
from scipy.stats import beta as beta_dist
from scipy.stats import gaussian_kde

# Day palette, used wherever a plot is split or colored by differentiation day.
DAY_COLORS = {"d0": "#A6A6A6", "d1": "#CFC23A", "d2": "#D9782D", "d3": "#9E2B3E"}

# Two-category palette (e.g. control vs test, not significant vs significant).
TWO_CATEGORY_COLORS = ("#CCCCCC", "#404040")

# Single-colored plots.
SINGLE_COLOR = "gray"

# Continuous colormaps: same-sign data, and diverging data centered at 0.
CMAP_POSITIVE = "Blues"
CMAP_DIVERGING = "bwr"

# Points per inch, used to convert label heights into axes fractions.
POINTS_PER_INCH = 72.0

# Violin helpers: grid resolution for the kernel density estimate, and the
# half width (in x axis units) of a full violin.
VIOLIN_GRID_POINTS = 200
VIOLIN_HALF_WIDTH = 0.4


def set_style() -> None:
    """Apply the project's matplotlib rcParams for consistent figure styling."""
    mpl.rcParams["axes.spines.top"] = False
    mpl.rcParams["axes.spines.right"] = False
    mpl.rcParams["font.size"] = 10
    mpl.rcParams["axes.labelsize"] = 10
    mpl.rcParams["axes.titlesize"] = 10
    mpl.rcParams["xtick.labelsize"] = 10
    mpl.rcParams["ytick.labelsize"] = 10
    mpl.rcParams["legend.fontsize"] = 10
    mpl.rcParams["figure.dpi"] = 100
    mpl.rcParams["savefig.dpi"] = 300
    mpl.rcParams["savefig.bbox"] = "tight"


def add_top_labels(
    ax, positions, labels, data_top, fontsize=8, pad_points=2.0, safety=1.3
):
    """Write one label above each position and raise the y limit to fit them.

    Each label is anchored at (position, data_top) and offset upward by
    pad_points, so it starts just above the highest plotted value. The upper
    y limit is then raised so the tallest label fits inside the axes, with a
    safety factor for later layout changes (tight_layout can shrink the
    axes). Works on linear y axes; the lower limit is kept as is.

    Returns the list of text artists.
    """
    labels = list(labels)
    if not labels:
        return []
    n_lines = max(label.count("\n") + 1 for label in labels)
    label_points = n_lines * fontsize * 1.25 + 2 * pad_points
    fig = ax.figure
    axes_height_points = (
        ax.get_position().height * fig.get_figheight() * POINTS_PER_INCH
    )
    fraction = min(safety * label_points / axes_height_points, 0.7)
    y_low = ax.get_ylim()[0]
    y_top = y_low + (data_top - y_low) / (1.0 - fraction)
    ax.set_ylim(y_low, y_top)
    texts = []
    for pos, label in zip(positions, labels):
        texts.append(
            ax.annotate(
                label,
                (pos, data_top),
                xytext=(0, pad_points),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=fontsize,
            )
        )
    return texts


def save_figure(
    fig,
    outdir: Path,
    stem: str,
    data: pd.DataFrame,
    save: bool = True,
    data_max_mb: float = 20.0,
) -> Path | None:
    """Save a figure as png and pdf, plus its plotted values as a tsv.

    Writes `<stem>.png`, `<stem>.pdf` and `<stem>_data.tsv` into outdir,
    creating the directory if needed. The png is opaque white (the dashboard
    embeds pngs on colored cards); the pdf stays transparent. If the
    uncompressed tsv would be larger than data_max_mb, the data are written
    gzipped as `<stem>_data.tsv.gz` instead. dpi and bbox are set explicitly
    on each savefig call, so output is correct even if the caller never ran
    set_style(). Does nothing when save is False: returns immediately,
    before validating data, so a disabled save never raises. Does not close
    fig, so the caller can keep working with it interactively.

    Returns the path of the data file written, or None when save is False.

    Raises
    ------
    ValueError
        If save is True and data is not a pandas DataFrame, or is empty.
    """
    if not save:
        return None

    if not isinstance(data, pd.DataFrame) or data.empty:
        raise ValueError("data must be a non-empty pandas DataFrame")

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    fig.savefig(
        outdir / f"{stem}.png",
        facecolor="white",
        transparent=False,
        dpi=300,
        bbox_inches="tight",
    )
    fig.savefig(
        outdir / f"{stem}.pdf",
        transparent=True,
        dpi=300,
        bbox_inches="tight",
    )

    buffer = io.StringIO()
    data.to_csv(buffer, sep="\t", index=False)
    text = buffer.getvalue()
    if len(text.encode()) > data_max_mb * 1024**2:
        data_path = outdir / f"{stem}_data.tsv.gz"
        with gzip.open(data_path, "wt") as fh:
            fh.write(text)
    else:
        data_path = outdir / f"{stem}_data.tsv"
        data_path.write_text(text)
    return data_path


def _density_profile(values: np.ndarray, n_grid: int = VIOLIN_GRID_POINTS):
    """Gaussian kernel density over [min, max] of values, scaled to a max of 1.

    Returns (grid, density). Constant or single valued inputs give a flat
    profile at that value so the caller still draws a sliver.
    """
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        raise ValueError("cannot draw a density of zero values")
    if values.size < 2 or np.ptp(values) == 0:
        return np.array([values[0], values[0]]), np.array([1.0, 1.0])
    grid = np.linspace(values.min(), values.max(), n_grid)
    density = gaussian_kde(values)(grid)
    return grid, density / density.max()


def _draw_violin(
    ax, values, pos, color, side="both", half_width=VIOLIN_HALF_WIDTH, alpha=0.5
):
    """Fill a violin (or its left half) at pos and draw a black median line.

    side is "both" for a full violin or "left" for the half violin of a
    raincloud plot (body only at x <= pos). Returns the median.
    """
    grid, density = _density_profile(values)
    width = half_width * density
    right = pos + width if side == "both" else np.full_like(width, pos)
    ax.fill_betweenx(
        grid, pos - width, right, color=color, alpha=alpha, linewidth=0, zorder=1
    )
    median = float(np.median(values))
    median_width = half_width * float(np.interp(median, grid, density))
    median_width = max(median_width, 0.1 * half_width)
    x_right = pos + median_width if side == "both" else pos
    ax.plot(
        [pos - median_width, x_right], [median, median], color="black", lw=1.5, zorder=4
    )
    return median


def box_jitter(
    ax,
    df: pd.DataFrame,
    value_col: str,
    group_col: str,
    order: Sequence[str],
    palette: dict,
    seed: int = 0,
    annotate: bool = True,
    jitter_width: float = 0.15,
    point_size: float = 12,
) -> pd.DataFrame:
    """Box plot of value_col per group, with jittered points and median, n labels.

    Draws one box per category in `order`, in that order. The box face uses
    the group color from `palette` (falling back to "gray") at low alpha
    (0.4) so it stays light; the median line is always black. Points are
    jittered horizontally with a fixed seed, so plots are reproducible.

    Above each non-empty box, a "median, n" label is drawn, e.g.
    "48.2\\nn=1491" (see add_top_labels). Categories in `order` with no
    matching rows are skipped (no box fill, no points, no label) but still
    get an x tick, so the group axis stays aligned across panels with
    different coverage. X tick labels are not rotated.

    Returns the tidy data actually plotted: a DataFrame with columns
    [group_col, value_col] restricted to `order` and non-null values.
    """
    rng = np.random.default_rng(seed)
    positions = np.arange(len(order))

    subsets = [df[df[group_col] == group] for group in order]
    box_values = [sub[value_col].dropna().to_numpy(dtype=float) for sub in subsets]

    bp = ax.boxplot(
        box_values,
        positions=positions,
        widths=0.5,
        showfliers=False,
        patch_artist=True,
        medianprops={"color": "black", "linewidth": 1.5},
    )
    for group, patch in zip(order, bp["boxes"]):
        patch.set_facecolor(palette.get(group, "gray"))
        patch.set_alpha(0.4)

    plotted_rows = []
    label_positions, labels = [], []
    for pos, group, sub in zip(positions, order, subsets):
        values = sub[value_col].dropna()
        if values.empty:
            continue
        jitter = rng.uniform(-jitter_width, jitter_width, size=len(values))
        color = palette.get(group, "gray")
        ax.scatter(
            pos + jitter,
            values.to_numpy(dtype=float),
            s=point_size,
            color=color,
            alpha=0.5,
            linewidth=0,
            zorder=3,
        )
        plotted_rows.append(
            pd.DataFrame({group_col: group, value_col: values.to_numpy(dtype=float)})
        )
        if annotate:
            label_positions.append(pos)
            labels.append(f"{np.median(values):.3g}\nn={values.size}")

    if annotate and labels:
        data_top = max(float(values.max()) for values in box_values if values.size)
        add_top_labels(ax, label_positions, labels, data_top, fontsize=8)

    ax.set_xticks(positions)
    ax.set_xticklabels(order)

    if plotted_rows:
        return pd.concat(plotted_rows, ignore_index=True)
    return pd.DataFrame(columns=[group_col, value_col])


def violin_jitter(
    ax,
    df: pd.DataFrame,
    value_col: str,
    group_col: str,
    order: Sequence[str],
    palette: dict,
    seed: int = 0,
    max_points: int = 3000,
    transform=None,
) -> pd.DataFrame:
    """Full violins of value_col per group, with jittered points and median, n labels.

    The violin and median use every row of the group; up to max_points
    randomly chosen rows per group (seeded) are drawn as rasterized jittered
    points so dense groups (tens of thousands of cells) stay visible without
    bloating vector output. transform (for example log10(x + 1)) is applied
    to what is drawn only, not to the returned data. Groups in `order` with
    no matching rows are skipped but still get an x tick.

    Returns the tidy data actually plotted (all rows, not subsampled): a
    DataFrame with columns [group_col, value_col] restricted to `order` and
    non-null values.
    """
    rng = np.random.default_rng(seed)
    plotted_rows = []
    label_positions, labels, data_tops = [], [], []

    for pos, group in enumerate(order):
        values = (
            df.loc[df[group_col] == group, value_col].dropna().to_numpy(dtype=float)
        )
        if values.size == 0:
            continue
        drawn = transform(values) if transform is not None else values
        color = palette.get(group, "gray")
        _draw_violin(ax, drawn, pos, color, side="both")

        shown = drawn
        if drawn.size > max_points:
            shown = rng.choice(drawn, size=max_points, replace=False)
        jitter = rng.uniform(-0.15, 0.15, size=shown.size)
        ax.scatter(
            pos + jitter,
            shown,
            s=1,
            color=color,
            alpha=0.4,
            linewidth=0,
            zorder=2,
            rasterized=True,
        )

        plotted_rows.append(pd.DataFrame({group_col: group, value_col: values}))
        label_positions.append(pos)
        labels.append(f"{np.median(values):.3g}\nn={values.size}")
        data_tops.append(float(drawn.max()))

    ax.set_xticks(np.arange(len(order)))
    ax.set_xticklabels(order)

    if labels:
        add_top_labels(ax, label_positions, labels, max(data_tops), fontsize=8)

    if plotted_rows:
        return pd.concat(plotted_rows, ignore_index=True)
    return pd.DataFrame(columns=[group_col, value_col])


def qq_points(p: np.ndarray) -> pd.DataFrame:
    """Expected uniform quantiles, sorted observed p values and a Beta 95% band.

    NaN and infinite values are dropped before sorting. For n finite values,
    the i-th order statistic of n uniform(0, 1) draws follows a
    Beta(i, n - i + 1) distribution; `lower`/`upper` are its 2.5th/97.5th
    percentiles, the standard pointwise confidence band for a uniform QQ
    plot.

    Returns a DataFrame with columns expected, observed, lower, upper.
    """
    p = np.asarray(p, dtype=float)
    p = np.sort(p[np.isfinite(p)])
    n = p.size
    if n == 0:
        return pd.DataFrame(columns=["expected", "observed", "lower", "upper"])
    k = np.arange(1, n + 1)
    expected = (k - 0.5) / n
    lower = beta_dist.ppf(0.025, k, n - k + 1)
    upper = beta_dist.ppf(0.975, k, n - k + 1)
    return pd.DataFrame(
        {"expected": expected, "observed": p, "lower": lower, "upper": upper}
    )


def categorical_palette(levels: Sequence[str]) -> dict:
    """A distinct hex color per level, assuming levels are unique.

    Up to 2 levels use TWO_CATEGORY_COLORS (light gray, dark gray). Up to 20
    use the tab20 colormap; up to 40 use tab20 followed by tab20b, matching
    the reference project's categorical coloring for many groups (e.g.
    measurement sets). Beyond 40, colors would start repeating, so this
    raises instead of cycling silently into duplicate colors.
    """
    levels = list(levels)
    n = len(levels)
    if n == 0:
        raise ValueError("levels must be non-empty")
    if n <= 2:
        colors = list(TWO_CATEGORY_COLORS[:n])
    elif n <= 20:
        colors = [to_hex(c) for c in colormaps["tab20"].colors[:n]]
    elif n <= 40:
        base = list(colormaps["tab20"].colors) + list(colormaps["tab20b"].colors)
        colors = [to_hex(c) for c in base[:n]]
    else:
        raise ValueError(f"categorical_palette supports at most 40 levels, got {n}")
    return dict(zip(levels, colors))
