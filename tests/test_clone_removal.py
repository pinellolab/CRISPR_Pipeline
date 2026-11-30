import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp


SCRIPT = Path(__file__).parents[1] / "bin" / "remove_clonal_cells.py"
SPEC = importlib.util.spec_from_file_location("remove_clonal_cells", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)




def test_plots_meet_min_fontsize_and_write_siblings(tmp_path, monkeypatch):
    """_plots renders with every text element >=14pt and routes through
    save_figure, writing clone_filter_summary.{png,pdf,_data.tsv}."""
    import matplotlib.pyplot as plt
    from plot_style import TWO_CATEGORY_COLORS, assert_min_fontsize

    captured = []

    def spy_close(*args, **kwargs):
        if args and hasattr(args[0], "savefig"):
            captured.append(args[0])

    monkeypatch.setattr(plt, "close", spy_close)

    assignments = pd.DataFrame(
        {
            "cell_barcode": [f"cell{i}" for i in range(7)],
            "status": [
                "non_clonal",
                "clonal_retained",
                "clonal_retained",
                "clonal_removed",
                "ambiguous_retained",
                "ambiguous_removed",
                "non_clonal",
            ],
        }
    )
    clone_summary = pd.DataFrame(
        {
            "clone_id": ["clone_0", "clone_1"],
            "clone_size": [3, 2],
            "retained_cells": [2, 1],
        }
    )

    MODULE._plots(assignments, clone_summary, tmp_path, "supported", save=False)

    assert len(captured) == 1
    fig = captured[0]
    assert_min_fontsize(fig, 14)

    bar_ax = fig.axes[1]
    bar_colors = {patch.get_facecolor()[:3] for patch in bar_ax.patches}
    from matplotlib.colors import to_rgb

    expected = {to_rgb(color) for color in TWO_CATEGORY_COLORS}
    assert bar_colors <= expected
    assert len(bar_colors) == 2


def test_plots_writes_png_pdf_and_data_tsv(tmp_path):
    assignments = pd.DataFrame(
        {
            "cell_barcode": [f"cell{i}" for i in range(4)],
            "status": ["non_clonal", "clonal_retained", "clonal_removed", "non_clonal"],
        }
    )
    clone_summary = pd.DataFrame(
        {"clone_id": ["clone_0"], "clone_size": [2], "retained_cells": [1]}
    )

    MODULE._plots(assignments, clone_summary, tmp_path, "supported", save=True)

    stem = "clone_filter_summary"
    for suffix in (".png", ".pdf", "_data.tsv"):
        assert (tmp_path / f"{stem}{suffix}").is_file()


def test_published_grouping_and_filter_actions():
    rows = [
        list(range(0, 10)),
        list(range(0, 10)),
        list(range(10, 20)),
        list(range(0, 20)),
    ]
    row_index = np.repeat(np.arange(4), [len(row) for row in rows])
    col_index = np.concatenate(rows)
    assignment = sp.csr_matrix(
        (np.ones(len(col_index)), (row_index, col_index)), shape=(4, 1000)
    )
    grouped = MODULE.group_clones(assignment, alpha=0.05)

    assert grouped["members"] == [[0, 1], [2]]
    assert grouped["ambiguous"].tolist() == [False, False, False, True]

    keep, clonal, sizes, representative = MODULE.decide_cells(
        grouped,
        action="drop_clonal",
        min_clone_size=2,
        gene_totals=np.array([100, 200, 150, 300]),
    )
    assert keep.tolist() == [False, False, True, False]
    assert clonal.tolist() == [True, True, False, False]
    assert sizes.tolist() == [2, 2, 1, 1]
    assert representative.tolist() == [False, True, True, False]

    keep_one, *_ = MODULE.decide_cells(
        grouped,
        action="keep_representative",
        min_clone_size=2,
        gene_totals=np.array([100, 200, 150, 300]),
    )
    assert keep_one.tolist() == [False, True, True, False]
