import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

ad = pytest.importorskip("anndata")
md = pytest.importorskip("mudata", exc_type=ImportError)


SCRIPT = Path(__file__).parents[1] / "bin" / "remove_clonal_cells.py"
SPEC = importlib.util.spec_from_file_location("remove_clonal_cells", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


N_GUIDES = 300


def make_clone_mudata(extra_guide_sets=()):
    """7 cells: two planted clones of 3 identical-guide-set cells, plus 1 ambiguous cell.

    `extra_guide_sets` appends additional cells with the given (disjoint) guide sets,
    e.g. a singleton non-clonal, non-ambiguous cell that survives drop_clonal.
    """
    clone_a_guides = list(range(30))
    clone_b_guides = list(range(100, 130))
    ambiguous_guides = clone_a_guides + clone_b_guides
    rows = [
        clone_a_guides,
        clone_a_guides,
        clone_a_guides,
        clone_b_guides,
        clone_b_guides,
        clone_b_guides,
        ambiguous_guides,
        *extra_guide_sets,
    ]
    row_index = np.repeat(np.arange(len(rows)), [len(row) for row in rows])
    col_index = np.concatenate(rows)
    assignment = sp.csr_matrix(
        (np.ones(len(col_index)), (row_index, col_index)), shape=(len(rows), N_GUIDES)
    )
    cells = pd.Index([f"cell{i}" for i in range(len(rows))])
    obs = pd.DataFrame(index=cells)
    gene = ad.AnnData(sp.csr_matrix(np.ones((len(rows), 5))), obs=obs.copy())
    guide = ad.AnnData(sp.csr_matrix(np.ones((len(rows), N_GUIDES))), obs=obs.copy())
    guide.layers["guide_assignment"] = assignment
    return md.MuData({"gene": gene, "guide": guide})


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


def test_mark_only_keeps_all_cells_and_labels_status(tmp_path, monkeypatch):
    mdata = make_clone_mudata()
    input_path = tmp_path / "input.h5mu"
    mdata.write_h5mu(input_path)
    output_path = tmp_path / "output.h5mu"
    outdir = tmp_path / "clone_qc"
    monkeypatch.setattr(
        "sys.argv",
        [
            "remove_clonal_cells.py",
            str(input_path),
            str(output_path),
            "--outdir",
            str(outdir),
            "--action",
            "mark_only",
            "--min-clone-size",
            "2",
        ],
    )
    MODULE.main()

    result = md.read_h5mu(output_path)
    assert result.n_obs == mdata.n_obs

    for frame in (result.obs, result.mod["gene"].obs, result.mod["guide"].obs):
        assert frame["is_clonal"].sum() == 6
        assert frame["clone_status"].dtype.name == "category"
        statuses = set(frame["clone_status"].astype(str))
        assert statuses == {"clonal_retained", "ambiguous_retained"}


def test_drop_clonal_annotation_matches_audit_tsv(tmp_path, monkeypatch):
    # A disjoint singleton guide set is non-clonal and non-ambiguous, so it survives
    # drop_clonal; without it every cell in the base fixture is removed and the
    # comparisons below would run on empty collections and pass vacuously.
    mdata = make_clone_mudata(extra_guide_sets=[list(range(200, 210))])
    input_path = tmp_path / "input.h5mu"
    mdata.write_h5mu(input_path)
    output_path = tmp_path / "output.h5mu"
    outdir = tmp_path / "clone_qc"
    monkeypatch.setattr(
        "sys.argv",
        [
            "remove_clonal_cells.py",
            str(input_path),
            str(output_path),
            "--outdir",
            str(outdir),
            "--action",
            "drop_clonal",
            "--min-clone-size",
            "2",
        ],
    )
    MODULE.main()

    audit = pd.read_csv(outdir / "clone_cell_assignments.tsv", sep="\t").set_index(
        "cell_barcode"
    )
    result = md.read_h5mu(output_path)
    retained_audit = audit.loc[audit["retained"]]

    assert len(retained_audit) > 0
    assert retained_audit["status"].tolist() == ["non_clonal"]
    assert set(result.obs_names.astype(str)) == set(retained_audit.index)
    for frame in (result.obs, result.mod["gene"].obs, result.mod["guide"].obs):
        aligned = retained_audit.reindex(frame.index.astype(str))
        assert len(aligned) > 0
        assert frame["clone_status"].astype(str).tolist() == aligned["status"].tolist()
        assert frame["is_clonal"].tolist() == (aligned["clone_size"] >= 2).tolist()
        assert frame["clone_size"].tolist() == aligned["clone_size"].tolist()
