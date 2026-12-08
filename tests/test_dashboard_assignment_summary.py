"""Check both rendered dashboards against the JSON summary (issue #96, PR #99)."""

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

ad = pytest.importorskip("anndata")
pytest.importorskip("mudata")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))

import create_dashboard_df as standard
import create_dashboard_df_HASHING as hashing
from qc_metrics_json import _guide_assignment_summary


@pytest.mark.parametrize("dashboard,storage", [
    (standard, sparse.csr_matrix),
    (hashing, sparse.csr_matrix),
    (hashing, np.asarray),
])
@pytest.mark.parametrize("empty", [False, True])
def test_dashboard_assignment_means(tmp_path, monkeypatch, dashboard, storage, empty):
    # Distinguish raw values from assignment totals and keep the zero row and column.
    monkeypatch.chdir(tmp_path)
    guide = ad.AnnData(X=np.full((3, 4), 9))
    assigned = np.array([[0, 1, 0, 1], [0, 0, 0, 0], [0, 1, 0, 0]])
    if empty:
        assigned.fill(0)
    guide.layers["guide_assignment"] = storage(assigned)
    cells = ad.AnnData(X=np.ones((3, 1)))
    cells.obs["hto_type_split"] = "singlet"
    data = SimpleNamespace(mod={"guide": guide, "gene": cells}, uns={}, n_obs=3, shape=(3, 5))
    monkeypatch.setattr(dashboard.mu, "read", lambda path: data)
    monkeypatch.setattr(dashboard.ad, "read_h5ad", lambda path: cells)
    monkeypatch.setattr(dashboard, "_measurement_set_filter_state", lambda *args: (3, {}))
    monkeypatch.setattr(dashboard, "_build_flow_html", lambda **kwargs: "")
    monkeypatch.setattr(dashboard, "_build_comprehensive_qc_report", lambda **kwargs: "")

    table = tmp_path / "overview.csv"
    table.write_text("label\nexample\n")
    paths = dict(guide_fq_tbl=table, mudata_path="data", gene_ann_path="gene",
                 filtered_ann_path="filtered", guide_ann_path="guide")
    if dashboard is hashing:
        paths.update(hashing_fq_tbl=table, hashing_ann_path="hashing",
                     hashing_demux_path="demux", hashing_unfiltered_demux_path="unfiltered")
    blocks = dashboard.create_dashboard_df(**paths)
    labels = [b.iloc[0] for b in blocks if isinstance(b, pd.DataFrame) and not b.empty]
    highlights = [row.value_display for row in labels
                  if row.modality == "Inference" and row.subject == "Visualization"]
    summary = _guide_assignment_summary(guide)
    expected = (0, 0) if empty else (1, 0.75)
    assert (summary["mean_guides_per_cell"], summary["mean_cells_per_guide"]) == expected
    assert highlights == [f"Mean guides per cell: {expected[0]}, Mean cells per guide: {expected[1]}"]
