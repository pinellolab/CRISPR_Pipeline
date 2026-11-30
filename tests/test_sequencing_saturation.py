import importlib.util
import struct
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from plot_style import assert_min_fontsize


SCRIPT = Path(__file__).parents[1] / "bin" / "sequencing_saturation.py"
SPEC = importlib.util.spec_from_file_location("sequencing_saturation", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def _write_bus(path, records, barcode_length=4, umi_length=4):
    text = b"synthetic BUS"
    with open(path, "wb") as handle:
        handle.write(b"BUS\x00")
        handle.write(struct.pack("<IIII", 1, barcode_length, umi_length, len(text)))
        handle.write(text)
        for record in records:
            handle.write(struct.pack("<QQiIII", *record, 0, 0))


def test_tenx_style_saturation_endpoint(tmp_path):
    mapping = tmp_path / "B1_ks_transcripts_out"
    mapping.mkdir()
    (mapping / "transcripts.txt").write_text("tx0\ntx1\n")
    (mapping / "matrix.ec").write_text("0\t0\n1\t1\n")
    t2g = tmp_path / "t2g.txt"
    t2g.write_text("tx0\tgene0\ntx1\tgene1\n")
    b0 = MODULE.encode_dna("AAAA")
    b1 = MODULE.encode_dna("AAAC")
    _write_bus(
        mapping / "output.unfiltered.bus",
        [
            (b0, 1, 0, 3),
            (b0, 2, 1, 1),
            (b1, 1, 0, 2),
        ],
    )

    ec_map, n_genes = MODULE.ec_gene_map(mapping, t2g)
    assert n_genes == 2
    result = MODULE.analyze_bus(
        mapping / "output.unfiltered.bus",
        {b0, b1},
        ec_map,
        np.array([0.5, 1.0]),
        chunk_records=2,
    )
    assert result["cells"] == 2
    assert result["usable_reads"] == 6
    assert result["expected_umis"][-1] == 3
    assert result["saturation"][-1] == 0.5
    assert result["median_umis"][-1] == 1.5
    assert result["median_genes"][-1] == 1.5


def test_filtered_barcode_suffix_recovery(tmp_path):
    filtered = ad.AnnData(
        X=np.ones((2, 1)),
        obs=pd.DataFrame({"batch": ["B1", "B1"]}, index=["AAAA_B1", "AAAC_B1"]),
    )
    covariates = pd.DataFrame({"batch": ["B1"], "barcode_key": ["B1"]})
    assert MODULE.selected_barcodes(filtered, "B1", covariates) == {
        MODULE.encode_dna("AAAA"),
        MODULE.encode_dna("AAAC"),
    }


def test_plot_curves_meets_min_fontsize_and_saves_siblings(tmp_path, monkeypatch):
    """plot_curves renders with every text element >=14pt, and now writes
    sequencing_saturation_curve.{png,pdf,_data.tsv} via save_figure (not a
    bare .png), with lightgray per-set lines and a heavier gray combined
    line.
    """
    table = pd.DataFrame(
        {
            "batch": ["B1", "B1", "B2", "B2", "all", "all"],
            "mean_reads_per_cell": [100.0, 200.0, 150.0, 300.0, 125.0, 250.0],
            "sequencing_saturation": [0.1, 0.2, 0.15, 0.25, 0.12, 0.22],
            "median_umis_per_cell": [80.0, 150.0, 100.0, 220.0, 90.0, 185.0],
            "median_genes_per_cell": [40.0, 70.0, 50.0, 90.0, 45.0, 80.0],
        }
    )
    captured = []

    def spy_close(*args, **kwargs):
        if args and hasattr(args[0], "savefig"):
            captured.append(args[0])

    monkeypatch.setattr(plt, "close", spy_close)

    MODULE.plot_curves(table, tmp_path, save=False)

    assert len(captured) == 1
    fig = captured[0]
    assert_min_fontsize(fig, 14)

    line_colors = {
        line.get_color() for ax in fig.axes for line in ax.get_lines()
    }
    assert "lightgray" in line_colors
    from plot_style import SINGLE_COLOR

    assert SINGLE_COLOR in line_colors


def test_plot_curves_writes_png_pdf_and_data_tsv(tmp_path):
    table = pd.DataFrame(
        {
            "batch": ["B1", "all"],
            "mean_reads_per_cell": [100.0, 100.0],
            "sequencing_saturation": [0.1, 0.1],
            "median_umis_per_cell": [80.0, 80.0],
            "median_genes_per_cell": [40.0, 40.0],
        }
    )

    MODULE.plot_curves(table, tmp_path, save=True)

    stem = "sequencing_saturation_curve"
    for suffix in (".png", ".pdf", "_data.tsv"):
        assert (tmp_path / f"{stem}{suffix}").is_file()


