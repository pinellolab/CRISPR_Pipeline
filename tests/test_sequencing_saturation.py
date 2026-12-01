import importlib.util
import struct
import sys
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


def test_mean_reads_vs_umis_exact_and_survival(tmp_path):
    """mean_umis_per_cell at fraction 1.0 is the exact molecule count per
    cell; at fraction 0.5 it is Sigma(1 - 0.5**r) per cell, averaged over
    cells, for molecules supported by 1, 2 and 5 reads."""
    mapping = tmp_path / "B1_ks_transcripts_out"
    mapping.mkdir()
    (mapping / "transcripts.txt").write_text("tx0\ntx1\ntx2\n")
    (mapping / "matrix.ec").write_text("0\t0\n1\t1\n2\t2\n")
    t2g = tmp_path / "t2g.txt"
    t2g.write_text("tx0\tgene0\ntx1\tgene1\ntx2\tgene2\n")
    b0 = MODULE.encode_dna("AAAA")
    b1 = MODULE.encode_dna("AAAC")
    _write_bus(
        mapping / "output.unfiltered.bus",
        [
            (b0, MODULE.encode_dna("CCCC"), 0, 1),
            (b0, MODULE.encode_dna("CCCG"), 1, 2),
            (b1, MODULE.encode_dna("CCCT"), 2, 5),
        ],
    )

    ec_map, n_genes = MODULE.ec_gene_map(mapping, t2g)
    assert n_genes == 3
    fractions = np.array([0.5, 1.0])
    result = MODULE.analyze_bus(
        mapping / "output.unfiltered.bus",
        {b0, b1},
        ec_map,
        fractions,
    )

    assert result["cells"] == 2
    # Cell b0 holds molecules with 1 and 2 reads (2 molecules); cell b1
    # holds a single molecule with 5 reads (1 molecule).
    assert np.isclose(result["mean_umis_per_cell"][-1], (2 + 1) / 2)
    # Each molecule maps to its own gene here, so the gene count per cell
    # matches the molecule count per cell exactly.
    assert np.isclose(result["mean_genes_per_cell"][-1], (2 + 1) / 2)
    cell_b0 = (1 - 0.5**1) + (1 - 0.5**2)
    cell_b1 = 1 - 0.5**5
    assert np.isclose(result["mean_umis_per_cell"][0], (cell_b0 + cell_b1) / 2)

    rows = MODULE.build_rows("B1", result, fractions)
    row_at_one = next(row for row in rows if row["downsample_fraction"] == 1.0)
    assert np.isclose(row_at_one["mean_umis_per_cell"], 1.5)
    assert np.isclose(row_at_one["mean_genes_per_cell"], 1.5)


def test_main_combined_mean_and_plot_outputs(tmp_path, monkeypatch):
    """The pooled "all" row's mean_umis_per_cell matches hand-computed
    pooled per-cell values, and the mean-reads-versus-UMIs plot plus its
    data tsv are written with the expected columns."""
    mapping_b1 = tmp_path / "B1_ks_transcripts_out"
    mapping_b1.mkdir()
    (mapping_b1 / "transcripts.txt").write_text("tx0\ntx1\ntx2\n")
    (mapping_b1 / "matrix.ec").write_text("0\t0\n1\t1\n2\t2\n")
    b0 = MODULE.encode_dna("AAAA")
    b1 = MODULE.encode_dna("AAAC")
    _write_bus(
        mapping_b1 / "output.unfiltered.bus",
        [
            (b0, MODULE.encode_dna("CCCC"), 0, 1),
            (b0, MODULE.encode_dna("CCCG"), 1, 2),
            (b1, MODULE.encode_dna("CCCT"), 2, 5),
        ],
    )

    mapping_b2 = tmp_path / "B2_ks_transcripts_out"
    mapping_b2.mkdir()
    (mapping_b2 / "transcripts.txt").write_text("tx0\n")
    (mapping_b2 / "matrix.ec").write_text("0\t0\n")
    b2 = MODULE.encode_dna("AAAG")
    _write_bus(
        mapping_b2 / "output.unfiltered.bus",
        [(b2, MODULE.encode_dna("GGGG"), 0, 3)],
    )

    t2g = tmp_path / "t2g.txt"
    t2g.write_text("tx0\tgene0\ntx1\tgene1\ntx2\tgene2\n")

    filtered_path = tmp_path / "filtered.h5ad"
    filtered = ad.AnnData(
        X=np.ones((3, 1)),
        obs=pd.DataFrame(
            {
                "batch": ["B1", "B1", "B2"],
                "corrected_barcode": ["AAAA", "AAAC", "AAAG"],
            },
            index=["cell1", "cell2", "cell3"],
        ),
    )
    filtered.write_h5ad(filtered_path)

    covariates_path = tmp_path / "covariates.csv"
    pd.DataFrame({"batch": ["B1", "B2"], "barcode_key": ["B1", "B2"]}).to_csv(
        covariates_path, index=False
    )

    outdir = tmp_path / "sequencing_saturation"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "sequencing_saturation.py",
            "--mapping-dirs",
            str(mapping_b1),
            str(mapping_b2),
            "--filtered-anndata",
            str(filtered_path),
            "--t2g",
            str(t2g),
            "--covariates",
            str(covariates_path),
            "--outdir",
            str(outdir),
            "--fractions",
            "0.5,1.0",
        ],
    )
    MODULE.main()

    table = pd.read_csv(outdir / "sequencing_saturation_curve.tsv", sep="\t")
    combined = table.loc[table["batch"] == "all"].set_index("downsample_fraction")
    # Pooled per-cell molecule counts at fraction 1.0: 2 (b0) + 1 (b1) + 1
    # (b2), over 3 cells.
    assert np.isclose(combined.loc[1.0, "mean_umis_per_cell"], (2 + 1 + 1) / 3)
    cell_b0 = (1 - 0.5**1) + (1 - 0.5**2)
    cell_b1 = 1 - 0.5**5
    cell_b2 = 1 - 0.5**3
    assert np.isclose(
        combined.loc[0.5, "mean_umis_per_cell"], (cell_b0 + cell_b1 + cell_b2) / 3
    )

    plot_dir = outdir
    stem = "sequencing_saturation_mean_reads_vs_umis"
    for suffix in (".png", ".pdf", "_data.tsv"):
        assert (plot_dir / f"{stem}{suffix}").is_file()

    plotted = pd.read_csv(plot_dir / f"{stem}_data.tsv", sep="\t")
    for column in ("batch", "mean_reads_per_cell", "mean_umis_per_cell"):
        assert column in plotted.columns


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


def test_plot_mean_reads_vs_umis_meets_min_fontsize(tmp_path, monkeypatch):
    """The saturation scatter figure renders with every text element >=14pt.

    plot_mean_reads_vs_umis closes its own figure at the end; monkeypatch
    plt.close to record it instead of actually closing it, so the test can
    still inspect it afterwards.
    """
    table = pd.DataFrame(
        {
            "batch": ["B1", "B1", "B2", "B2", "all", "all"],
            "mean_reads_per_cell": [100.0, 200.0, 150.0, 300.0, 125.0, 250.0],
            "mean_umis_per_cell": [80.0, 150.0, 100.0, 220.0, 90.0, 185.0],
        }
    )
    captured = []

    def spy_close(*args, **kwargs):
        if args and hasattr(args[0], "savefig"):
            captured.append(args[0])

    monkeypatch.setattr(plt, "close", spy_close)

    MODULE.plot_mean_reads_vs_umis(table, tmp_path, save=False)

    assert len(captured) == 1
    assert_min_fontsize(captured[0], 14)


def test_both_saturation_plots_use_one_x_label(tmp_path, monkeypatch):
    """Both figures plot mean_reads_per_cell, so they label it the same way."""
    table = pd.DataFrame(
        {
            "batch": ["B1", "B1", "all", "all"],
            "mean_reads_per_cell": [100.0, 200.0, 100.0, 200.0],
            "sequencing_saturation": [0.1, 0.2, 0.1, 0.2],
            "median_umis_per_cell": [80.0, 150.0, 80.0, 150.0],
            "median_genes_per_cell": [40.0, 70.0, 40.0, 70.0],
            "mean_umis_per_cell": [80.0, 150.0, 80.0, 150.0],
        }
    )
    captured = []
    monkeypatch.setattr(
        plt,
        "close",
        lambda *args, **kwargs: captured.append(args[0]) if args else None,
    )
    MODULE.plot_curves(table, tmp_path, save=False)
    MODULE.plot_mean_reads_vs_umis(table, tmp_path, save=False)
    labels = {ax.get_xlabel() for fig in captured for ax in fig.axes}
    assert labels == {"Mean gene reads per cell"}


def test_module_stub_touches_every_curve_output():
    module = (
        Path(__file__).resolve().parents[1]
        / "modules/local/sequencing_saturation/main.nf"
    ).read_text()
    stub = module.split("stub:", 1)[1]
    for stem in (
        "sequencing_saturation_curve",
        "sequencing_saturation_mean_reads_vs_umis",
    ):
        for suffix in (".png", ".pdf", "_data.tsv"):
            assert f"sequencing_saturation/{stem}{suffix}" in stub, stem + suffix
