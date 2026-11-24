import importlib.util
from pathlib import Path

import pandas as pd

SCRIPT = Path(__file__).parents[1] / "bin" / "collect_measurement_set_qc.py"
SPEC = importlib.util.spec_from_file_location("collect_measurement_set_qc", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def test_collector_copies_pdf_and_data_tsv_siblings(tmp_path, monkeypatch):
    qc_dir = tmp_path / "B1_qc"
    qc_dir.mkdir()
    (qc_dir / "knee_plot_scRNA_B1.png").write_bytes(b"png")
    (qc_dir / "knee_plot_scRNA_B1.pdf").write_bytes(b"pdf")
    (qc_dir / "knee_plot_scRNA_B1_data.tsv").write_text(
        "rank\tumis\tretained\n1\t10\tTrue\n"
    )
    (qc_dir / "qc_distributions_scRNA_B1_data.tsv.gz").write_bytes(b"\x1f\x8b\x00")
    pd.DataFrame([{"measurement_set": "B1", "retained_cells": 10}]).to_csv(
        qc_dir / "measurement_set_qc_B1.tsv", sep="\t", index=False
    )
    pd.DataFrame(
        [
            {
                "measurement_set": "B1",
                "step_order": 1,
                "filter_label": "QC_barcode_filter = none",
            }
        ]
    ).to_csv(qc_dir / "rna_qc_filter_flow_B1.tsv", sep="\t", index=False)

    post_concat_qc = tmp_path / "post_qc"
    post_concat_qc.mkdir()
    (post_concat_qc / "post_concat_qc_violins.png").write_bytes(b"png")
    (post_concat_qc / "post_concat_qc_violins.pdf").write_bytes(b"pdf")
    (post_concat_qc / "post_concat_qc_violins_data.tsv").write_text(
        "measurement_set\tmetric\tvalue\nB1\ttotal_counts\t10\n"
    )

    output = tmp_path / "figures"
    monkeypatch.setattr(
        "sys.argv",
        [
            "collect_measurement_set_qc.py",
            str(qc_dir),
            "--post-concat-qc",
            str(post_concat_qc),
            "--output",
            str(output),
        ],
    )
    MODULE.main()

    assert (output / "knee_plot_scRNA_B1.png").exists()
    assert (output / "knee_plot_scRNA_B1.pdf").exists()
    assert (output / "knee_plot_scRNA_B1_data.tsv").exists()
    assert (output / "qc_distributions_scRNA_B1_data.tsv.gz").exists()
    # The post-concat-qc directory is already copied wholesale, including its
    # own pdf/data.tsv siblings.
    assert (output / "post_concat_qc_violins.pdf").exists()
    assert (output / "post_concat_qc_violins_data.tsv").exists()
