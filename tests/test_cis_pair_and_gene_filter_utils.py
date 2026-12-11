import importlib.util
from pathlib import Path
import sys

import pandas as pd


BIN_DIR = Path(__file__).resolve().parents[1] / "bin"


def load_module(name):
    sys.path.insert(0, str(BIN_DIR))
    spec = importlib.util.spec_from_file_location(name, BIN_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_chromosome_namespace_normalization():
    pairs = load_module("create_pairs_to_test")
    assert pairs.normalize_chromosome("chr8") == "8"
    assert pairs.normalize_chromosome("8") == "8"
    assert pairs.normalize_chromosome("chrX") == "X"
    assert pairs.normalize_chromosome("x") == "X"
    assert pairs.normalize_chromosome(None) is None


def test_gene_reference_uses_strand_aware_transcription_start():
    pairs = load_module("create_pairs_to_test")
    gtf = pd.DataFrame(
        [
            {
                "feature": "exon",
                "gene_id": "ENSG_MINUS",
                "gene_name": "MINUS",
                "seqname": "chr2",
                "start": 1_700,
                "end": 1_800,
                "strand": "-",
            },
            {
                "feature": "gene",
                "gene_id": "ENSG_PLUS",
                "gene_name": "PLUS",
                "seqname": "chr1",
                "start": 100,
                "end": 900,
                "strand": "+",
            },
            {
                "feature": "gene",
                "gene_id": "ENSG_MINUS",
                "gene_name": "MINUS",
                "seqname": "chr2",
                "start": 1_000,
                "end": 1_900,
                "strand": "-",
            },
        ]
    )

    reference = pairs.prepare_gene_reference(gtf)

    assert list(reference.index) == ["PLUS", "MINUS"]
    assert reference.loc["PLUS", "transcription_start"] == 100
    assert reference.loc["MINUS", "transcription_start"] == 1_900


def test_distance_pairing_is_symmetric_around_strand_aware_tss():
    pairs = load_module("create_pairs_to_test")
    gtf = pd.DataFrame(
        [
            {
                "feature": "gene",
                "gene_id": "ENSG_PLUS",
                "gene_name": "PLUS",
                "seqname": "chr1",
                "start": 100,
                "end": 900,
                "strand": "+",
            },
            {
                "feature": "gene",
                "gene_id": "ENSG_MINUS",
                "gene_name": "MINUS",
                "seqname": "chr2",
                "start": 1_000,
                "end": 1_900,
                "strand": "-",
            },
        ]
    )
    reference = pairs.prepare_gene_reference(gtf)

    for guide_start in (50, 150):
        selected = pairs.select_genes_within_distance(
            reference, "1", guide_start, limit=50
        )
        assert list(selected.index) == ["PLUS"]

    for guide_start in (1_850, 1_950):
        selected = pairs.select_genes_within_distance(
            reference, "chr2", guide_start, limit=50
        )
        assert list(selected.index) == ["MINUS"]

    selected = pairs.select_genes_within_distance(
        reference, "chr2", 1_000, limit=50
    )
    assert selected.empty


def test_gene_reference_rejects_missing_strand():
    pairs = load_module("create_pairs_to_test")
    gtf = pd.DataFrame(
        [
            {
                "feature": "gene",
                "gene_id": "ENSG_UNKNOWN",
                "gene_name": "UNKNOWN",
                "seqname": "chr1",
                "start": 100,
                "end": 900,
                "strand": pd.NA,
            }
        ]
    )

    try:
        pairs.prepare_gene_reference(gtf)
    except ValueError as error:
        assert "<missing>" in str(error)
    else:
        raise AssertionError("Gene records without a strand must be rejected")


def test_fractional_gene_support_preserves_historical_boundary():
    concat = load_module("mudata_concat")
    assert concat.resolve_min_cells(126_154, 0.05) == 6_308
    assert concat.resolve_min_cells(100, 0) == 1


def test_absolute_gene_support_is_rejected():
    concat = load_module("mudata_concat")
    try:
        concat.resolve_min_cells(126_154, 15)
    except ValueError as error:
        assert "fraction" in str(error)
    else:
        raise AssertionError("Absolute gene-support thresholds must be rejected")


def test_run_param_preflight_rejects_stale_absolute_threshold():
    validator = load_module("validate_fractional_qc_params")
    value, tapseq_mode = validator.validate_fractional_qc_params(
        {"QC_min_cells_per_gene": 0.000018, "TAPSEQ_QC_MODE": False}
    )
    assert value == 0.000018
    assert tapseq_mode is False

    try:
        validator.validate_fractional_qc_params({"QC_min_cells_per_gene": 15})
    except ValueError as error:
        assert "fraction" in str(error)
    else:
        raise AssertionError("Stale absolute thresholds must fail preflight")
