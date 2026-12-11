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

    assert list(reference.index) == ["ENSG_PLUS", "ENSG_MINUS"]
    assert reference.loc["ENSG_PLUS", "transcription_start"] == 100
    assert reference.loc["ENSG_MINUS", "transcription_start"] == 1_900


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
        assert list(selected.index) == ["ENSG_PLUS"]

    for guide_start in (1_850, 1_950):
        selected = pairs.select_genes_within_distance(
            reference, "chr2", guide_start, limit=50
        )
        assert list(selected.index) == ["ENSG_MINUS"]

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


def test_declared_gene_target_is_added_outside_tss_window():
    pairs = load_module("create_pairs_to_test")
    gtf = pd.DataFrame(
        [
            {
                "feature": "gene",
                "gene_id": "ENSG00000000001.4",
                "gene_name": "TARGET",
                "seqname": "chr1",
                "start": 100,
                "end": 2_000_000,
                "strand": "+",
            }
        ]
    )
    reference = pairs.prepare_gene_reference(gtf)
    lookup = pairs.build_gene_target_lookup(reference)
    candidates = pairs.select_genes_within_distance(
        reference, "chr1", 1_500_000, limit=1_000_000
    )
    assert candidates.empty

    for target_name in ("ENSG00000000001.4", "TARGET"):
        observed = pairs.add_declared_gene_target(
            candidates,
            reference,
            lookup,
            target_name=target_name,
            guide_chr="chr1",
            guide_start=1_499_990,
            guide_end=1_500_010,
            target_chr="1",
            target_start=1_499_000,
            target_end=1_501_000,
        )
        assert list(observed.index) == ["ENSG00000000001"]


def test_declared_target_requires_gene_match_and_interval_containment():
    pairs = load_module("create_pairs_to_test")
    gtf = pd.DataFrame(
        [
            {
                "feature": "gene",
                "gene_id": "ENSG00000000001",
                "seqname": "chr1",
                "start": 100,
                "end": 2_000_000,
                "strand": "+",
            }
        ]
    )
    reference = pairs.prepare_gene_reference(gtf)
    lookup = pairs.build_gene_target_lookup(reference)
    candidates = reference.iloc[0:0].copy()

    for target_name, guide_chr, guide_start, guide_end in (
        ("chr1:1499000-1501000", "chr1", 1_499_990, 1_500_010),
        ("ENSG00000000001", "chr2", 1_499_990, 1_500_010),
        ("ENSG00000000001", "chr1", 1_498_000, 1_500_010),
    ):
        observed = pairs.add_declared_gene_target(
            candidates,
            reference,
            lookup,
            target_name=target_name,
            guide_chr=guide_chr,
            guide_start=guide_start,
            guide_end=guide_end,
            target_chr="chr1",
            target_start=1_499_000,
            target_end=1_501_000,
        )
        assert observed.empty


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
