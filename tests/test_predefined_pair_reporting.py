"""Exclusion reports must leave the input to downstream analyses unchanged."""

import sys
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

pytest.importorskip("mudata")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from prepare_inference import _normalize_pairs_schema, build_pairs_to_test  # noqa: E402


def prepare(rows, report=None):
    # Only feature labels are read during pair selection.
    guide = pd.DataFrame({"guide_id": ["g1"], "intended_target_name": ["target1"]})
    gene = pd.DataFrame(index=["A", "B"])
    data = SimpleNamespace(mod={
        "guide": SimpleNamespace(var=guide, shape=(0, len(guide))),
        "gene": SimpleNamespace(var=gene, shape=(0, len(gene))),
    })
    pairs = pd.DataFrame(rows, columns=["guide_id", "gene_name"])
    return build_pairs_to_test(_normalize_pairs_schema(pairs), data, excluded_pairs_tsv=report)


def test_mixed_and_duplicate_records(tmp_path, capsys):
    rows = [("g1", "B"), ("g1", "C"), ("g2", "A"), ("g1", "B"),
            ("g2", "C"), ("g1", "C"), ("g1", "A")]
    baseline = prepare(rows)
    assert not capsys.readouterr().err
    report = tmp_path / "excluded.tsv"
    result = prepare(rows, report)
    pd.testing.assert_frame_equal(result, baseline)
    assert result["gene_id"].tolist() == ["B", "B", "A"]
    assert "excluded 4 of 7" in capsys.readouterr().err
    assert report.read_text().splitlines() == [
        "input_record\tguide_id\tgene_name\treason",
        "2\tg1\tC\tgene_not_found",
        "3\tg2\tA\tguide_not_found",
        "5\tg2\tC\tgene_and_guide_not_found",
        "6\tg1\tC\tgene_not_found",
    ]


def test_no_exclusions_writes_only_header(tmp_path, capsys):
    report = tmp_path / "excluded.tsv"
    result = prepare([("g1", "A"), ("g1", "B")], report)
    assert len(result) == 2
    assert report.read_text() == "input_record\tguide_id\tgene_name\treason\n"
    assert not capsys.readouterr().err


def test_no_matching_pair_reports_before_original_failure(tmp_path, capsys):
    report = tmp_path / "excluded.tsv"
    with pytest.raises(ValueError, match="subset of guide_inference is empty after filtering"):
        prepare([("g1", "C"), ("g2", "B")], report)
    assert "excluded 2 of 2" in capsys.readouterr().err
    assert report.read_text().splitlines()[1:] == [
        "1\tg1\tC\tgene_not_found",
        "2\tg2\tB\tguide_not_found",
    ]


def test_only_user_pairs_publish_the_report():
    modules = ROOT / "modules/local"
    user = (modules / "prepare_user_guide_inference/main.nf").read_text()
    assert '--excluded-pairs-tsv excluded_predefined_pairs.tsv' in user
    assert 'path "excluded_predefined_pairs.tsv", emit: excluded_pairs' in user
    assert 'publishDir "${params.outdir}/inference"' in user
    assert 'pattern: "excluded_predefined_pairs.tsv"' in user
    for module in ("prepare_guide_inference", "prepare_all_guide_inference"):
        assert "--excluded-pairs-tsv" not in (modules / module / "main.nf").read_text()
