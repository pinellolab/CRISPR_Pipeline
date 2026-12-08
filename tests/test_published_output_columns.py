"""Keep the reader-facing field order aligned with the table writers."""

from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "bin") not in sys.path:
    sys.path.insert(0, str(ROOT / "bin"))

import analysis_output_formatting as formatting
import build_catalog_per_element_output as elements
import build_catalog_per_guide_output as guides
import fast_result_enrichment as fast

DOC = (ROOT / "docs/output.md").read_text(encoding="utf-8")


def _fields(text):
    return re.findall(r"`(\w+)`", text)


def test_published_analysis_table_columns():
    section = DOC.split("#### Analysis table columns\n")[1].split("\n#### ")[0]
    groups = {
        label: _fields(fields)
        for label, fields in re.findall(r"^\| ([^|\n]+) \| (`[^|\n]+) \|$", section, re.M)
    }
    tables = re.findall(r"^\| `(\w+)` \| (\d+) \| ([^|\n]+) \|$", section, re.M)
    expected = {}
    for kind, key, annotations, global_fields in [
        ("guide", guides.JOIN_COLUMNS, formatting.GUIDE_ANNOTATION_COLUMNS, fast.GUIDE_OUTPUT_COLUMNS),
        ("element", elements.JOIN_COLUMNS, formatting.ELEMENT_ANNOTATION_COLUMNS, fast.ELEMENT_OUTPUT_COLUMNS),
    ]:
        metrics = formatting.PERTURBO_RESULT_COLUMNS
        assert global_fields == key + metrics + annotations
        expected[f"global_analysis_per_{kind}"] = global_fields
        expected[f"local_analysis_per_{kind}"] = key + formatting.SCEPTRE_RESULT_COLUMNS + metrics + annotations
    for name, count, order in tables:
        fields = [column for group in order.split(", ") for column in groups[group]]
        assert len(fields) == int(count), name
        assert fields == expected.pop(name), name
    assert not expected, f"Missing tables: {list(expected)}"


def test_published_catalog_columns():
    section = DOC.split("#### Catalog columns\n")[1].split("\n#### ")[0]
    metrics = _fields(section.split("| Source |")[1].split("\n\n")[0])
    for kind, module in [("guide", guides), ("element", elements)]:
        block = section.split(f"**Per-{kind} catalog**")[1].split("\n\n")[0]
        assert f"{len(module.OUTPUT_COLUMNS)} columns" in block
        assert metrics + _fields(block) == module.OUTPUT_COLUMNS
