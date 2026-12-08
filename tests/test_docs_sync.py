"""Keep documentation/source compatibility checks in the normal test suite."""

import subprocess
import sys
import os
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_documentation_and_plugin_contract():
    subprocess.run([sys.executable, str(ROOT / "scripts/check_docs_sync.py")], cwd=ROOT, check=True)


def test_bundled_plugin_installs_idempotently(tmp_path):
    env = dict(os.environ, NXF_PLUGINS_DIR=str(tmp_path / "nextflow-plugins"))
    installer = ROOT / "run_support/install_dashboard_plugin.sh"
    first = subprocess.run(["bash", str(installer)], cwd=ROOT, env=env, capture_output=True, text=True, check=True)
    second = subprocess.run(["bash", str(installer)], cwd=ROOT, env=env, capture_output=True, text=True, check=True)
    assert "Installed dashboard plugin" in first.stdout
    assert "already installed" in second.stdout
    assert (tmp_path / "nextflow-plugins/nf-crispr-dashboard-0.1.2/.archive.sha256").is_file()


def test_mudata_reference_is_current(tmp_path):
    import runpy

    renderer = runpy.run_path(str(ROOT / "bin/render_mudata_schema_docs.py"))
    target = tmp_path / "mudata_schema.md"
    renderer["main"](target)
    assert target.read_bytes() == (ROOT / "docs/mudata_schema.md").read_bytes(), (
        "Regenerate the field reference with python bin/render_mudata_schema_docs.py"
    )


def test_schema_drift_is_detected(monkeypatch):
    import pytest

    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    from check_docs_sync import check_schema_defaults

    config = "params {\n    enabled = false\n    mode = 'default'\n}\n"
    props = {"enabled": {"default": False}, "mode": {"default": "default"}}
    schema = {"$defs": {"fixture": {"properties": props}}}
    check_schema_defaults(config, schema)
    for bad in [True, 0]:
        props["enabled"]["default"] = bad
        with pytest.raises(SystemExit, match="enabled has schema default"):
            check_schema_defaults(config, schema)
