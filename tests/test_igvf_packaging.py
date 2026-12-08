"""Exercise only the packaging entry point on local placeholder files."""

import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest


ROOT = Path(__file__).resolve().parents[1]
SMOKE = ROOT / "tests/igvf_packaging_smoke.config"


@pytest.mark.skipif(not shutil.which("nextflow"), reason="Nextflow is not installed")
@pytest.mark.parametrize(
    ("output_name", "extension", "conflict"),
    [
        pytest.param("output", "csv", None, id="csv"),
        pytest.param("output", "tsv", None, id="tsv"),
        pytest.param("pipeline_outputs", "csv", None, id="direct-csv"),
        pytest.param("pipeline_outputs", "tsv", None, id="direct-tsv"),
        pytest.param("output", "csv", "both", id="ambiguous-source"),
        pytest.param("output", "csv", "tsv", id="stale-extension"),
        pytest.param("output", "tsv", "tsv", id="stale-destination"),
    ],
)
def test_package_preserves_original_samplesheet(tmp_path, output_name, extension, conflict):
    # The provenance agent validates against HEAD and needs a clean clone.
    if not (ROOT / ".git").exists() or subprocess.check_output(
        ["git", "status", "--porcelain"], cwd=ROOT
    ):
        pytest.skip("packaging provenance requires a clean Git checkout")
    out = tmp_path / output_name
    analysis = out if output_name == "pipeline_outputs" else out / "pipeline_outputs"
    info = out / "pipeline_info"
    upload = out / "results/pipeline_results"
    for folder in (analysis, info, upload, out / "pipeline_dashboard"):
        folder.mkdir(parents=True)
    sheet = info / f"original_samplesheet.{extension}"
    sheet.write_text("sample,value\n" if extension == "csv" else "sample\tvalue\n")
    (info / "pipeline_manifest.config").write_text("name = 'fixture'\n")
    (info / "params_fixture.json").write_text("{}")
    (info / "nextflow.config").touch()
    (info / "nextflow.log").touch()
    mudata = analysis / "inference_mudata.h5mu"
    mudata.touch()
    (out / "pipeline_qc_metrics.json").write_text("{}")
    (out / "pipeline_dashboard/execution_dashboard.html").write_text("<html></html>")
    for scope in ("local", "global"):
        for unit in ("element", "guide"):
            (upload / f"{scope}_analysis_per_{unit}_output.tsv").touch()

    if conflict:
        stale = (info / "original_samplesheet.tsv" if conflict == "both"
                 else upload / f"samplesheet.{conflict}")
        stale.write_text("previous sheet")
        (upload / "inference_mudata.h5mu").write_text("previous result")
    elif output_name == "pipeline_outputs":
        # Repackaging may encounter the original hard link from an earlier pass.
        (upload / f"samplesheet.{extension}").hardlink_to(sheet)

    # Run just the packaging hook without the dashboard observer or site plugins.
    env = dict(os.environ, NXF_SYNTAX_PARSER="v1", NXF_OFFLINE="true", NXF_ANSI_LOG="false")
    env["GIT_ALLOW_PROTOCOL"] = "file"  # Keep the optional remote HEAD check offline.
    for key in ("TOWER_ACCESS_TOKEN", "WB_IGVF", "AXIOM_IGVF", "WANDB_API_KEY"):
        env.pop(key, None)
    run_name = f"package_{extension}"
    agent = [sys.executable, str(ROOT / "bin/run_provenance_agent.py")]
    subprocess.run([
        *agent, "prepare", "--pipeline-repo", ROOT, "--source-dir", ROOT,
        "--output-dir", info, "--run-name", run_name,
        "--artifact", f"config={SMOKE}", "--artifact", f"samplesheet={sheet}",
        "--artifact", f"wrapper={__file__}", "--artifact", f"params={info / 'params_fixture.json'}",
        "--artifact", f"source_config={info / 'nextflow.config'}",
        "--artifact", f"manifest={info / 'pipeline_manifest.config'}",
    ], cwd=tmp_path, env=env, check=True)
    subprocess.run([
        *agent, "check", "--pipeline-repo", ROOT,
        "--metadata", info / "repository_provenance.json",
    ], cwd=tmp_path, env=env, check=True)
    result = subprocess.run([
        "nextflow", "-C", f"{SMOKE},{info / 'provenance.generated.config'}",
        "run", ROOT / "main.nf", "-entry", "PACKAGE_EXISTING_IGVF_RESULTS",
        "-name", run_name, "--outdir", out, "--publish_dir_mode", "copy",
    ], cwd=tmp_path, env=env, capture_output=True, text=True, timeout=120)
    if conflict:
        assert result.returncode != 0
        message = "Both CSV and TSV" if conflict == "both" else "Conflicting samplesheet"
        assert message in result.stdout + result.stderr
        assert stale.read_text() == "previous sheet"
        assert (upload / "inference_mudata.h5mu").read_text() == "previous result"
        return
    assert result.returncode == 0, result.stdout + result.stderr
    assert (upload / f"samplesheet.{extension}").samefile(sheet)
    assert (upload / "inference_mudata.h5mu").samefile(mudata)
    assert (upload / "full_run_config.json").is_file()
