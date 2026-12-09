"""Exercise only the packaging entry point on local placeholder files."""

import json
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
    manifest = "name = 'fixture'\nversion = 'abcdefabcdef'\ndefaultBranch = 'main'\n"
    commit = "abcdef" * 6 + "abcd"
    expected = ("unavailable", "unavailable", "unavailable")
    if output_name == "pipeline_outputs":
        manifest += f"// full_commit = '{commit}'\n"
        expected = ("unavailable", commit, "unavailable")
        if extension == "csv":
            manifest += "// pipeline_version = '2.4.1-rc1'\n// pipeline_branch = 'release/example'\n"
            expected = ("2.4.1-rc1", commit, "release/example")
    elif extension == "csv":
        # Some historical manifests wrote a version in place of a missing commit.
        manifest += "// full_commit = '1.2.3'\n"
    (info / "pipeline_manifest.config").write_text(manifest)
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
    record = json.loads((upload / "full_run_config.json").read_text())
    assert record["source_manifest"] == manifest
    assert (record["pipeline_version"], record["pipeline_commit"], record["pipeline_branch"]) == expected


@pytest.mark.skipif(not shutil.which("nextflow"), reason="Nextflow is not installed")
def test_pipeline_manifest_separates_version_commit_and_branch(tmp_path):
    """Call the real completion writer without starting any analysis processes."""
    checkout = tmp_path / "checkout"
    checkout.mkdir()
    (checkout / "conf").mkdir()
    (checkout / "conf/provenance.config").write_text("manifest {\n    version = '7.4.2'\n}\n")

    def git(*args):
        return subprocess.check_output(["git", "-C", checkout, *args], text=True).strip()

    git("init", "-q", "-b", "fixture")
    git("add", "conf/provenance.config")
    git("-c", "user.email=fixture@example.org", "-c", "user.name=Test",
        "commit", "-q", "-m", "Fixture")
    sha = git("rev-parse", "HEAD")
    detached = tmp_path / "detached"
    git("worktree", "add", "-q", "--detach", str(detached), "HEAD")
    # An unpacked archive inside another checkout must not inherit its parent's Git state.
    (checkout / "archive").mkdir()
    script = tmp_path / "identity.nf"
    module = ROOT / "subworkflows/local/utils_nfcore_crispr_pipeline"
    script.write_text(
        f"include {{ pipelineSourceIdentity; writePipelineManifest }} from '{module}'\n"
        """workflow {
    def checked = pipelineSourceIdentity('checkout', null)
    def detached = pipelineSourceIdentity('detached', null)
    def archive = pipelineSourceIdentity('checkout/archive', '1.2.3')
    workflow.onComplete {
        writePipelineManifest('checked-run', checked)
        writePipelineManifest('detached-run', detached)
        writePipelineManifest('archive-run', archive)
    }
}
"""
    )
    config = tmp_path / "identity.config"
    config.write_text("manifest.version = 'abcdefabcdef'\nmanifest.defaultBranch = 'main'\n")
    result = subprocess.run(
        ["nextflow", "-C", config, "run", script], cwd=tmp_path, timeout=120,
        capture_output=True, text=True,
        env=dict(os.environ, NXF_SYNTAX_PARSER="v1", NXF_OFFLINE="true", NXF_ANSI_LOG="false"),
    )
    assert result.returncode == 0, result.stdout + result.stderr
    for label, version, revision, branch in [
        ("checked", "7.4.2", sha, "fixture"),
        ("detached", "7.4.2", sha, "unavailable"),
        ("archive", "unavailable", "unavailable", "unavailable"),
    ]:
        text = (tmp_path / f"{label}-run/pipeline_info/pipeline_manifest.config").read_text()
        assert f"// pipeline_version = '{version}'" in text
        assert f"// full_commit = '{revision}'" in text
        assert f"// pipeline_branch = '{branch}'" in text
        assert f"    version = '{revision[:12]}'" in text
