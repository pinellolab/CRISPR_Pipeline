"""Documentation contracts, including an optional full MkDocs link check."""

import csv
from collections import Counter
import hashlib
from html.parser import HTMLParser
import json
import os
import re
import subprocess
import sys
from pathlib import Path
from urllib.parse import unquote, urljoin, urlsplit
from zipfile import ZipFile

import pytest


ROOT = Path(__file__).resolve().parents[1]
PAGES_URL = "https://pinellolab.github.io/CRISPR_Pipeline/"


def markdown_links():
    """Inspect links and images as served from their actual locations on GitHub."""
    sources = [ROOT / "README.md", ROOT / "outputs/README.md", ROOT / "example_data/README.md", *(ROOT / "docs").rglob("*.md"), *(ROOT / "examples").rglob("*.md")]
    fences = re.compile(r"^ {0,3}(`{3,}|~{3,})[^\n]*\n.*?^ {0,3}\1[ \t]*$", re.M | re.S)
    targets = re.compile(r"""\]\(\s*<?([^\s)>]+)|(?:href|src)=["']([^"']+)["']""")
    for source in sources:
        for markdown, html in targets.findall(fences.sub("", source.read_text())):
            yield source, markdown or html


def test_uniperturb_identity_and_stable_urls():
    description = "UniPerturb is the official IGVF Perturb-seq pipeline."
    repository = "https://github.com/pinellolab/CRISPR_Pipeline"
    for name in ("README.md", "docs/website/index.md"):
        page = (ROOT / name).read_text()
        assert page.startswith("# UniPerturb\n") and description in page
        assert repository in page and '="crispr-pipeline"' in page
    config = (ROOT / "mkdocs.yml").read_text().splitlines()
    assert "site_name: UniPerturb" in config
    assert f"site_description: {description}" in config
    assert f"site_url: {PAGES_URL}" in config and f"repo_url: {repository}" in config
    manifest = (ROOT / "conf/provenance.config").read_text()
    assert description in manifest and f"homePage = '{repository}'" in manifest
    assert json.loads((ROOT / "nextflow_schema.json").read_text())["description"] == description
    for name in ("email_template.html", "email_template.txt", "slackreport.json", "adaptivecard.json"):
        template = (ROOT / "assets" / name).read_text()
        assert "UniPerturb" in template and "nf-core/crispr" not in template
        if name.startswith("email"):
            assert repository in template and "cid:" not in template


def test_github_markdown_links():
    broken = []
    for source, link in markdown_links():
        url = urlsplit(link)
        if url.scheme or url.netloc or not url.path:
            continue
        path = unquote(url.path)
        target = (ROOT / path.lstrip("/") if path.startswith("/") else source.parent / path).resolve()
        if not target.is_relative_to(ROOT) or not target.exists():
            broken.append(f"{source.relative_to(ROOT)} -> {link}")
    assert not broken, "\n".join(broken)


class PageLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = set()
        self.anchors = set()

    def handle_starttag(self, tag, attrs):
        for name, value in attrs:
            if value and name in ("href", "src", "action"):
                self.links.add(value)
            if name == "id" or (tag == "a" and name == "name"):
                self.anchors.add(value)


def test_rendered_site_links(tmp_path, monkeypatch):
    pytest.importorskip("mkdocs")
    monkeypatch.syspath_prepend(str(ROOT))
    from scripts.install_temporary_benchmark_dashboards import FILES

    # Deployment installs only these five files after MkDocs finishes.
    site = tmp_path / "site"
    later = {site / "temporary-dashboards-20261023" / name for name in FILES}
    subprocess.run([sys.executable, "scripts/build_docs_site.py"], cwd=ROOT, check=True)
    subprocess.run([sys.executable, "-m", "mkdocs", "build", "--strict", "--site-dir", str(site)],
                   cwd=ROOT, check=True)

    pages = {}
    for path in site.rglob("*.html"):
        page = PageLinks()
        html = path.read_text()
        assert re.search(r"<title>[^<]*UniPerturb[^<]*</title>", html), path
        page.feed(html)
        pages[path] = page
    assert {"uniperturb", "crispr-pipeline"} <= pages[site / "index.html"].anchors
    for old, dest in (("parameters", "configuration"), ("parameters_nfcore_style", "configuration"),
                      ("filtering_workflow", "filtering_workflow"), ("usage", "usage")):
        assert f"{dest}/" in pages[site / f"{old}.html"].links
    assert "js/diagrams.js" in pages[site / "index.html"].links
    logo = "images/uniperturb.svg"
    assert logo in pages[site / "index.html"].links
    assert (site / logo).read_bytes() == (ROOT / logo).read_bytes()
    assert f'src="{logo}"' in (ROOT / "README.md").read_text()

    # Also exercise absolute links from the README and other GitHub-only sources.
    links = [(source.relative_to(ROOT), link) for source, link in markdown_links()
             if link.startswith(PAGES_URL)]
    for path, page in pages.items():
        relative = path.relative_to(site)
        base = urljoin(PAGES_URL, relative.as_posix())
        links.extend((relative, urljoin(base, link)) for link in page.links)

    broken = []
    root = urlsplit(PAGES_URL)
    for source, link in links:
        url = urlsplit(link)
        if url.netloc != root.netloc:
            continue
        if not url.path.startswith(root.path):
            broken.append(f"{source} -> {link} leaves the project site")
            continue
        target = site / unquote(url.path.removeprefix(root.path)).lstrip("/")
        if target in later:
            continue
        if target.is_dir():
            target /= "index.html"
        if not target.is_file():
            broken.append(f"{source} -> {link} missing file")
        elif url.fragment and target in pages and unquote(url.fragment) not in pages[target].anchors:
            broken.append(f"{source} -> {link} missing anchor")
    assert not broken, "\n".join(sorted(set(broken)))


def test_site_sources_and_schema_reference():
    subprocess.run([sys.executable, str(ROOT / "scripts/build_docs_site.py")], cwd=ROOT, check=True)
    site = ROOT / "build/docs-site"
    assert (site / "index.md").is_file()
    assert (site / "mudata_schema.md").is_file()
    assert (site / "output-gallery.md").is_file()
    assert (site / "tool-and-module-map.md").is_file()
    for filename in (
        "garyhon_rna_knee.png",
        "huangfu_guide_mapping_overlap.png",
        "garyhon_pca_by_measurement_set.png",
        "garyhon_tf_benchmark.png",
        "huangfu_ntc_aucpr_guide.png",
    ):
        assert (site / "images/result_examples" / filename).is_file()
    assert (site / "downloadable-examples/hashing_samplesheet.csv").is_file()
    schema = json.loads((ROOT / "nextflow_schema.json").read_text())
    expected = {name for section in schema["$defs"].values() for name in section.get("properties", {})}
    reference = (site / "configuration.md").read_text()
    assert len(expected) >= 100
    documented = Counter(re.findall(r"^\| `([^`]+)` \|", reference, re.M))
    assert all(documented[name] == 1 for name in expected)
    basic, advanced = reference.split("\n## Advanced settings\n", 1)
    assert "| `QC_barcode_filter` | `'knee'` |" in basic
    assert "| `max_cpus` | `128` |" in basic
    assert "| `input` | `null` |" in advanced
    assert "| `DASHBOARD_PLUGIN.server.port` | `8787` |" in advanced
    assert "| `input` |" not in basic
    assert "(configuration.md)" in (site / "parameters.md").read_text()


def test_examples_follow_current_samplesheet_header():
    required = {"R1_path", "file_modality", "measurement_sets", "sequencing_run", "lane", "seqspec", "barcode_onlist", "guide_design"}
    for filename in ("minimal_samplesheet.csv", "hashing_samplesheet.csv"):
        with (ROOT / "docs/examples" / filename).open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        assert rows
        assert required.issubset(rows[0])
        assert all(row["R1_path"] and row["barcode_onlist"] and row["guide_design"] for row in rows)
        modalities = {row["file_modality"] for row in rows}
        assert {"scRNA", "gRNA"}.issubset(modalities)
        if "hash" in modalities:
            assert all(row["barcode_hashtag_map"] for row in rows)

def test_current_study_examples_are_portable():
    downloads = ROOT / "build/docs-site/downloadable-examples"
    subprocess.run([sys.executable, str(ROOT / "scripts/build_docs_site.py")], cwd=ROOT, check=True)
    assert (downloads / "nextflow_cc.config").is_file()
    assert (downloads / "nextflow_tapseq.config").is_file()
    checksums = {}
    for name, expected in (
        ("gasperini_at_scale", (32, 388)),
        ("replogle_k562_essential", (48, 576)),
        ("gary_hon_tf_benchmark", (3, 12)),
    ):
        dataset = downloads / name
        with (dataset / "samplesheet.csv").open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        counts = Counter((row["measurement_sets"], row["file_modality"]) for row in rows)
        assert (len({key for key, _ in counts}), len(rows)) == expected
        for row in rows:
            for field in ("R1_path", "R2_path", "barcode_onlist", "seqspec", "guide_design", "barcode_hashtag_map"):
                value = row[field]
                assert not value or not Path(value).is_absolute()
                if value and field in ("seqspec", "guide_design", "barcode_hashtag_map"):
                    assert (dataset / value).is_file()

        with (dataset / "sample_metadata.tsv").open(newline="") as handle:
            samples = list(csv.DictReader(handle, delimiter="\t"))
        for sample in samples:
            for modality in ("scRNA", "gRNA", "hash"):
                assert int(sample[modality]) == counts[(sample["measurement_sets"], modality)]

        excluded = {row["barcode_onlist"] for row in rows}
        bundle = downloads / f"{name}.zip"
        checksums[bundle.name] = hashlib.sha256(bundle.read_bytes()).hexdigest()
        with ZipFile(bundle) as archive:
            assert archive.testzip() is None
            source = ROOT / "examples/datasets" / name
            originals = {f"{name}/{p.relative_to(source).as_posix()}": p
                         for p in source.rglob("*") if p.is_file()}
            originals[f"{name}/prepare_samplesheet.py"] = ROOT / "examples/prepare_samplesheet.py"
            assert archive.namelist() == sorted(originals)
            for path, original in originals.items():
                assert archive.read(path) == original.read_bytes()
            members = {Path(path).name for path in archive.namelist()}
            assert {"nextflow.config", "sample_metadata.tsv", "samplesheet.csv", "prepare_samplesheet.py"} <= members
            assert not members & excluded
            assert all(".fastq" not in member and ".fq." not in member for member in members)

    assert (downloads / "SHA256SUMS").read_text().splitlines() == [
        f"{checksums[name]}  {name}" for name in sorted(checksums)
    ]


def test_example_downloads_ignore_checkout_metadata(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    import build_docs_site as builder

    root = tmp_path / "checkout"
    source = root / "examples/datasets/study"
    source.mkdir(parents=True)
    helper = root / "examples/prepare_samplesheet.py"
    helper.write_text("# helper\n")
    sample = source / "samplesheet.csv"
    sample.write_text("value\n1\n")
    monkeypatch.setattr(builder, "ROOT", root)
    monkeypatch.setattr(builder, "DATASET_EXAMPLES", ("study",))
    dest = tmp_path / "downloads"
    dest.mkdir()
    builder.publish_dataset_examples(dest)
    revision = dest / "source-revision.txt"
    assert revision.read_text() == "unknown\n"
    before = {p.name: p.read_bytes() for p in (dest / "study.zip", dest / "SHA256SUMS")}

    for path in (sample, helper):
        os.utime(path, (1_000_000_000, 1_000_000_000))
        path.chmod(0o755)
    (dest / "study/stale.txt").write_text("old build\n")
    builder.publish_dataset_examples(dest)
    assert all((dest / name).read_bytes() == data for name, data in before.items())
    assert not (dest / "study/stale.txt").exists()
    with ZipFile(dest / "study.zip") as archive:
        for entry in archive.infolist():
            assert entry.date_time == (1980, 1, 1, 0, 0, 0)
            assert entry.create_system == 3
            assert entry.external_attr >> 16 == 0o100644


def test_example_source_revision_identifies_only_clean_inputs(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    import build_docs_site as builder

    monkeypatch.setattr(builder, "ROOT", tmp_path)
    helper = tmp_path / "examples/prepare_samplesheet.py"
    helper.parent.mkdir()
    helper.write_text("# helper\n")
    subprocess.run(["git", "init", "-q"], cwd=tmp_path, check=True)
    subprocess.run(["git", "add", "examples"], cwd=tmp_path, check=True)
    subprocess.run(["git", "-c", "user.name=Test", "-c", "user.email=test@example.invalid",
                    "commit", "--no-gpg-sign", "-qm", "Fixture"], cwd=tmp_path, check=True)
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=tmp_path, text=True).strip()
    assert builder.example_source_revision() == head
    helper.write_text("# modified\n")
    assert builder.example_source_revision() == "unknown"
