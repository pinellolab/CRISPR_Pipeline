# Documentation sources

Read the [CRISPR Pipeline website](https://pinellolab.github.io/CRISPR_Pipeline/)
for usage, current dataset examples, analysis, outputs, and parameters.
GitHub Actions builds and deploys the site from `main`.

To build and check a local preview, run these commands from the repository
root in a Python 3.11 or later virtual environment.

```bash
python3 -m pip install 'mkdocs>=1.6,<2' 'pytest>=8,<9'
python3 scripts/check_docs_sync.py
python3 scripts/build_docs_site.py
mkdocs build --strict
python3 -m pytest -q tests/test_docs_site.py tests/test_docs_sync.py
mkdocs serve
```

Canonical prose is in this directory. The site downloads are built from the
versioned configs and `examples/datasets/` in the repository. The parameter
index comes from `nextflow_schema.json`, and the MuData field dictionary comes
from `mudata_schema_catalog.tsv`. See the repository documentation-sync skill
for checks and the update checklist.


Use paths relative to the Markdown file for other checked-in guides. For
generated downloads, use the full website URL so links also work on GitHub.
The builder converts these to relative paths for local previews. The five
temporary dashboard snapshots are installed separately during deployment.
