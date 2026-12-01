"""Guards against Nextflow 26's hard `file('')` error for params that may
legitimately be unset.

Under Nextflow 26.04.6, `file('')` raises "Argument of `file()` function
cannot be empty" instead of returning a non-existent path. A few call sites
evaluate `file(params.X)` unconditionally even though X's own documented
default behaviour is "empty means unset, fall back to something else"
(REFERENCE_gtf_local_path: empty falls back to downloading the GTF). Those
call sites must short-circuit on the param being falsy before calling
`file()` on it, e.g. `params.X && file(params.X).exists()`.
"""

import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]

# (file, how many guarded occurrences are expected in it)
GUARDED_GTF_CHECK_FILES = {
    REPO_ROOT / "main.nf": 2,
    REPO_ROOT / "subworkflows" / "local" / "preprocessing_pipeline" / "main.nf": 1,
}

GUARDED_PATTERN = (
    "if (params.REFERENCE_gtf_local_path && "
    "file(params.REFERENCE_gtf_local_path).exists())"
)

# Any `if (file(params.REFERENCE_gtf_local_path)...)` call that is NOT
# preceded by the `params.REFERENCE_gtf_local_path &&` short-circuit.
UNGUARDED_GTF_CHECK_RE = re.compile(
    r"if\s*\(\s*file\(params\.REFERENCE_gtf_local_path\)"
)


def test_gtf_local_path_existence_checks_are_guarded():
    """Every `if (file(params.REFERENCE_gtf_local_path).exists())` call site
    must short-circuit on the param being set, so an empty string (the
    documented way to request a GTF download instead of a local file) never
    reaches `file()`."""
    for path, expected_count in GUARDED_GTF_CHECK_FILES.items():
        text = path.read_text()
        occurrences = text.count(GUARDED_PATTERN)
        assert occurrences == expected_count, (
            f"{path} expected {expected_count} guarded "
            f"REFERENCE_gtf_local_path existence check(s), found {occurrences}"
        )


def test_no_unguarded_gtf_local_path_file_calls_remain():
    """No call site anywhere should test file(params.REFERENCE_gtf_local_path)
    without the leading params.REFERENCE_gtf_local_path short-circuit."""
    # Hidden directories (e.g. git worktrees under .worktrees/) hold other
    # checkouts, not this tree.
    nf_files = [
        path
        for path in REPO_ROOT.rglob("*.nf")
        if not any(part.startswith(".") for part in path.relative_to(REPO_ROOT).parts)
    ]
    assert nf_files, "expected to find .nf files in the repo"
    offenders = []
    for path in nf_files:
        text = path.read_text()
        for match in UNGUARDED_GTF_CHECK_RE.finditer(text):
            line_start = text.rfind("\n", 0, match.start()) + 1
            line_end = text.find("\n", match.end())
            line = text[line_start : line_end if line_end != -1 else None]
            if "params.REFERENCE_gtf_local_path &&" not in line:
                offenders.append(f"{path}: {line.strip()!r}")
    assert not offenders, (
        "unguarded file(params.REFERENCE_gtf_local_path) call(s): "
        + "; ".join(offenders)
    )
