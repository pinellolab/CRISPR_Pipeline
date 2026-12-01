"""Guide assignment with pysceptre on the whole-run MuData.

A simulated 2-batch screen checks the mixture-assignment CLI end to end:
planted "on" populations recovered with high recall/precision, an all-zero
guide never assigned, a batch with no guide signal at all handled without a
crash, the output layer shaped like ``guide.X``, and ``mudata_concat.py``
reading the layer (not falling back to raw ``guide.X``) and keeping only
assigned cells. A separate static test checks that the pysceptre branch of
the Nextflow subworkflow skips ``prepare_assignment``.
"""

import pathlib
import sys

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

pytest.importorskip("pysceptre")
anndata = pytest.importorskip("anndata")
mudata = pytest.importorskip("mudata")

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
BIN_DIR = REPO_ROOT / "bin"
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))

import assign_grnas_pysceptre as agp
import mudata_concat as mc

N_CELLS = 3000
N_TARGETING = 49
N_NT = 10
N_ZERO = 1
N_GUIDES = N_TARGETING + N_NT + N_ZERO
CELLS_PER_GUIDE = 120
N_GENES = 150


def _simulate_mudata(seed=0):
    """A 2-batch MuData with planted guide "on" populations and Poisson background.

    Guides 0..N_TARGETING-1 are targeting, N_TARGETING..N_TARGETING+N_NT-1 are
    non-targeting (``non-targeting|N``), and the last guide carries zero counts
    in every cell (the backup-rule regression). Batch "b1" carries no guide
    signal at all (background only), the other review-focus regression.
    """
    rng = np.random.default_rng(seed)
    dense = np.zeros((N_GUIDES, N_CELLS), dtype=np.int64)
    planted = {}
    half = N_CELLS // 2
    batch_b0 = np.arange(half)  # only b0 cells ever carry real guide signal
    for g in range(N_TARGETING + N_NT):
        on_cells = rng.choice(batch_b0, size=CELLS_PER_GUIDE, replace=False)
        dense[g, on_cells] = rng.poisson(50, size=CELLS_PER_GUIDE)
        background = rng.poisson(1, size=N_CELLS)
        background[on_cells] = 0
        background[half:] = 0  # b1 (the second half) has no guide UMIs at all
        dense[g] += background
        planted[g] = on_cells
    # The last guide (index N_GUIDES - 1) stays all-zero.
    grna_matrix = sparse.csr_matrix(dense)  # (n_guides, n_cells)

    guide_ids = (
        [f"g{i}" for i in range(N_TARGETING)]
        + [f"non-targeting|{i + 1}" for i in range(N_NT)]
        + ["g_zero"]
    )
    targeting = [True] * N_TARGETING + [False] * N_NT + [True]
    intended_target_name = (
        [f"target{i}" for i in range(N_TARGETING)]
        + [f"non-targeting|{i + 1}" for i in range(N_NT)]
        + ["target_zero"]
    )
    guide_type = ["targeting" if t else "non-targeting" for t in targeting]
    guide_var = pd.DataFrame(
        {
            "intended_target_name": intended_target_name,
            "targeting": targeting,
            "type": guide_type,
        },
        index=guide_ids,
    )

    cell_ids = [f"cell{i}" for i in range(N_CELLS)]
    guide_adata = anndata.AnnData(
        X=sparse.csr_matrix(grna_matrix.T, dtype=np.int32),
        obs=pd.DataFrame(index=cell_ids),
        var=guide_var,
    )

    gene_counts = rng.poisson(5, size=(N_CELLS, N_GENES)).astype(np.int32)
    gene_X = sparse.csr_matrix(gene_counts)
    total_gene_umis = np.asarray(gene_X.sum(axis=1)).ravel()
    num_expressed_genes = np.asarray((gene_X > 0).sum(axis=1)).ravel()
    gene_adata = anndata.AnnData(
        X=gene_X,
        obs=pd.DataFrame(
            {
                "total_gene_umis": total_gene_umis,
                "num_expressed_genes": num_expressed_genes,
            },
            index=cell_ids,
        ),
        var=pd.DataFrame(index=[f"GENE{i}" for i in range(N_GENES)]),
    )

    mdata = mudata.MuData({"gene": gene_adata, "guide": guide_adata})
    batch = np.array(["b0"] * half + ["b1"] * (N_CELLS - half))
    mdata.obs["batch"] = batch
    return mdata, planted


@pytest.fixture(scope="module")
def assigned_mudata(tmp_path_factory):
    """Run the CLI once on the simulated data; every test below reads the result."""
    tmp_path = tmp_path_factory.mktemp("pysceptre_assignment")
    mdata, planted = _simulate_mudata()
    in_path = tmp_path / "in.h5mu"
    out_path = tmp_path / "out.h5mu"
    outdir = tmp_path / "pysceptre_assignment"
    mdata.write(in_path)

    rc = agp.main(
        [
            str(in_path),
            str(out_path),
            "--outdir",
            str(outdir),
            "--categorical-covariates",
            "batch",
            "--probability-threshold",
            "0.8",
            "--n-nonzero-cells-cutoff",
            "10",
            "--backup-threshold",
            "5",
            "--n-jobs",
            "3",
        ]
    )
    assert rc == 0
    out = mudata.read_h5mu(out_path)
    return out, planted, outdir, mdata


def test_output_layer_shape_equals_guide_x(assigned_mudata):
    out, _planted, _outdir, _in = assigned_mudata
    layer = out["guide"].layers["guide_assignment"]
    assert layer.shape == out["guide"].X.shape


def test_planted_assignments_have_high_recall_and_precision(assigned_mudata):
    out, planted, _outdir, _in = assigned_mudata
    assigned = out["guide"].layers["guide_assignment"]
    assigned = (
        assigned.tocsc() if sparse.issparse(assigned) else sparse.csc_matrix(assigned)
    )

    n_true_positive = 0
    n_planted = 0
    n_assigned_on_planted_guides = 0
    for g, on_cells in planted.items():
        column = np.asarray(assigned[:, g].todense()).ravel() > 0
        planted_mask = np.zeros(N_CELLS, dtype=bool)
        planted_mask[on_cells] = True
        n_true_positive += int((column & planted_mask).sum())
        n_planted += int(planted_mask.sum())
        n_assigned_on_planted_guides += int(column.sum())

    recall = n_true_positive / n_planted
    precision = n_true_positive / n_assigned_on_planted_guides
    assert recall >= 0.95, f"recall {recall:.3f} below 0.95"
    assert precision >= 0.95, f"precision {precision:.3f} below 0.95"


def test_all_zero_guide_is_never_assigned(assigned_mudata):
    out, _planted, _outdir, _in = assigned_mudata
    assigned = out["guide"].layers["guide_assignment"]
    zero_guide_idx = list(out["guide"].var_names).index("g_zero")
    column = np.asarray(assigned[:, zero_guide_idx].todense()).ravel()
    assert column.sum() == 0


def test_batch_with_no_guide_signal_does_not_crash_and_is_unassigned(assigned_mudata):
    """The b1 half of cells carries no guide UMIs at all; it must not crash,
    and essentially none of those cells should be assigned any guide."""
    out, _planted, _outdir, _in = assigned_mudata
    assigned = out["guide"].layers["guide_assignment"]
    is_b1 = (out.obs["batch"] == "b1").to_numpy()
    n_assigned_b1 = np.asarray((assigned[is_b1] > 0).sum(axis=1)).ravel()
    assert (n_assigned_b1 == 0).mean() >= 0.95


def test_outputs_written(assigned_mudata):
    _out, _planted, outdir, _in = assigned_mudata
    assert (outdir / "mixture_fits.tsv.gz").exists()
    assert (outdir / "n_guides_assigned.tsv.gz").exists()
    assert (outdir / "guide_assignment_summary.tsv").exists()

    fits = pd.read_csv(outdir / "mixture_fits.tsv.gz", sep="\t")
    assert "method" in fits.columns
    assert (fits["method"] == "backup").any()  # the all-zero guide, at least

    n_guides_table = pd.read_csv(outdir / "n_guides_assigned.tsv.gz", sep="\t")
    assert list(n_guides_table.columns) == [
        "barcode",
        "measurement_set",
        "n_guides_assigned",
        "nt_only",
    ]
    assert len(n_guides_table) == N_CELLS

    summary = pd.read_csv(outdir / "guide_assignment_summary.tsv", sep="\t")
    assert len(summary) == 1


def test_uns_records_settings_and_version(assigned_mudata):
    out, _planted, _outdir, _in = assigned_mudata
    settings = out.uns["pysceptre_assignment"]
    assert settings["probability_threshold"] == 0.8
    assert settings["n_nonzero_cells_cutoff"] == 10
    assert settings["backup_threshold"] == 5
    assert "pysceptre_version" in settings


def test_missing_categorical_covariate_raises_naming_the_column(tmp_path):
    mdata, _planted = _simulate_mudata(seed=1)
    in_path = tmp_path / "in.h5mu"
    mdata.write(in_path)
    with pytest.raises(ValueError, match="not_a_real_column"):
        agp.main(
            [
                str(in_path),
                str(tmp_path / "out.h5mu"),
                "--outdir",
                str(tmp_path / "out"),
                "--categorical-covariates",
                "not_a_real_column",
            ]
        )


def test_mudata_concat_keeps_only_assigned_cells_and_does_not_fall_back(
    assigned_mudata, capsys
):
    _out, _planted, _outdir, _in = assigned_mudata
    # Re-run concat on the written output file so this test covers the file
    # pysceptre_assignment actually produced on disk, not the in-memory object.
    out_path = _outdir.parent / "out.h5mu"

    expected_counts, expected_source = mc.assigned_guides_per_cell(
        mudata.read_h5mu(out_path)
    )
    assert expected_source == "guide.layers['guide_assignment']"

    concat_path = _outdir.parent / "concat_mudata.h5mu"
    mc.concat_mudatas([str(out_path)], str(concat_path), min_cells_fraction=0.0)
    captured = capsys.readouterr()
    assert "no 'guide_assignment' layer" not in captured.out

    concatenated = mudata.read_h5mu(concat_path)
    assert concatenated.n_obs == int((expected_counts >= 1).sum())


def test_pysceptre_branch_of_the_subworkflow_skips_prepare_assignment():
    source = (
        REPO_ROOT / "subworkflows/local/guide_assignment_pipeline/main.nf"
    ).read_text()
    assert 'params.GUIDE_ASSIGNMENT_method == "pysceptre"' in source
    assert "guide_assignment_pysceptre(" in source

    start = source.index('params.GUIDE_ASSIGNMENT_method == "pysceptre"')
    # The branch body runs from its `{` to the next `else` at the same level;
    # the subworkflow has exactly three top-level branches, so the next
    # `else if` / `else` marks the end of this one.
    remainder = source[start:]
    next_else = remainder.index("else", 1)
    branch_body = remainder[:next_else]
    assert "prepare_assignment" not in branch_body


def test_params_and_schema_declare_the_pysceptre_guide_assignment_options():
    import json
    import re

    config = (REPO_ROOT / "nextflow.config").read_text()
    schema = json.loads((REPO_ROOT / "nextflow_schema.json").read_text())

    params = (
        "GUIDE_ASSIGNMENT_PYSCEPTRE_covariates",
        "GUIDE_ASSIGNMENT_PYSCEPTRE_probability_threshold",
        "GUIDE_ASSIGNMENT_PYSCEPTRE_n_nonzero_cells_cutoff",
        "GUIDE_ASSIGNMENT_PYSCEPTRE_backup_threshold",
    )
    declared = {}
    for section in schema.get("$defs", schema.get("definitions", {})).values():
        declared.update(section.get("properties", {}))
    for name in params:
        assert re.search(rf"^\s*{name} = ", config, re.MULTILINE), name
        assert name in declared, name

    assert declared["GUIDE_ASSIGNMENT_PYSCEPTRE_covariates"]["default"] == "batch"
    assert (
        declared["GUIDE_ASSIGNMENT_PYSCEPTRE_probability_threshold"]["default"] == 0.8
    )
    assert (
        declared["GUIDE_ASSIGNMENT_PYSCEPTRE_n_nonzero_cells_cutoff"]["default"] == 10
    )
    assert declared["GUIDE_ASSIGNMENT_PYSCEPTRE_backup_threshold"]["default"] == 5
    assert "pysceptre" in declared["GUIDE_ASSIGNMENT_method"]["enum"]


def test_module_has_no_container_and_uses_the_pinned_conda_env():
    module = (
        REPO_ROOT / "modules/local/guide_assignment_pysceptre/main.nf"
    ).read_text()
    assert 'conda "${moduleDir}/environment.yml"' in module
    assert "container" not in module
    assert "OMP_NUM_THREADS=1" in module


# --- control-guide definition matches the rest of the pipeline. ---


def _guide_var(**columns):
    ids = [f"g{i}" for i in range(len(next(iter(columns.values()))))]
    return pd.DataFrame(columns, index=ids)


def test_safe_targeting_type_is_a_control_even_when_targeting_is_true():
    var = _guide_var(
        targeting=[True, True, True, False],
        type=["targeting", "safe-targeting", "negative control", "non-targeting"],
        intended_target_name=["T1", "SAFE1", "NEG1", "non-targeting"],
    )
    assert agp.is_non_targeting_guide(var).tolist() == [False, True, True, True]


def test_string_typed_targeting_column_is_parsed_not_truthy():
    var = _guide_var(
        targeting=["True", "False", "false", "TRUE"],
        intended_target_name=["T1", "NT1", "NT2", "T2"],
    )
    assert agp.is_non_targeting_guide(var).tolist() == [False, True, True, False]


def test_non_targeting_name_prefix_is_a_control():
    var = _guide_var(
        targeting=[True, True],
        intended_target_name=["T1", "non-targeting|3"],
    )
    assert agp.is_non_targeting_guide(var).tolist() == [False, True]


def test_without_a_targeting_column_only_type_and_name_rules_apply():
    var = _guide_var(intended_target_name=["T1", "non-targeting", "non-targeting|2"])
    assert agp.is_non_targeting_guide(var).tolist() == [False, True, True]


def test_control_definition_is_the_one_resolve_inference_mode_uses():
    from intended_target_key_utils import _control_mask

    var = _guide_var(
        targeting=["True", "False", True, True, False],
        type=["targeting", "", "safe-targeting", "targeting", "non-targeting"],
        intended_target_name=["T1", "x", "SAFE", "non-targeting|1", "nt"],
    )
    np.testing.assert_array_equal(
        agp.is_non_targeting_guide(var), _control_mask(var).to_numpy(dtype=bool)
    )
    import inference_pysceptre as ip

    # Inference reads the same definition, not a copy of it.
    assert ip.is_non_targeting_guide is agp.is_non_targeting_guide


def test_missing_top_level_batch_raises_before_the_mixture_fit(tmp_path, monkeypatch):
    """A missing obs['batch'] must fail fast, not after the (slow) mixture fit."""
    mdata, _planted = _simulate_mudata(seed=2)
    mdata.mod["gene"].obs["batch"] = mdata.obs["batch"].to_numpy()
    mdata.obs = mdata.obs.drop(columns=["batch"])
    in_path = tmp_path / "in.h5mu"
    mdata.write(in_path)

    def _never_called(*_args, **_kwargs):
        raise AssertionError("mixture fit ran before the batch check")

    monkeypatch.setattr(agp, "assign_grnas_mixture_parallel", _never_called)
    with pytest.raises(ValueError, match="'batch'"):
        agp.main(
            [
                str(in_path),
                str(tmp_path / "out.h5mu"),
                "--outdir",
                str(tmp_path / "out"),
                "--categorical-covariates",
                "batch",
            ]
        )


def test_module_quotes_the_categorical_covariates_argument():
    module = (
        REPO_ROOT / "modules/local/guide_assignment_pysceptre/main.nf"
    ).read_text()
    assert "--categorical-covariates '${categorical_covariates}'" in module


def test_categorical_covariates_with_spaces_are_stripped(tmp_path, monkeypatch):
    mdata, _planted = _simulate_mudata(seed=4)
    in_path = tmp_path / "in.h5mu"
    mdata.write(in_path)
    seen = {}

    def _capture(_mdata, columns):
        seen["columns"] = list(columns)
        raise RuntimeError("stop after parsing")

    monkeypatch.setattr(agp, "resolve_categorical_covariates", _capture)
    with pytest.raises(RuntimeError, match="stop after parsing"):
        agp.main(
            [
                str(in_path),
                str(tmp_path / "out.h5mu"),
                "--outdir",
                str(tmp_path / "out"),
                "--categorical-covariates",
                " batch , ",
            ]
        )
    assert seen["columns"] == ["batch"]


def test_environment_installs_git_for_the_pip_git_dependency():
    env = (
        REPO_ROOT / "modules/local/guide_assignment_pysceptre/environment.yml"
    ).read_text()
    assert "git+https://" in env
    assert "conda-forge::git" in env
