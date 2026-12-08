import pathlib
import sys

import anndata as ad
import h5py
import mudata as mu
import numpy as np
import pandas as pd
import pytest
from scipy import sparse


REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
BIN_DIR = REPO_ROOT / "bin"
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))

from mudata_uns_io import write_parquet_dataframe_to_uns, write_uns_patch


def _make_mudata(path, n_obs=200, n_var=50):
    X = sparse.random(n_obs, n_var, density=0.1, format="csr", dtype=np.float32, random_state=0)
    gene = ad.AnnData(
        X=X,
        obs=pd.DataFrame(index=[f"cell{i}" for i in range(n_obs)]),
        var=pd.DataFrame(index=[f"gene{i}" for i in range(n_var)]),
    )
    mdata = mu.MuData({"gene": gene})
    mdata.uns["keep_me"] = pd.DataFrame({"x": [1, 2]})
    mdata.uns["drop_me"] = pd.DataFrame({"y": [3, 4]})
    mdata.write(path, compression="gzip")
    return mdata


def _x_bytes(path):
    with h5py.File(path, "r") as f:
        return f["mod/gene/X/data"][:].copy()


def test_write_uns_patch_adds_and_deletes_without_touching_x(tmp_path):
    input_path = tmp_path / "input.h5mu"
    output_path = tmp_path / "output.h5mu"
    _make_mudata(input_path)

    x_before = _x_bytes(input_path)

    write_uns_patch(
        input_path,
        output_path,
        updates={"new_key": pd.DataFrame({"z": [5, 6]})},
        deletes=["drop_me"],
    )

    x_after = _x_bytes(output_path)
    assert np.array_equal(x_before, x_after), "X data should be byte-identical after a /uns-only patch"

    result = mu.read_h5mu(output_path)
    assert set(result.uns.keys()) == {"keep_me", "new_key"}
    pd.testing.assert_frame_equal(pd.DataFrame(result.uns["keep_me"]), pd.DataFrame({"x": [1, 2]}))
    pd.testing.assert_frame_equal(pd.DataFrame(result.uns["new_key"]), pd.DataFrame({"z": [5, 6]}))

    # Original input file must be untouched.
    original = mu.read_h5mu(input_path)
    assert set(original.uns.keys()) == {"keep_me", "drop_me"}


def test_write_uns_patch_same_path_updates_in_place(tmp_path):
    path = tmp_path / "inplace.h5mu"
    _make_mudata(path)

    write_uns_patch(path, path, updates={"new_key": pd.DataFrame({"z": [7]})})

    result = mu.read_h5mu(path)
    assert "new_key" in result.uns
    assert "keep_me" in result.uns


def test_streamed_categories_preserve_labels_nulls_and_unused_levels(tmp_path):
    pl = pytest.importorskip("polars")
    pytest.importorskip("pyarrow")
    path = tmp_path / "table.h5mu"
    source = tmp_path / "table.parquet"
    _make_mudata(path, n_obs=2, n_var=2)

    # Keep unrelated categories alive in the shared cache. Neither the
    # physical codes nor the order of first appearance is a local dictionary.
    unrelated = pl.Series([f"other-{i}" for i in range(150)], dtype=pl.Categorical)
    levels = ["blue", *[f"unused-{i}" for i in range(130)], "red"]
    labels = ["red", None, "blue", "red", None]
    pl.DataFrame({
        "text": pl.Series(labels, dtype=pl.String),
        "category": pl.Series(labels, dtype=pl.Categorical),
        "fixed": pl.Series(labels, dtype=pl.Enum(levels)),
        "missing": pl.Series([None] * len(labels), dtype=pl.String),
    }).write_parquet(source, row_group_size=2)

    write_parquet_dataframe_to_uns(path, "table", source)
    result = mu.read_h5mu(path).uns["table"]
    for name in ("text", "category", "fixed"):
        values = result[name].astype(object)
        assert values.where(values.notna(), None).tolist() == labels
        assert result[name].cat.codes.tolist()[1::3] == [-1, -1]
    assert result["fixed"].cat.categories.tolist() == levels
    assert result["fixed"].cat.codes.tolist() == [131, -1, 0, 131, -1]
    assert result["missing"].isna().all()
    assert not set(unrelated.to_list()).intersection(result["category"].cat.categories)
