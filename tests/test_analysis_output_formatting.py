import sys
from pathlib import Path

import numpy as np
import pandas as pd


BIN_DIR = Path(__file__).resolve().parents[1] / "bin"
sys.path.insert(0, str(BIN_DIR))

from analysis_output_formatting import add_neg_log10_columns, make_h5mu_safe_dataframe


def test_add_neg_log10_columns_for_method_specific_pvalues():
    results = pd.DataFrame(
        {
            "sceptre_p_value": [0.01, np.nan],
            "perturbo_p_value": [0.2, 0.0],
        }
    )

    formatted = add_neg_log10_columns(results)

    assert np.isclose(formatted.loc[0, "sceptre_negLog10p"], 2.0)
    assert pd.isna(formatted.loc[1, "sceptre_negLog10p"])
    assert np.isclose(formatted.loc[0, "perturbo_negLog10p"], -np.log10(0.2))
    assert formatted.loc[1, "perturbo_negLog10p"] == 300.0
    assert "sceptre_log10_p_value" not in formatted.columns
    assert "perturbo_log10_p_value" not in formatted.columns


def test_make_h5mu_safe_dataframe_converts_nullable_strings_to_object():
    results = pd.DataFrame(
        {
            "intended_target_name": pd.Series(["target1", pd.NA], dtype="string"),
            "p_value": [0.01, 0.2],
        }
    )

    safe = make_h5mu_safe_dataframe(results)

    assert safe["intended_target_name"].dtype == object
    assert safe.loc[0, "intended_target_name"] == "target1"
    assert safe.loc[1, "intended_target_name"] == ""


def test_make_h5mu_safe_dataframe_categorizes_low_cardinality_columns():
    n = 1000
    results = pd.DataFrame(
        {
            # Only 3 unique values across 1000 rows -- should categorize.
            "pair_type": ["discovery", "positive_control", "negative_control"] * (n // 3)
            + ["discovery"],
            # Every value unique -- should stay plain object, not categorical.
            "guide_id": [f"guide_{i}" for i in range(n)],
            "p_value": np.linspace(0, 1, n),
        }
    )

    safe = make_h5mu_safe_dataframe(results)

    assert isinstance(safe["pair_type"].dtype, pd.CategoricalDtype)
    assert safe["pair_type"].tolist() == results["pair_type"].tolist()
    assert safe["guide_id"].dtype == object


def test_h5mu_fills_missing_text_categories_only():
    frame = pd.DataFrame({
        "label": pd.Categorical(["", "label", None]),
        "number": pd.Categorical([1, 2, None]),
    })
    safe = make_h5mu_safe_dataframe(frame)
    assert safe["label"].tolist() == ["", "label", ""]
    assert safe["label"].dtype.name == "category"
    pd.testing.assert_series_equal(safe["number"], frame["number"])
    assert pd.isna(frame["label"].iloc[-1])
