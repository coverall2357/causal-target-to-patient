"""Tests for the covariate balance table, on a few made-up patients."""

import pandas as pd
import pytest

from causal_target_to_patient.patient.balance import balance_table

DATA = pd.DataFrame({
    "age": [10.0, 12.0, 10.0, 14.0],
    "sex": ["F", "M", "F", "M"],
    "ecog": [0.0, 1.0, 1.0, 1.0],
    "smoking": ["never", "current", None, "previous"],
})
GROUP = pd.Series([True, True, False, False])


def table():
    return balance_table(DATA, ["age"], ["sex", "ecog", "smoking"], GROUP, names=("a", "b"))


def test_standardized_difference_of_a_continuous_covariate():
    # means 11 vs 12, variances 2 vs 8, pooled sd sqrt(5)
    assert table().loc["age", "smd"] == pytest.approx(-1 / 5 ** 0.5)
    assert table().loc["age", ["a", "b"]].tolist() == [11.0, 12.0]


def test_binary_variables_appear_once_and_labels_are_clean():
    assert list(table().index) == [
        "age", "sex_M", "ecog_1", "smoking_current", "smoking_never", "smoking_previous",
        "smoking_missing"]


def test_shares_and_missing_row():
    result = table()
    assert result.loc["sex_M", ["a", "b"]].tolist() == [0.5, 0.5]
    assert result.loc["smoking_missing", ["a", "b"]].tolist() == [0.0, 0.5]


def test_missing_rows_exist_only_where_something_is_missing():
    labels = list(table().index)
    assert "smoking_missing" in labels
    assert not any(label in labels for label in ("sex_missing", "ecog_missing"))
