"""Covariate balance between two groups of patients.

Used for both kinds of comparison in the patient analyses: the two arms of a
randomized trial (did randomization balance them?) and patients with versus
without a measurement (is the measured subset a selected sample?).
"""

import numpy as np
import pandas as pd


def _dummies(data: pd.DataFrame, variable: str) -> pd.DataFrame:
    """0/1 columns for each level of a variable, plus a '_missing' column if any are missing.

    A variable with exactly two levels is shown once: its first level is dropped.
    """
    columns = pd.get_dummies(data[variable], prefix=variable, dummy_na=True, dtype=float)
    levels = list(columns.columns[:-1])
    if len(levels) == 2:
        columns = columns.drop(columns=levels[0])
    columns.columns = (
        columns.columns.str.replace(r"\.0$", "", regex=True)
        .str.replace(r"_(nan|<NA>)$", "_missing", regex=True)
    )
    return columns


def balance_table(data: pd.DataFrame, continuous: list[str], categorical: list[str],
                  group: pd.Series, names: tuple[str, str] = ("group", "rest")) -> pd.DataFrame:
    """Mean (or share) of each covariate in the two groups and the standardized difference.

    group: True for patients in the first group, False for the rest.
    The standardized difference is (mean in first - mean in second) divided by the
    pooled standard deviation. Missing values in a categorical variable get their own
    row; rows that are zero in both groups are left out.
    """
    parts = [data[continuous].astype(float)]
    parts += [_dummies(data, variable) for variable in categorical]
    x = pd.concat(parts, axis=1)
    x = x.loc[:, x.sum() > 0]
    first, second = x[group], x[~group]
    pooled_sd = ((first.var() + second.var()) / 2) ** 0.5
    smd = ((first.mean() - second.mean()) / pooled_sd).replace([np.inf, -np.inf], np.nan)
    return pd.DataFrame({names[0]: first.mean(), names[1]: second.mean(), "smd": smd})
