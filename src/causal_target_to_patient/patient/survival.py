"""Survival summaries shared by the patient analyses (built on lifelines)."""

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter


def hazard_ratio(data: pd.DataFrame, time: str, event: str, treated: str) -> tuple[float, float, float]:
    """Cox hazard ratio for treated vs not, with its 95% confidence interval.

    A ratio below 1 means the treated patients die (or progress) more slowly.
    """
    frame = data[[time, event, treated]].astype(float)
    fit = CoxPHFitter().fit(frame, duration_col=time, event_col=event)
    row = fit.summary.loc[treated]
    return (float(row["exp(coef)"]), float(row["exp(coef) lower 95%"]),
            float(row["exp(coef) upper 95%"]))


def number_at_risk(data: pd.DataFrame, time: str, group: str, groups: list,
                   times: list[float]) -> pd.DataFrame:
    """Patients still under observation at each time (follow-up at least that long)."""
    return pd.DataFrame(
        {t: [int((data.loc[data[group] == g, time] >= t).sum()) for g in groups] for t in times},
        index=groups,
    )


def follow_up_grid(data: pd.DataFrame, time: str, step: float = 3.0) -> list[float]:
    """0, step, 2*step ... up to the longest follow-up."""
    return list(np.arange(0, data[time].max() + 1e-9, step))
