"""Survival summaries shared by the patient analyses (built on lifelines)."""

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter

Z95 = 1.959964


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


def _fit_arms(data: pd.DataFrame, time: str, event: str, treated: str):
    """Kaplan-Meier fits for treated and control patients."""
    return [KaplanMeierFitter().fit(data.loc[data[treated] == value, time],
                                    data.loc[data[treated] == value, event])
            for value in (1, 0)]


def _contrast(treated_est: float, control_est: float, variance: float) -> dict:
    diff = treated_est - control_est
    half = Z95 * variance ** 0.5
    return {"treated": treated_est, "control": control_est, "difference": diff,
            "low": diff - half, "high": diff + half}


def _rmst_and_variance(fit: KaplanMeierFitter, horizon: float) -> tuple[float, float]:
    """Area under a Kaplan-Meier curve up to `horizon`, and its variance.

    Exact for a step curve: the variance sums, over each event time, the squared area
    remaining under the curve after that time times d / (n (n - d)).
    """
    table = fit.event_table
    times = table.index.to_numpy(dtype=float)
    deaths, at_risk = table["observed"].to_numpy(), table["at_risk"].to_numpy()
    survival = np.cumprod(1.0 - deaths / at_risk)
    keep = times < horizon
    edges = np.append(times[keep], horizon)
    area = survival[keep] * np.diff(edges)
    remaining = np.cumsum(area[::-1])[::-1]
    d, n = deaths[keep], at_risk[keep]
    with np.errstate(divide="ignore", invalid="ignore"):
        weight = np.where((d > 0) & (n > d), d / (n * (n - d)), 0.0)
    return float(area.sum()), float((remaining ** 2 * weight).sum())


def rmst_difference(data: pd.DataFrame, time: str, event: str, treated: str,
                    horizon: float) -> dict:
    """Difference in restricted mean survival time up to `horizon`, treated minus control.

    Each arm's RMST is the area under its Kaplan-Meier curve up to the horizon. The two arms
    are independent, so their variances add; the interval is the normal 95% interval.
    The result is in the units of `time` (months of life gained within the horizon).
    """
    (rmst_1, var_1), (rmst_0, var_0) = [
        _rmst_and_variance(fit, horizon) for fit in _fit_arms(data, time, event, treated)]
    return _contrast(rmst_1, rmst_0, var_1 + var_0)


def _survival_and_variance(fit: KaplanMeierFitter, t: float) -> tuple[float, float]:
    """Kaplan-Meier survival at t and its Greenwood variance."""
    table = fit.event_table.iloc[1:]
    table = table[table.index <= t]
    n, d = table["at_risk"], table["observed"]
    survival = float(fit.survival_function_at_times(t).iloc[0])
    with np.errstate(divide="ignore", invalid="ignore"):
        greenwood = np.where(n > d, d / (n * (n - d)), 0.0).sum()
    return survival, survival ** 2 * float(greenwood)


def survival_difference(data: pd.DataFrame, time: str, event: str, treated: str,
                        at: float) -> dict:
    """Difference in survival probability at time `at`, treated minus control (95% interval)."""
    fits = _fit_arms(data, time, event, treated)
    (s_1, v_1), (s_0, v_0) = [_survival_and_variance(fit, at) for fit in fits]
    return _contrast(s_1, s_0, v_1 + v_0)


def _km_rmst(time: np.ndarray, event: np.ndarray, horizon: float) -> float:
    """Area under the Kaplan-Meier curve from 0 to the horizon."""
    order = np.argsort(time, kind="stable")
    time, event = time[order], event[order]
    event_times = np.unique(time[(event == 1) & (time <= horizon)])
    at_risk = len(time) - np.searchsorted(time, event_times, side="left")
    deaths = np.array([np.sum((time == t) & (event == 1)) for t in event_times])
    steps = np.concatenate([[0.0], event_times, [horizon]])
    level = np.concatenate([[1.0], np.cumprod(1 - deaths / at_risk)])
    return float(np.sum(level * np.diff(steps)))


def rmst_pseudo_observations(data: pd.DataFrame, time: str, event: str,
                             horizon: float) -> np.ndarray:
    """One restricted-mean-survival value per patient, from the pooled sample.

    Patient i gets n * RMST(everyone) - (n - 1) * RMST(everyone but i). The
    average over patients equals the pooled RMST, and the values can be used as
    an ordinary outcome in a regression (Andersen and Perme, 2010). Row order
    follows the data.
    """
    t = data[time].to_numpy(dtype=float)
    e = data[event].to_numpy(dtype=int)
    n = len(t)
    whole = _km_rmst(t, e, horizon)
    keep = np.ones(n, dtype=bool)
    out = np.empty(n)
    for i in range(n):
        keep[i] = False
        out[i] = n * whole - (n - 1) * _km_rmst(t[keep], e[keep], horizon)
        keep[i] = True
    return out
