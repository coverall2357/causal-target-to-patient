"""Tests for the survival helpers and the survival plot, on simulated and made-up patients."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from causal_target_to_patient.patient import plotting, survival


def simulate(n=4000, hazard_ratio=0.5, seed=0):
    rng = np.random.default_rng(seed)
    treated = rng.integers(0, 2, n)
    time = rng.exponential(1 / (0.1 * np.where(treated == 1, hazard_ratio, 1.0)))
    censor = rng.uniform(5, 30, n)
    return pd.DataFrame({
        "treated": treated,
        "arm": np.where(treated == 1, "drug", "control"),
        "months": np.minimum(time, censor),
        "died": (time <= censor).astype(int),
    })


def test_hazard_ratio_recovers_the_simulated_effect():
    hr, low, high = survival.hazard_ratio(simulate(), "months", "died", "treated")
    assert hr == pytest.approx(0.5, abs=0.06)
    assert low < hr < high < 1


def test_number_at_risk_counts_follow_up_at_least_as_long():
    data = pd.DataFrame({"months": [1.0, 4.0, 7.0, 7.0], "arm": ["a", "a", "b", "b"]})
    counts = survival.number_at_risk(data, "months", "arm", ["a", "b"], [0, 3, 6])
    assert counts.loc["a"].tolist() == [2, 1, 0]
    assert counts.loc["b"].tolist() == [2, 2, 2]


def test_follow_up_grid_runs_to_the_longest_follow_up():
    data = pd.DataFrame({"months": [1.0, 10.0]})
    assert survival.follow_up_grid(data, "months", step=3.0) == [0.0, 3.0, 6.0, 9.0]


def test_survival_plot_has_curves_and_an_at_risk_table():
    data = simulate(n=300)
    fig = plotting.survival_plot(data, "months", "died", "arm",
                                 {"drug": "Drug", "control": "Control"}, title="t", horizon=12)
    curves, table = fig.axes
    assert len([line for line in curves.lines if len(line.get_xdata()) > 2]) >= 2
    texts = [t.get_text() for t in table.texts]
    assert str((data["arm"] == "drug").sum()) in texts
    assert "Drug" in texts and "Control" in texts
    plt.close(fig)


def test_survival_plot_stops_the_axis_and_table_at_xmax():
    data = simulate(n=300)
    fig = plotting.survival_plot(data, "months", "died", "arm",
                                 {"drug": "Drug", "control": "Control"}, title="t", xmax=12)
    curves, table = fig.axes
    assert curves.get_xlim()[1] < 13
    assert len(list(table.get_xticks())) == 5
    plt.close(fig)


def test_rmst_difference_recovers_the_simulated_truth():
    # exponential survival, rates 0.05 vs 0.10: RMST up to 18 months is 11.87 vs 8.35
    result = survival.rmst_difference(simulate(n=6000), "months", "died", "treated", horizon=18)
    assert result["difference"] == pytest.approx(3.52, abs=0.35)
    assert result["low"] < result["difference"] < result["high"]
    assert result["treated"] > result["control"]


def test_survival_difference_recovers_the_simulated_truth():
    # survival at 12 months: exp(-0.6) = 0.549 vs exp(-1.2) = 0.301
    result = survival.survival_difference(simulate(n=6000), "months", "died", "treated", at=12)
    assert result["difference"] == pytest.approx(0.248, abs=0.04)
    assert result["low"] < result["difference"] < result["high"]


def test_survival_interval_agrees_with_the_cox_effect_direction():
    data = simulate(n=3000)
    assert survival.rmst_difference(data, "months", "died", "treated", 18)["low"] > 0
    assert survival.hazard_ratio(data, "months", "died", "treated")[2] < 1


def test_greenwood_variance_matches_lifelines_interval():
    from lifelines import KaplanMeierFitter
    data = simulate(n=2000)
    fit = KaplanMeierFitter().fit(data["months"], data["died"])
    s, v = survival._survival_and_variance(fit, 12)
    low, high = fit.confidence_interval_survival_function_.loc[:12].iloc[-1]
    assert s - 1.96 * v ** 0.5 == pytest.approx(low, abs=0.01)
    assert s + 1.96 * v ** 0.5 == pytest.approx(high, abs=0.01)


def test_rmst_matches_lifelines_and_a_bootstrap():
    from lifelines import KaplanMeierFitter
    from lifelines.utils import restricted_mean_survival_time
    data = simulate(n=800, seed=3)
    fit = KaplanMeierFitter().fit(data["months"], data["died"])
    rmst, variance = survival._rmst_and_variance(fit, 18)
    assert rmst == pytest.approx(restricted_mean_survival_time(fit, t=18), abs=1e-3)
    rng = np.random.default_rng(1)
    boot = []
    for _ in range(300):
        sample = data.iloc[rng.integers(0, len(data), len(data))]
        boot.append(survival._rmst_and_variance(
            KaplanMeierFitter().fit(sample["months"], sample["died"]), 18)[0])
    assert variance == pytest.approx(np.var(boot, ddof=1), rel=0.25)


def test_pseudo_observations_average_to_the_pooled_rmst_and_match_kaplan_meier():
    from lifelines import KaplanMeierFitter
    from causal_target_to_patient.patient.survival import _km_rmst, rmst_pseudo_observations

    rng = np.random.default_rng(3)
    n = 300
    true = rng.exponential(10, n)
    cens = rng.exponential(25, n)
    frame = pd.DataFrame({"t": np.minimum(true, cens), "e": (true <= cens).astype(int)})
    horizon = 12.0
    pseudo = rmst_pseudo_observations(frame, "t", "e", horizon)
    whole = KaplanMeierFitter().fit(frame["t"], frame["e"])
    from lifelines.utils import restricted_mean_survival_time
    expected = restricted_mean_survival_time(whole, t=horizon)
    assert abs(_km_rmst(frame["t"].to_numpy(), frame["e"].to_numpy(), horizon) - expected) < 1e-9
    assert abs(pseudo.mean() - expected) < 0.05
    assert pseudo.shape == (n,)
