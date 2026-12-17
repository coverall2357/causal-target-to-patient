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
