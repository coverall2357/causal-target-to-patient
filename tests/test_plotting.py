"""Tests for the shared plotting module."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.collections import PathCollection
from matplotlib.colors import to_rgba

from causal_target_to_patient.patient import plotting

SMD = pd.Series({
    "age": 0.02, "sex_m": -0.04, "smoking_never": 0.13, "smoking_current": -0.05,
    "egfr_positive": 0.01, "kras_missing": 0.06, "baseline_sld": 0.0,
})
GROUPS = {"Demographics": ["age", "sex"], "Disease": ["smoking", "baseline_sld"],
          "Biomarkers": ["egfr", "kras"]}


def _dots(fig):
    return next(c for c in fig.axes[0].collections if isinstance(c, PathCollection))


def test_dots_outside_the_band_are_orange():
    plotting.apply_style()
    fig = plotting.love_plot(SMD, band=0.1, title="t")
    colors = [tuple(c) for c in _dots(fig).get_facecolors()]
    assert colors.count(to_rgba(plotting.ORANGE)) == 1
    assert colors.count(to_rgba(plotting.BLUE)) == len(SMD) - 1
    plt.close(fig)


def test_rows_are_grouped_and_sorted_within_groups():
    fig = plotting.love_plot(SMD, band=0.1, title="t", groups=GROUPS)
    labels = [t.get_text() for t in fig.axes[0].get_yticklabels()]
    assert labels == ["sex_m", "age", "smoking_never", "smoking_current", "baseline_sld",
                      "kras_missing", "egfr_positive"]
    plt.close(fig)


def test_labels_match_the_longest_variable_name():
    assert plotting._variable("prior_therapy_2", ["prior", "prior_therapy"]) == "prior_therapy"
    assert plotting._variable("age", ["age"]) == "age"
    assert plotting._variable("race_asian", ["age"]) is None


def test_ungrouped_rows_go_under_other():
    rows = plotting._layout(SMD, {"Demographics": ["age", "sex"]})
    assert ("header", "Other") in rows
    assert rows[0] == ("header", "Demographics")


def test_rows_of_one_variable_stay_together():
    smd = pd.Series({"race_asian": 0.06, "age": 0.05, "race_white": -0.01, "sex_m": 0.02})
    rows = plotting._layout(smd, {"Demographics": ["age", "sex", "race"]})
    assert [label for kind, label in rows if kind == "row"] == [
        "race_asian", "race_white", "age", "sex_m"]
