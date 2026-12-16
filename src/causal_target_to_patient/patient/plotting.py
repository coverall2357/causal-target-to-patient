"""Shared plot style and plot functions for the patient analyses.

Plots are drawn with matplotlib. Each function takes data and returns a figure,
so a notebook calls it in one line and any plotting package could replace it
later by changing this file only.

Colors come from the standard categorical palette: blue for the ordinary case
and orange for what needs a second look.
"""

import math

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.ticker import FuncFormatter, MultipleLocator

BLUE = "#257de0"
ORANGE = "#f47230"
INK = "#191919"
MUTED = "#666666"
BAND = "#eeeeee"
STEM = "#d9d9d9"


def apply_style() -> None:
    """Set fonts, sizes and axes for every plot; call once at the top of a notebook."""
    plt.rcParams.update({
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.dpi": 200,
        "font.size": 9,
        "text.color": INK,
        "axes.labelcolor": MUTED,
        "axes.labelsize": 9,
        "axes.edgecolor": MUTED,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "xtick.color": MUTED,
        "ytick.color": INK,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
    })
    try:
        from matplotlib_inline.backend_inline import set_matplotlib_formats
        set_matplotlib_formats("retina")
    except ImportError:
        pass


def _variable(label: str, variables: list[str]) -> str | None:
    """The variable a row label belongs to, e.g. 'smoking_never' -> 'smoking'."""
    matches = [v for v in variables if label == v or label.startswith(v + "_")]
    return max(matches, key=len) if matches else None


def _layout(smd: pd.Series, groups: dict[str, list[str]] | None):
    """Rows from top to bottom: ('header', text) or ('row', label).

    Within a group, the rows of one variable stay together; variables and the rows
    within them are ordered by size of difference, largest first.
    """
    size = smd.abs()
    if not groups:
        return [("row", label) for label in size.sort_values(ascending=False).index]
    variables = [v for members in groups.values() for v in members]
    by_group: dict[str, dict[str, list[str]]] = {name: {} for name in groups}
    by_group["Other"] = {}
    for label in smd.index:
        variable = _variable(label, variables)
        group = next((g for g, members in groups.items() if variable in members), "Other")
        by_group[group].setdefault(variable or label, []).append(label)
    rows = []
    for name, by_variable in by_group.items():
        if not by_variable:
            continue
        rows.append(("header", name))
        for labels in sorted(by_variable.values(), key=lambda ls: -size[ls].max()):
            rows.extend(("row", label) for label in sorted(labels, key=lambda l: -size[l]))
    return rows


def love_plot(smd: pd.Series, band: float, title: str, subtitle: str | None = None,
              groups: dict[str, list[str]] | None = None):
    """Covariate balance as a dot plot: one row per covariate, difference on the x-axis.

    smd: standardized mean difference per covariate, indexed by label.
    band: half-width of the shaded 'balanced' band; dots beyond it turn orange.
    groups: optional {group name: [variable names]}; rows are grouped under faint
        headers, matching a label like 'smoking_never' to the variable 'smoking'.
    """
    smd = smd.dropna()
    rows = _layout(smd, groups)
    limit = max(0.2, math.ceil(1.15 * smd.abs().max() / 0.1) * 0.1)
    top = 0.95 if subtitle else 0.6
    height = 0.24 * len(rows) + 1.0 + top
    fig, ax = plt.subplots(figsize=(6.2, height))

    ax.axvspan(-band, band, color=BAND, zorder=0)
    ax.axvline(0, color=MUTED, lw=0.8, zorder=1)
    ax.text(0, 0.9, f"within ±{band:g}", ha="center", va="center", fontsize=7.5, color=MUTED,
            bbox={"facecolor": BAND, "edgecolor": "none", "pad": 1.5}, zorder=4)

    ys, values, tick_ys, tick_labels = [], [], [], []
    for i, (kind, text) in enumerate(rows):
        y = -i
        if kind == "header":
            ax.text(-limit, y, text.upper(), ha="left", va="center", fontsize=7.5,
                    fontweight="bold", color=MUTED)
        else:
            ys.append(y)
            values.append(smd[text])
            tick_ys.append(y)
            tick_labels.append(text)

    values = pd.Series(values)
    outside = values.abs() > band
    ax.hlines(ys, 0, values, color=STEM, lw=1, zorder=2)
    ax.scatter(values, ys, s=34, color=[ORANGE if o else BLUE for o in outside],
               edgecolors="white", linewidths=0.8, zorder=3)

    ax.set_yticks(tick_ys, tick_labels)
    ax.set_ylim(-len(rows) + 0.4, 1.4)
    ax.set_xlim(-limit, limit)
    ax.xaxis.set_major_locator(MultipleLocator(0.1))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{round(v, 2):g}"))
    ax.set_xlabel("standardized mean difference")
    fig.tight_layout(rect=(0, 0, 1, 1 - top / height))
    fig.text(0.015, 1 - 0.12 / height, title, fontsize=11, fontweight="bold", va="top")
    if subtitle:
        fig.text(0.015, 1 - 0.42 / height, subtitle, fontsize=8.5, color=MUTED, va="top")
    return fig
