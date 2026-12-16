"""Plots the hypervolume ratio (HVR) and the normalized modified inverted
generational distance (NIGD+), see results_aggregator.py, from
configuration values: one per instance and weight count (random: the median
of its runs). Output: $RESULTS_DIR/plots/*.{png,pdf}.

* <indicator>_raincloud: the final fronts per method in ../motsp's
  ptitprince style, with mean +- std on the right axis.
* <indicator>_mean_<axis>: mean with vertical +-1 std error bars, in the
  style of commit 4a46f00's plotter.py.
* <indicator>_median_<axis>: median with a shaded interquartile range, in
  ../motsp's style (plotter_hvr.py, plotter_hvr_snapshots.py).

The axes are the number of weights (the actual counts, every number of
objectives pooled), vertices and objectives, and the elapsed time (the mean
time at each snapshot index)."""
import os
import statistics
from functools import partial

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import ptitprince as pt
import seaborn as sns
from matplotlib.ticker import FormatStrFormatter, NullLocator

from study import results

plots = os.path.join(results, "plots")
os.makedirs(plots, exist_ok=True)

order = ["low discrepancy", "random", "grid", "canonical barycentric", "barycentric"]
labels = {"low discrepancy": "Low Discrepancy", "random": "Random", "grid": "Grid",
          "canonical barycentric": "Canonical Barycentric", "barycentric": "Barycentric"}
# Five OKLab lightness levels (0.44-0.78), so the methods stay apart in grayscale
# and photocopies; every pair is also apart under protanopia and deuteranopia.
colors = {"low discrepancy": "#8b2938", "random": "#bd6922", "grid": "#53d29e",
          "canonical barycentric": "#4ba3ea", "barycentric": "#2062cc"}
indicators = {"hvr": "Hypervolume Ratio", "nigd_plus": "Normalized Modified Inverted Generational Distance"}
# Axis labels: the full NIGD+ name is too long for a line plot's y axis.
short = {"hvr": "HVR", "nigd_plus": "NIGD$^+$"}
axes = {"num_weights": ("Number of Weights", True), "num_vertices": ("Number of Vertices", True),
        "num_objectives": ("Number of Objectives", False), "runtime": ("Elapsed Time (s)", True)}

configurations = pd.read_csv(os.path.join(results, "csv", "configurations.csv"))
configuration_snapshots = pd.read_csv(os.path.join(results, "csv", "configuration_snapshots.csv"))

# Commit 4a46f00's plotter.py: its rcParams, errorbar arguments and markers.
mean_style = {
    "font.family": "sans-serif", "font.size": 8, "axes.titlesize": 9, "axes.titlecolor": "#191919",
    "axes.labelcolor": "#666666", "axes.edgecolor": "#c2c2c2", "axes.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "axes.axisbelow": True,
    "grid.color": "#e7e7e7", "grid.linewidth": 0.6, "xtick.color": "#666666", "ytick.color": "#666666",
    "legend.frameon": False, "savefig.dpi": 300, "pdf.fonttype": 42,
}
mean_markers = {"barycentric": "o", "canonical barycentric": "v", "grid": "s", "low discrepancy": "^", "random": "D"}


def save(fig, name):
    for extension in ("png", "pdf"):
        fig.savefig(os.path.join(plots, f"{name}.{extension}"), bbox_inches="tight")
    plt.close(fig)


def add_right_axis_stats(ax, data_lists, decimals):
    """Mean +- sample standard deviation of each row on the right axis, as in
    ../motsp/plotter_definitions.py."""
    texts = []
    for data in data_lists:
        arr = np.array(data, dtype=float)
        mean = np.nanmean(arr) if arr.size else float("nan")
        std = np.nanstd(arr, ddof=1) if arr.size > 1 else 0.0
        texts.append(f"{mean:.{decimals}f} ± {std:.{decimals}f}")
    ax_right = ax.twinx()
    ax_right.set_ylim(ax.get_ylim())
    ax_right.set_yticks(list(range(len(data_lists))))
    ax_right.set_yticklabels(texts, fontsize="large")
    ax_right.tick_params(axis="y", which="both", length=0)
    ax_right.grid(False)


def series(indicator, axis):
    """Per method, the x values and the configuration values at each x."""
    out = {}
    for method in order:
        if axis == "runtime":
            data = configuration_snapshots[configuration_snapshots["method"] == method].groupby("snapshot")
            x = data["time_seconds"].mean().to_numpy()
        else:
            data = configurations[configurations["method"] == method].groupby(axis)
            x = np.array(list(data.groups), dtype=float)
        out[method] = (x, [group[indicator].to_numpy() for _, group in data])
    return out


def weight_ticks(ax, min_gap):
    """Every weight count as a tick; a count closer than min_gap decades to the
    next labelled one, going down, keeps an unlabelled tick."""
    ks = sorted(configurations["num_weights"].unique())
    shown = []
    for k in reversed(ks):
        if not shown or np.log10(shown[-1] / k) >= min_gap:
            shown.append(k)
    ax.set_xticks(ks, [str(k) if k in shown else "" for k in ks], rotation=90)
    ax.xaxis.set_minor_locator(NullLocator())


def raincloud(indicator):
    data = [configurations.loc[configurations["method"] == method, indicator].to_numpy() for method in order]
    palette = [colors[method] for method in order]
    plt.figure(figsize=(11, 6))
    plt.xlabel(indicators[indicator], fontsize="large")
    plt.tick_params(axis="x", which="both", labelsize="large")
    plt.grid(alpha=0.5, color="gray", linestyle="dashed", linewidth=0.5, which="both")
    # ptitprince ignores the palette of list data and colours the violins from the colour cycle.
    # No edge and no desaturation: the violins wear the palette's exact colours, without dark outlines.
    with sns.color_palette(palette):
        pt.half_violinplot(data=data, palette=palette, orient="h", width=0.6, cut=0.0, inner=None,
                           linewidth=0, saturation=1)
    sns.stripplot(data=data, palette=palette, orient="h", size=2, zorder=0)
    sns.boxplot(data=data, orient="h", width=0.20, color="black", zorder=10, showcaps=True,
                boxprops={"facecolor": "none", "zorder": 10}, showfliers=True,
                whiskerprops={"linewidth": 2, "zorder": 10}, flierprops={"markersize": 2})
    plt.yticks(ticks=list(range(len(order))), labels=[labels[method] for method in order], fontsize="large")
    add_right_axis_stats(plt.gca(), data, 4)
    plt.tight_layout()
    save(plt.gcf(), f"{indicator}_raincloud")


def mean_plot(indicator, axis):
    xlabel, log_x = axes[axis]
    with plt.rc_context(mean_style):
        fig, ax = plt.subplots(figsize=(4.2, 3.2), layout="constrained")
        for i, (method, (x, values)) in enumerate(series(indicator, axis).items()):
            # A small dodge keeps the methods' bars apart.
            shift = (len(order) - 1) / 2 - i
            xs = x * 10 ** (0.006 * shift) if log_x else x + 0.05 * shift
            ax.errorbar(xs, [v.mean() for v in values], yerr=[v.std(ddof=1) for v in values],
                        color=colors[method], marker=mean_markers[method], markersize=3.5, linewidth=1.0,
                        elinewidth=0.8, capsize=2, label=labels[method])
        if log_x:
            ax.set_xscale("log")
        if axis == "num_weights":
            weight_ticks(ax, 0.05)
        elif axis != "runtime":
            ax.set_xticks(x, [str(int(v)) for v in x])
            ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xlabel(xlabel)
        ax.set_ylabel(f"{short[indicator]} (mean ± std)")
        handles, texts = ax.get_legend_handles_labels()
        fig.legend(handles, texts, loc="outside upper center", ncols=len(order))
        save(fig, f"{indicator}_mean_{axis}")


def median_plot(indicator, axis):
    xlabel, log_x = axes[axis]
    plt.figure()
    plt.xlabel(xlabel, fontsize="large")
    plt.ylabel(indicators[indicator] if indicator == "hvr" else short[indicator], fontsize="large")
    plt.tick_params(axis="both", which="both", labelsize="large")
    plt.grid(alpha=0.5, color="gray", linestyle="dashed", linewidth=0.5, which="both")
    data = series(indicator, axis)
    # statistics.quantiles: ../motsp's quartiles ("exclusive" method).
    # A one-value group is its own quartiles (Python < 3.13 rejects it).
    quartiles = {method: np.array([statistics.quantiles(v) if len(v) > 1 else [v[0]] * 3 for v in values])
                 for method, (_, values) in data.items()}
    for method, (x, _) in data.items():
        plt.fill_between(x, quartiles[method][:, 0], quartiles[method][:, 2], color=colors[method], alpha=0.25)
    for i, (method, (x, _)) in enumerate(data.items()):
        # Opaque, so each line keeps its palette lightness in grayscale.
        plt.plot(x, quartiles[method][:, 1], label=labels[method], marker=(i + 3, 2, 0), color=colors[method])
    ax = plt.gca()
    if log_x:
        plt.xscale("log")
    if axis == "num_weights":
        weight_ticks(ax, 0.05)
    elif axis == "runtime":
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    else:
        plt.xticks(x, [str(int(v)) for v in x])
        ax.xaxis.set_minor_locator(NullLocator())
    if indicator == "hvr":
        plt.yscale("function", functions=(partial(np.power, 10.0), np.log10))
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.yaxis.set_minor_formatter(FormatStrFormatter("%.2f"))
    else:
        plt.yscale("log")
    plt.legend(fontsize="large", loc="best")
    plt.tight_layout()
    save(plt.gcf(), f"{indicator}_median_{axis}")


for indicator in indicators:
    raincloud(indicator)
    for axis in axes:
        mean_plot(indicator, axis)
        median_plot(indicator, axis)

print(f"Plots written to {plots}")
