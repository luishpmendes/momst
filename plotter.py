"""Plots normalized hypervolume (raw HV over the largest HV observed on the same
instance, see results_aggregator.py) in ../motsp's style: a raincloud of the
final fronts, and HV against the number of weights, vertices and objectives
and against elapsed runtime (snapshots), one curve per method with a
mean +- standard deviation band (clipped to [0, 1]). Output: $RESULTS_DIR/plots/*.{png,pdf}."""
import os
from functools import partial

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import ptitprince as pt
import seaborn as sns
from matplotlib.ticker import FormatStrFormatter, NullLocator

from study import methods, num_weights, results

plots = os.path.join(results, "plots")
os.makedirs(plots, exist_ok=True)

labels = ["Barycentric", "Grid", "Low Discrepancy", "Random"]
# ../motsp/plotter_definitions.py: its first colours and markers.
colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"]
markers = [(i + 3, 2, 0) for i in range(len(methods))]
ylabel = "Normalized Hypervolume"

runs = pd.read_csv(os.path.join(results, "csv", "runs.csv"))
snapshots = pd.read_csv(os.path.join(results, "csv", "snapshots.csv"))


def add_right_axis_stats(ax, data_lists, decimals):
    """Mean +- sample standard deviation of each row on the right axis, as in
    ../motsp/plotter_definitions.py."""
    labels = []
    for data in data_lists:
        arr = np.array(data, dtype=float)
        mean = np.nanmean(arr) if arr.size else float("nan")
        std = np.nanstd(arr, ddof=1) if arr.size > 1 else 0.0
        labels.append(f"{mean:.{decimals}f} ± {std:.{decimals}f}")
    ax_right = ax.twinx()
    ax_right.set_ylim(ax.get_ylim())
    ax_right.set_yticks(list(range(len(data_lists))))
    ax_right.set_yticklabels(labels, fontsize="large")
    ax_right.tick_params(axis="y", which="both", length=0)
    ax_right.grid(False)


def save(name):
    for extension in ("png", "pdf"):
        plt.savefig(os.path.join(plots, f"{name}.{extension}"), bbox_inches="tight", format=extension)
    plt.close()


def style(xlabel):
    plt.xlabel(xlabel, fontsize="large")
    plt.ylabel(ylabel, fontsize="large")
    plt.tick_params(axis="both", which="both", labelsize="large")
    plt.grid(alpha=0.5, color="gray", linestyle="dashed", linewidth=0.5, which="both")


def finish(name):
    plt.yscale("function", functions=(partial(np.power, 10.0), np.log10))
    plt.legend(fontsize="large", loc="best")
    plt.gca().yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    plt.gca().yaxis.set_minor_formatter(FormatStrFormatter("%.2f"))
    plt.tight_layout()
    save(name)


def band(stat):
    """mean +- std, clipped to [0, 1]: normalized HV cannot leave that range."""
    return np.clip(stat["mean"] - stat["std"], 0, 1), np.clip(stat["mean"] + stat["std"], 0, 1)


def curves(data, x, xs, xlabel, name, log_x=False, ticklabels=None):
    """Mean +- std of the normalized HV of data against column x, per method;
    bands first, then lines, as in ../motsp/plotter_hvr.py."""
    plt.figure()
    style(xlabel)
    stats = [data[data["method"] == method].groupby(x)["normalized_hypervolume"].agg(["mean", "std"]).reindex(xs)
             for method in methods]
    for i, stat in enumerate(stats):
        plt.fill_between(xs, *band(stat), color=colors[i], alpha=0.25)
    for i, stat in enumerate(stats):
        plt.plot(xs, stat["mean"], label=labels[i], marker=markers[i], color=colors[i], alpha=0.80)
    if log_x:
        plt.xscale("log")
    plt.xticks(xs, ticklabels or [str(v) for v in xs], fontsize="large")
    plt.gca().xaxis.set_minor_locator(NullLocator())
    finish(name)


# 1. Raincloud of the final fronts: every instance, weight count and run.
data = [runs.loc[runs["method"] == method, "normalized_hypervolume"].to_numpy() for method in methods]
plt.figure(figsize=(11, 6))
plt.xlabel(ylabel, fontsize="large")
plt.tick_params(axis="x", which="both", labelsize="large")
plt.grid(alpha=0.5, color="gray", linestyle="dashed", linewidth=0.5, which="both")
# ptitprince ignores the palette of list data and colours the violins from the colour cycle.
with sns.color_palette(colors):
    pt.half_violinplot(data=data, palette=colors, orient="h", width=0.6, cut=0.0, inner=None)
sns.stripplot(data=data, palette=colors, orient="h", size=2, zorder=0)
sns.boxplot(data=data, orient="h", width=0.20, color="black", zorder=10, showcaps=True,
            boxprops={"facecolor": "none", "zorder": 10}, showfliers=True,
            whiskerprops={"linewidth": 2, "zorder": 10}, flierprops={"markersize": 2})
plt.yticks(ticks=list(range(len(methods))), labels=labels, fontsize="large")
add_right_axis_stats(plt.gca(), data, 4)
plt.tight_layout()
save("hv_raincloud")

# 2. Against the number of weights: the five counts of each number of objectives.
curves(runs, "level", [1, 2, 3, 4, 5], "Number of Weights (m ≤ 3 / m = 4 / m = 5)", "hv_per_num_weights",
       ticklabels=[f"{num_weights[3][j]}\n{num_weights[4][j]}\n{num_weights[5][j]}" for j in range(5)])

# 3. Against the number of vertices.
curves(runs, "num_vertices", sorted(runs["num_vertices"].unique()), "Number of Vertices", "hv_per_num_vertices",
       log_x=True)

# 4. Against the number of objectives.
curves(runs, "num_objectives", sorted(runs["num_objectives"].unique()), "Number of Objectives",
       "hv_per_num_objectives")

# 5. Against elapsed runtime: at each snapshot index, the mean elapsed time and
# the mean +- std normalized HV over every run, as in
# ../motsp/plotter_hvr_snapshots.py.
plt.figure()
style("Elapsed Time (s)")
stats = [snapshots[snapshots["method"] == method].groupby("snapshot")
         .agg(time=("time_seconds", "mean"), mean=("normalized_hypervolume", "mean"),
              std=("normalized_hypervolume", "std")) for method in methods]
for i, stat in enumerate(stats):
    plt.fill_between(stat["time"], *band(stat), color=colors[i], alpha=0.25)
for i, stat in enumerate(stats):
    plt.plot(stat["time"], stat["mean"], label=labels[i], marker=markers[i], color=colors[i], alpha=0.80)
plt.xscale("log")
finish("hv_per_runtime")

print(f"Plots written to {plots}")
