"""Plots mean +- standard deviation of hypervolume and runtime against the
number of weight vectors, one panel per instance, and the mean ranks."""
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.ticker import NullLocator

dirname = os.path.dirname(os.path.abspath(__file__))
results = os.path.join(dirname, "results")
plots = os.path.join(dirname, "plots")

methods = ["barycentric", "grid", "low discrepancy", "random"]
labels = {"barycentric": "Barycentric", "grid": "Grid",
          "low discrepancy": "Low discrepancy", "random": "Random"}
# Categorical slots 1-4 of the validated reference palette, in fixed order;
# the marker shape is the secondary encoding for CVD readers and print.
colors = {"barycentric": "#257de0", "grid": "#f47230",
          "low discrepancy": "#00b894", "random": "#f2a600"}
markers = {"barycentric": "o", "grid": "s", "low discrepancy": "^", "random": "D"}
num_weights = [21, 45, 91, 190, 378]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 8,
    "axes.titlesize": 9,
    "axes.titlecolor": "#191919",
    "axes.labelcolor": "#666666",
    "axes.edgecolor": "#c2c2c2",
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "axes.axisbelow": True,
    "grid.color": "#e7e7e7",
    "grid.linewidth": 0.6,
    "xtick.color": "#666666",
    "ytick.color": "#666666",
    "legend.frameon": False,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
})


def save(fig, name):
    os.makedirs(plots, exist_ok=True)
    for extension in ("pdf", "png"):
        fig.savefig(os.path.join(plots, f"{name}.{extension}"), bbox_inches="tight")
    plt.close(fig)


def weight_axis(ax):
    ax.set_xscale("log")
    ax.set_xticks(num_weights, [str(k) for k in num_weights])
    ax.xaxis.set_minor_locator(NullLocator())


def legend(fig, ax):
    handles, texts = ax.get_legend_handles_labels()
    fig.legend(handles, texts, loc="outside upper center", ncols=len(methods))


def small_multiples(summary, metric, ylabel, name, log_y):
    for m, group in summary.groupby("num_objectives"):
        instances = (group[["instance", "num_vertices"]].drop_duplicates()
                     .sort_values(["num_vertices", "instance"])["instance"].tolist())
        ncols = min(5, len(instances))
        nrows = math.ceil(len(instances) / ncols)
        fig, axs = plt.subplots(nrows, ncols, figsize=(1.9 * ncols + 0.6, 1.7 * nrows + 0.6),
                                squeeze=False, layout="constrained")

        for ax, instance in zip(axs.flat, instances):
            data = group[group["instance"] == instance]

            for method in methods:
                d = data[data["method"] == method].sort_values("num_weights")
                ax.errorbar(d["num_weights"], d[f"{metric}_mean"], yerr=d[f"{metric}_std"],
                            color=colors[method], marker=markers[method], markersize=3.5,
                            linewidth=1.0, elinewidth=0.8, capsize=2, label=labels[method])

            weight_axis(ax)

            if log_y:
                ax.set_yscale("log")
            else:
                ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0), useMathText=True)

            ax.set_title(instance)

        for ax in axs.flat[len(instances):]:
            ax.set_axis_off()

        fig.supxlabel("Number of weight vectors", color="#666666", fontsize=8)
        fig.supylabel(ylabel, color="#666666", fontsize=8)
        legend(fig, axs.flat[0])
        save(fig, f"{name}_m{m}")


def mean_ranks(ranks):
    groups = [("2", "Two objectives"), ("3", "Three objectives"), ("all", "All instances")]
    groups = [(g, title) for g, title in groups if g in set(ranks["objectives"].astype(str))]
    fig, axs = plt.subplots(2, len(groups), figsize=(2.4 * len(groups) + 0.6, 4.0),
                            squeeze=False, sharey=True, layout="constrained")

    for col, (group, title) in enumerate(groups):
        data = ranks[ranks["objectives"].astype(str) == group]

        for row, (metric, ylabel) in enumerate([("hypervolume_rank", "Mean HV rank"),
                                                 ("time_rank", "Mean runtime rank")]):
            ax = axs[row][col]

            for method in methods:
                d = data[data["method"] == method].sort_values("num_weights")
                ax.plot(d["num_weights"], d[metric], color=colors[method],
                        marker=markers[method], markersize=3.5, linewidth=1.0,
                        label=labels[method])

            weight_axis(ax)
            ax.set_ylim(4.3, 0.7)
            ax.set_yticks([1, 2, 3, 4])

            if row == 0:
                ax.set_title(f"{title} (n = {data['num_instances'].max()})")
            if col == 0:
                ax.set_ylabel(f"{ylabel}\n(1 = best)")

    fig.supxlabel("Number of weight vectors", color="#666666", fontsize=8)
    legend(fig, axs[0][0])
    save(fig, "mean_ranks")


summary = pd.read_csv(os.path.join(results, "summary.csv"))
ranks = pd.read_csv(os.path.join(results, "ranks.csv"))

small_multiples(summary, "hypervolume", "Hypervolume (mean ± std)", "hypervolume", log_y=False)
small_multiples(summary, "time", "Runtime in seconds (mean ± std, log scale)", "runtime", log_y=True)
mean_ranks(ranks)

print(f"Plots written to {plots}")
