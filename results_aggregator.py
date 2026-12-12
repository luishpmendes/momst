"""Joins the runtimes and hypervolumes of run.sh into the study's CSV tables."""
import glob
import os

import pandas as pd

dirname = os.path.dirname(os.path.abspath(__file__))
results = os.path.join(dirname, "results")
methods = ["barycentric", "grid", "low discrepancy", "random"]

runtime = pd.read_csv(os.path.join(results, "runtime.csv"))
hypervolume = pd.concat(
    pd.read_csv(f) for f in sorted(glob.glob(os.path.join(results, "hypervolume", "*.csv"))))
runs = runtime.merge(hypervolume, on="pareto", how="inner", validate="one_to_one")
assert len(runs) == len(runtime) == len(hypervolume), "every run needs exactly one hypervolume"


def shape(instance):
    """(num_objectives, num_vertices) from the first line of the instance file."""
    with open(os.path.join(dirname, "instances", instance + ".txt")) as f:
        return tuple(int(x) for x in f.readline().split())


shapes = {instance: shape(instance) for instance in runs["instance"].unique()}
runs["num_objectives"] = runs["instance"].map(lambda instance: shapes[instance][0])
runs["num_vertices"] = runs["instance"].map(lambda instance: shapes[instance][1])
runs["method"] = pd.Categorical(runs["method"], categories=methods, ordered=True)

keys = ["instance", "num_objectives", "num_vertices", "method", "num_weights"]
runs = runs[keys + ["seed", "num_nondominated", "hypervolume", "time_seconds"]]
runs = runs.sort_values(["num_objectives", "num_vertices", "instance", "num_weights", "method", "seed"])
runs.to_csv(os.path.join(results, "runs.csv"), index=False)

# Sample standard deviation (ddof = 1), as in ../motsp.
summary = runs.groupby(keys, observed=True).agg(
    num_runs=("seed", "count"),
    hypervolume_mean=("hypervolume", "mean"),
    hypervolume_std=("hypervolume", "std"),
    time_mean=("time_seconds", "mean"),
    time_std=("time_seconds", "std"),
    num_nondominated_mean=("num_nondominated", "mean"),
    num_nondominated_std=("num_nondominated", "std"),
).reset_index()
summary.to_csv(os.path.join(results, "summary.csv"), index=False)

# Wide tables: the four methods side by side at each instance and weight count.
for metric, filename in [("hypervolume", "hv_table.csv"), ("time", "time_table.csv")]:
    wide = summary.pivot(index=keys[:3] + ["num_weights"], columns="method",
                         values=[f"{metric}_mean", f"{metric}_std"])
    wide = wide[[(f"{metric}_{stat}", method) for method in methods for stat in ("mean", "std")]]
    wide.columns = [f"{method}_{column.rsplit('_', 1)[1]}" for column, method in wide.columns]
    wide.reset_index().to_csv(os.path.join(results, filename), index=False)

# Mean rank across instances at each weight count (1 = best; ties share the
# average rank): highest mean hypervolume, lowest mean runtime.
ranked = summary.copy()
by_count = ranked.groupby(["instance", "num_weights"])
ranked["hypervolume_rank"] = by_count["hypervolume_mean"].rank(ascending=False, method="average")
ranked["time_rank"] = by_count["time_mean"].rank(ascending=True, method="average")
ranked["objectives"] = ranked["num_objectives"].astype(str)
ranks = (pd.concat([ranked, ranked.assign(objectives="all")])
         .groupby(["objectives", "num_weights", "method"], observed=True)
         .agg(num_instances=("instance", "count"),
              hypervolume_rank=("hypervolume_rank", "mean"),
              time_rank=("time_rank", "mean"))
         .reset_index())
ranks.to_csv(os.path.join(results, "ranks.csv"), index=False)

rows = []
for filename in sorted(glob.glob(os.path.join(results, "hypervolume", "*_reference_point.txt"))):
    with open(filename) as f:
        values = [float(x) for x in f.read().split()]
    rows.append({"instance": os.path.basename(filename).removesuffix("_reference_point.txt"),
                 **{f"r{i + 1}": value for i, value in enumerate(values)}})
pd.DataFrame(rows).to_csv(os.path.join(results, "reference_points.csv"), index=False)

print(f"{len(runs)} runs aggregated into {results}")
