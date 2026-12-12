"""Joins the per-instance hypervolume CSVs of runner.py into the study's tables,
under $RESULTS_DIR/csv.

Normalized hypervolume is the raw hypervolume divided by the largest raw
hypervolume observed on the same instance (any method, weight count, run or
snapshot), so it lies in (0, 1] and is comparable across instances. Raw
hypervolume is kept in every table."""
import os

import pandas as pd

from study import instances, methods, num_snapshots, num_weights, results, seeds

out = os.path.join(results, "csv")
os.makedirs(out, exist_ok=True)

# Only the selection of runner.py: other instances or seeds in RESULTS_DIR are
# left out.
snapshots = pd.concat((pd.read_csv(os.path.join(results, "hypervolume", instance + ".csv"))
                       for instance in instances), ignore_index=True)
snapshots = snapshots.rename(columns={"num_weights": "snapshot_num_weights"})

# A run file is <results>/fronts/<instance>/<method>_<k>_<seed>.txt, where the
# method has "_" for " ".
names = snapshots["file"].map(os.path.basename).str.removesuffix(".txt").str.rsplit("_", n=2, expand=True)
snapshots["instance"] = snapshots["file"].map(lambda f: os.path.basename(os.path.dirname(f)))
snapshots["method"] = pd.Categorical(names[0].str.replace("_", " "), categories=methods, ordered=True)
snapshots["num_weights"] = names[1].astype(int)
snapshots["seed"] = names[2].astype(int)
letters = snapshots["instance"].str[3:].str.rstrip("0123456789")
snapshots["num_objectives"] = letters.str.len()
snapshots["num_vertices"] = snapshots["instance"].str[3:].str.lstrip("ABCDE").astype(int)
snapshots["level"] = [num_weights[m].index(k) + 1 for m, k in zip(snapshots["num_objectives"], snapshots["num_weights"])]
snapshots = snapshots[snapshots["seed"].isin(seeds)].copy()
snapshots["normalized_hypervolume"] = (snapshots["hypervolume"]
                                       / snapshots.groupby("instance")["hypervolume"].transform("max"))

keys = ["instance", "num_objectives", "num_vertices", "method", "num_weights", "level"]
run_keys = keys + ["seed"]
counts = snapshots.groupby(run_keys, observed=True)["snapshot"].agg(["count", "min", "max"])
assert (counts["count"] == num_snapshots).all() and (counts["min"] == 0).all() \
    and (counts["max"] == num_snapshots - 1).all(), "every run needs its 5 snapshots"
assert (snapshots["hypervolume"] > 0).all() and (snapshots["normalized_hypervolume"] <= 1).all()
assert len(counts) == len(instances) * len(methods) * len(num_weights[2]) * len(seeds), \
    "every selected instance, method, weight count and seed needs one run"

columns = run_keys + ["snapshot", "snapshot_num_weights", "time_seconds", "num_nondominated",
                      "hypervolume", "normalized_hypervolume"]
snapshots = snapshots[columns].sort_values(["num_vertices", "num_objectives", "instance", "level", "method",
                                            "seed", "snapshot"])
snapshots.to_csv(os.path.join(out, "snapshots.csv"), index=False)

runs = snapshots[snapshots["snapshot"] == num_snapshots - 1].drop(columns=["snapshot", "snapshot_num_weights"])
assert (runs["time_seconds"] > 0).all()
runs.to_csv(os.path.join(out, "runs.csv"), index=False)

# Sample standard deviation (ddof = 1), as in ../motsp.
summary = runs.groupby(keys, observed=True).agg(
    num_runs=("seed", "count"),
    hypervolume_mean=("hypervolume", "mean"),
    hypervolume_std=("hypervolume", "std"),
    normalized_hypervolume_mean=("normalized_hypervolume", "mean"),
    normalized_hypervolume_std=("normalized_hypervolume", "std"),
    time_mean=("time_seconds", "mean"),
    time_std=("time_seconds", "std"),
    num_nondominated_mean=("num_nondominated", "mean"),
    num_nondominated_std=("num_nondominated", "std"),
).reset_index()
summary.to_csv(os.path.join(out, "summary.csv"), index=False)

# Wide tables: the four methods side by side at each instance and weight count.
for metric, filename in [("hypervolume", "hv_table.csv"), ("time", "time_table.csv")]:
    wide = summary.pivot(index=keys[:3] + ["num_weights", "level"], columns="method",
                         values=[f"{metric}_mean", f"{metric}_std"])
    wide = wide[[(f"{metric}_{stat}", method) for method in methods for stat in ("mean", "std")]]
    wide.columns = [f"{method}_{column.rsplit('_', 1)[1]}" for column, method in wide.columns]
    wide.reset_index().to_csv(os.path.join(out, filename), index=False)

# Mean rank across instances at each weight-count level (1 = best; ties share
# the average rank): highest mean hypervolume, lowest mean runtime.
ranked = summary.copy()
by_level = ranked.groupby(["instance", "level"])
ranked["hypervolume_rank"] = by_level["hypervolume_mean"].rank(ascending=False, method="average")
ranked["time_rank"] = by_level["time_mean"].rank(ascending=True, method="average")
ranked["objectives"] = ranked["num_objectives"].astype(str)
ranks = (pd.concat([ranked, ranked.assign(objectives="all")])
         .groupby(["objectives", "level", "method"], observed=True)
         .agg(num_instances=("instance", "count"),
              hypervolume_rank=("hypervolume_rank", "mean"),
              time_rank=("time_rank", "mean"))
         .reset_index())
ranks.to_csv(os.path.join(out, "ranks.csv"), index=False)

rows = []
for instance in instances:
    with open(os.path.join(results, "hypervolume", instance + "_reference_point.txt")) as f:
        values = [float(x) for x in f.read().split()]
    rows.append({"instance": instance, **{f"r{i + 1}": value for i, value in enumerate(values)}})
pd.DataFrame(rows).to_csv(os.path.join(out, "reference_points.csv"), index=False)

(snapshots.groupby("instance")["hypervolume"].max().rename("max_hypervolume").reset_index()
 .to_csv(os.path.join(out, "normalization.csv"), index=False))

print(f"{len(runs)} runs, {len(snapshots)} snapshots aggregated into {out}")
