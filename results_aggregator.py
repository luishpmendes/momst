"""Joins the per-instance indicator CSVs of indicators.py into the study's
tables, under $RESULTS_DIR/csv.

The indicators follow ../motsp: the hypervolume ratio HVR = HV(A, r) /
HV(R, r) (higher is better) and the normalized modified inverted
generational distance NIGD+ = IGD+(R, A) / IGD+(R, {r}) (lower is better),
where R is the instance's reference front and r its primal bound.

The unit of analysis is the configuration (instance x weight count): the
deterministic methods repeat one front in every run, so their five runs are
one observation, not five; "random" is summarized by the median of its runs,
as ../motsp summarizes runs. Run-level tables are kept as well."""
import os

import pandas as pd

from study import instances, methods, num_snapshots, num_weights, results, seeds

out = os.path.join(results, "csv")
os.makedirs(out, exist_ok=True)
indicators = {"hvr": False, "nigd_plus": True}  # name: lower is better

# Only the selection of indicators.py: other instances or seeds in
# RESULTS_DIR are left out.
snapshots = pd.concat((pd.read_csv(os.path.join(results, "indicators", instance + ".csv"))
                       for instance in instances), ignore_index=True)
snapshots = snapshots.rename(columns={"num_weights": "snapshot_num_weights"})

# A run file is <results>/fronts/<instance>/<method>_<k>_<seed>.txt, where the
# method has "_" for " ".
names = snapshots["file"].map(os.path.basename).str.removesuffix(".txt").str.rsplit("_", n=2, expand=True)
snapshots["instance"] = snapshots["file"].map(lambda f: os.path.basename(os.path.dirname(f)))
snapshots["method"] = pd.Categorical(names[0].str.replace("_", " "), categories=methods, ordered=True)
snapshots["num_weights"] = names[1].astype(int)
snapshots["seed"] = names[2].astype(int)
snapshots["num_objectives"] = snapshots["instance"].str[3:].str.rstrip("0123456789").str.len()
snapshots["num_vertices"] = snapshots["instance"].str[3:].str.lstrip("ABCDE").astype(int)
snapshots["level"] = [num_weights[m].index(k) + 1 for m, k in zip(snapshots["num_objectives"], snapshots["num_weights"])]
snapshots = snapshots[snapshots["seed"].isin(seeds)].copy()

keys = ["instance", "num_objectives", "num_vertices", "method", "num_weights", "level"]
run_keys = keys + ["seed"]
counts = snapshots.groupby(run_keys, observed=True)["snapshot"].agg(["count", "min", "max"])
assert (counts["count"] == num_snapshots).all() and (counts["min"] == 0).all() \
    and (counts["max"] == num_snapshots - 1).all(), "every run needs its 5 snapshots"
assert len(counts) == len(instances) * len(methods) * len(num_weights[2]) * len(seeds), \
    "every selected instance, method, weight count and seed needs one run"
assert (snapshots["time_seconds"] > 0).all() and (snapshots["hvr"] >= 0).all() and (snapshots["nigd_plus"] >= 0).all()

# The reference front of each instance: r, its normalizers and its size.
rows = []
for instance in instances:
    with open(os.path.join(results, "indicators", instance + "_reference.txt")) as f:
        fields = {line.split()[0]: line.split()[1:] for line in f if line.strip()}
    point = [float(x) for x in fields["reference_point"]]
    rows.append({"instance": instance, "num_objectives": len(point),
                 **{f"r{i + 1}": x for i, x in enumerate(point)},
                 "reference_hypervolume": float(fields["reference_hypervolume"][0]),
                 "reference_igd_plus": float(fields["reference_igd_plus"][0]),
                 "num_nondominated": int(fields["num_nondominated"][0]),
                 "num_retained": int(fields["num_retained"][0])})
reference = pd.DataFrame(rows)
reference["truncated"] = reference["num_nondominated"] > reference["num_retained"]
assert (reference["num_retained"] == reference["num_nondominated"].clip(upper=500)).all()
reference.to_csv(os.path.join(out, "reference_fronts.csv"), index=False)

# Without truncation, R is the whole nondominated union, so no front beats it;
# NIGD+ = 0 means the front contains R, so its HVR is at least 1.
untruncated = snapshots["instance"].isin(reference.loc[~reference["truncated"], "instance"])
assert (snapshots.loc[untruncated, "hvr"] <= 1 + 1e-12).all()
assert (snapshots.loc[snapshots["nigd_plus"] == 0, "hvr"] >= 1 - 1e-12).all()

columns = run_keys + ["snapshot", "snapshot_num_weights", "time_seconds", "num_nondominated",
                      "hypervolume", "hvr", "nigd_plus"]
snapshots = snapshots[columns].sort_values(["num_vertices", "num_objectives", "instance", "level", "method",
                                            "seed", "snapshot"])
snapshots.to_csv(os.path.join(out, "snapshots.csv"), index=False)
runs = snapshots[snapshots["snapshot"] == num_snapshots - 1].drop(columns=["snapshot", "snapshot_num_weights"])
runs.to_csv(os.path.join(out, "runs.csv"), index=False)

# The deterministic methods' runs are copies of one another, timing aside.
deterministic = snapshots[snapshots["method"] != "random"]
assert (deterministic.groupby(keys + ["snapshot"], observed=True)[["hvr", "nigd_plus", "num_nondominated"]]
        .nunique() == 1).all().all(), "a deterministic method gave different fronts across runs"
# For two objectives the complementary simplex is the canonical one, so the
# two barycentric variants generate the same weights and fronts.
pair = snapshots[(snapshots["num_objectives"] == 2)
                 & snapshots["method"].isin(["barycentric", "canonical barycentric"])]
assert (pair.groupby(["instance", "num_weights", "seed", "snapshot"])[["hvr", "nigd_plus", "num_nondominated"]]
        .nunique() == 1).all().all(), "the barycentric variants differ for m = 2"

# One observation per configuration (and snapshot): the median over runs,
# which for the deterministic methods is their single value; time is the
# mean over runs. Random's run spread is kept alongside.
configuration_snapshots = snapshots.groupby(keys + ["snapshot"], observed=True).agg(
    num_runs=("seed", "count"),
    snapshot_num_weights=("snapshot_num_weights", "first"),
    time_seconds=("time_seconds", "mean"),
    num_nondominated=("num_nondominated", "median"),
    hvr=("hvr", "median"),
    nigd_plus=("nigd_plus", "median"),
    hvr_run_mean=("hvr", "mean"),
    hvr_run_std=("hvr", "std"),
    nigd_plus_run_mean=("nigd_plus", "mean"),
    nigd_plus_run_std=("nigd_plus", "std"),
).reset_index()
configuration_snapshots.to_csv(os.path.join(out, "configuration_snapshots.csv"), index=False)
configurations = (configuration_snapshots[configuration_snapshots["snapshot"] == num_snapshots - 1]
                  .drop(columns=["snapshot", "snapshot_num_weights"]))
assert len(configurations) == len(instances) * len(methods) * len(num_weights[2])
configurations.to_csv(os.path.join(out, "configurations.csv"), index=False)

# ../motsp/results_aggregator.py's tables: mean, sample std and rank (1 =
# best, ties share the lowest) per method, overall and per group, here over
# configurations.
for indicator, lower in indicators.items():
    for suffix, by in [("", []), ("_by_vertices", ["num_vertices"]), ("_by_objectives", ["num_objectives"]),
                       ("_by_weights", ["num_weights"])]:
        stats = configurations.groupby(by + ["method"], observed=True)[indicator].agg(["mean", "std"]).reset_index()
        ranking = stats.groupby(by)["mean"] if by else stats["mean"]
        stats["rank"] = ranking.rank(method="min", ascending=lower)
        stats.to_csv(os.path.join(out, f"{indicator}{suffix}_stats.csv"), index=False)

print(f"{len(runs)} runs, {len(snapshots)} snapshots and {len(configurations)} configurations aggregated into "
      f"{out}; {int(reference['truncated'].sum())} of {len(reference)} reference fronts truncated to 500, "
      f"{int((snapshots['hvr'] > 1).sum())} snapshots with HVR > 1")
