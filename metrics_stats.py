"""Pairwise significance tests of HVR and NIGD+, after ../motsp/metrics_stats.py
(two-sided Wilcoxon tests, Holm correction, effect sizes, win/tie/loss
summaries), adapted so that no run is a replicate. Reads
$RESULTS_DIR/csv/configurations.csv; writes CSV and LaTeX tables and a text
summary to $RESULTS_DIR/stats.

../motsp compares the 30 independent runs of two solvers on each instance
with a rank-sum test. Here four methods are deterministic: their five runs
are one front repeated, and testing them as five observations would be
pseudoreplication. The unit is therefore the configuration value (the
single value, or random's median over its runs, see results_aggregator.py),
and the replicates are instances:

* Per cell (number of objectives m x weight-count level, 20 cells), in
  place of ../motsp's per-instance tables: a signed-rank test paired by
  instance (50, 50, 25 and 5 instances for m = 2..5), Holm-adjusted over the
  10 pairs of the cell.
* Across instances, per group (all, m = 2..5), as in ../motsp: a signed-rank
  test paired by instance on each instance's mean over its five weight
  counts (design levels, not replicates, so averaged rather than taking a
  median), Holm-adjusted over the 10 pairs; the win/tie/loss counts are the
  group's per-cell outcomes.

With 5 instances, an m = 5 cell cannot reach p < 0.05 (the smallest
two-sided exact p is 2 / 2^5 = 0.0625)."""
import csv
import os
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import rankdata, wilcoxon

from study import num_weights, results

order = ["low discrepancy", "random", "grid", "canonical barycentric", "barycentric"]
labels = {"low discrepancy": "Low Discrepancy", "random": "Random", "grid": "Grid",
          "canonical barycentric": "Canonical Barycentric", "barycentric": "Barycentric"}
groups = {"all": [2, 3, 4, 5], "m2": [2], "m3": [3], "m4": [4], "m5": [5]}
pairs = list(combinations(order, 2))

ALPHA = 0.05
OUTCOME_SYMBOLS = {"win": "$+$", "loss": "$-$", "no sig. diff.": "$\\approx$"}


# From ../motsp/metrics_stats.py, unchanged except for signed_rank_test's d.size < 2 guard.
def holm(p_values):
    # Holm (1979) step-down adjusted p-values; NaN (test not run) stays NaN and is left out of the family.
    p = np.asarray(p_values, dtype=float)
    adjusted = np.full(p.size, np.nan)
    tested = np.flatnonzero(~np.isnan(p))
    running = 0.0
    for k, i in enumerate(tested[np.argsort(p[tested], kind="stable")]):
        running = max(running, min(1.0, (tested.size - k) * p[i]))
        adjusted[i] = running
    return adjusted


def signed_rank_test(a, b, maximize):
    # W, two-sided p, and the matched-pairs rank-biserial r (Kerby 2014), positive when a is better.
    d = np.asarray(a, dtype=float) - np.asarray(b, dtype=float)
    d = d if maximize else -d
    # One pair cannot be tested (scipy rejects a lone zero difference), like none.
    if d.size < 2:
        return np.nan, np.nan, np.nan
    # zsplit: ranks of zero differences are split evenly between both sides (Demsar 2006).
    w, p = wilcoxon(d, zero_method="zsplit", alternative="two-sided")
    ranks = rankdata(np.abs(d))
    return w, p, (ranks[d > 0].sum() - ranks[d < 0].sum()) / ranks.sum()


def magnitude(r):
    # Vargha & Delaney (2000) thresholds A12 = 0.56, 0.64, 0.71, on the r = 2 * A12 - 1 scale.
    if np.isnan(r):
        return ""
    r = abs(r)
    return "negligible" if r < 0.12 else "small" if r < 0.28 else "medium" if r < 0.42 else "large"


def outcome(p_holm, effect):
    # effect > 0 means the first algorithm is the better one.
    if not p_holm < ALPHA or effect == 0:
        return "no sig. diff."
    return "win" if effect > 0 else "loss"


def latex_p(p, bold):
    if np.isnan(p):
        return "--"
    if p >= 0.001:
        s = f"{p:.3g}"
    else:
        mantissa, exponent = f"{p:.1e}".split("e")
        s = f"{mantissa}\\times10^{{{int(exponent)}}}"
    return f"$\\mathbf{{{s}}}$" if bold else f"${s}$"


def write_csv(path, header, rows):
    with open(path, "w", newline="") as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(header)
        writer.writerows(rows)


def write_latex(path, caption, label, header, rows, longtable):
    spec = "l" * 3 + "r" * (len(header) - 4) + "c" if longtable else "l" * 2 + "r" * (len(header) - 3) + "c"
    head = " & ".join(header) + " \\\\"
    body = [row if row == "\\midrule" else " & ".join(row) + " \\\\" for row in rows]
    if longtable:
        lines = ["% Requires \\usepackage{booktabs,longtable}",
                 "\\begingroup\\footnotesize",
                 "\\begin{longtable}{" + spec + "}",
                 "\\caption{" + caption + "}\\label{" + label + "}\\\\",
                 "\\toprule", head, "\\midrule", "\\endfirsthead",
                 "\\toprule", head, "\\midrule", "\\endhead",
                 "\\bottomrule", "\\endlastfoot"] + body + ["\\end{longtable}", "\\endgroup"]
    else:
        lines = ["% Requires \\usepackage{booktabs}",
                 "\\begin{table}[htbp]", "\\centering", "\\footnotesize",
                 "\\caption{" + caption + "}", "\\label{" + label + "}",
                 "\\begin{tabular}{" + spec + "}",
                 "\\toprule", head, "\\midrule"] + body + ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    with open(path, "w") as tex_file:
        tex_file.write("\n".join(lines) + "\n")


assert np.allclose(holm([0.01, 0.04, 0.03, 0.005]), [0.03, 0.06, 0.06, 0.02])
assert signed_rank_test([2.0, 3.0, 4.0], [1.0, 1.0, 1.0], True)[2] == 1.0 \
    and signed_rank_test([2.0, 3.0, 4.0], [1.0, 1.0, 1.0], False)[2] == -1.0
assert signed_rank_test([1.0] * 15, [1.0] * 15, True)[1:] == (1.0, 0.0)
assert np.isnan(signed_rank_test([1.0], [1.0], True)).all()
# The m = 5 cells: five instances cannot reach significance.
assert signed_rank_test([2.0, 3.0, 4.0, 5.0, 6.0], [1.0] * 5, True)[1] == 0.0625

out = os.path.join(results, "stats")
os.makedirs(out, exist_ok=True)
configurations = pd.read_csv(os.path.join(results, "csv", "configurations.csv"))
assert not configurations.duplicated(["instance", "method", "num_weights"]).any(), "one value per configuration"
metrics = {"hvr": ("HVR", "higher is better", True), "nigd_plus": ("NIGD$^+$", "lower is better", False)}
legend = ("$+$/$-$: A significantly better/worse than B; $\\approx$: no significant difference. "
          "N/S/M/L: negligible/small/medium/large effect (Vargha and Delaney thresholds on $r = 2\\hat{A}_{12} - 1$).")
text = ["Pairwise significance tests (two-sided Wilcoxon signed-rank, Holm-adjusted, alpha = " + str(ALPHA) + "),",
        "on configuration values: one per instance and weight count; random is the median of its runs."]

for metric, (metric_label, direction, maximize) in metrics.items():
    name = metric_label.replace("$^+$", "+")
    text += ["", "", name + " (" + direction + "), mean +- std over configurations:"]
    for group, ms in groups.items():
        data = configurations[configurations["num_objectives"].isin(ms)]
        if data.empty:
            continue
        text.append(f"  {group}: " + ", ".join(
            f"{labels[method]} {data.loc[data['method'] == method, metric].mean():.4f} +- "
            f"{data.loc[data['method'] == method, metric].std():.4f}" for method in order))

    # Per cell: instances of m objectives at one weight-count level.
    wide = configurations.pivot_table(index=["num_objectives", "level", "instance"], columns="method", values=metric)
    per_cell_rows, per_cell_latex, outcomes = [], [], {}
    for (m, level), cell in wide.groupby(level=["num_objectives", "level"]):
        assert not cell.isna().any().any()
        k = num_weights[m][level - 1]
        tests = [signed_rank_test(cell[a], cell[b], maximize) for a, b in pairs]
        p_holm = holm([p for _, p, _ in tests])
        if per_cell_latex:
            per_cell_latex.append("\\midrule")
        for j, ((a, b), (w, p, r), ph) in enumerate(zip(pairs, tests, p_holm)):
            result = outcome(ph, r)
            outcomes[(m, level, a, b)] = result
            median_a, median_b = cell[a].median(), cell[b].median()
            per_cell_rows.append([m, level, k, len(cell), labels[a], labels[b], median_a, median_b,
                                  w, p, ph, r, magnitude(r), result])
            per_cell_latex.append([f"$m = {m}$, $k = {k}$" if j == 0 else "", labels[a], labels[b],
                                   f"{median_a:#.4g}", f"{median_b:#.4g}", latex_p(p, False), latex_p(ph, ph < ALPHA),
                                   f"{r:.3f} ({magnitude(r)[:1].upper()})", OUTCOME_SYMBOLS[result]])
    write_csv(os.path.join(out, metric + "_per_cell.csv"),
              ["num_objectives", "level", "num_weights", "n_instances", "algorithm_a", "algorithm_b", "median_a",
               "median_b", "W", "p_raw", "p_holm", "r_rb", "magnitude", "outcome"], per_cell_rows)
    write_latex(os.path.join(out, metric + "_per_cell.tex"),
                "Two-sided Wilcoxon signed-rank tests of " + metric_label + " (" + direction + ") per cell "
                "(number of objectives $m$ and weight count $k$), paired by instance: 50, 50, 25 and 5 instances "
                "for $m = 2, \\dots, 5$. One value per configuration: the deterministic methods' single value, "
                "random's median over its runs. $p_{\\mathrm{Holm}}$: Holm-adjusted over the " + str(len(pairs))
                + " pairs of each cell, bold if below " + str(ALPHA) + "; with 5 instances, no $m = 5$ cell can be "
                "significant. Median: over the cell's instances. $r$: matched-pairs rank-biserial correlation, "
                "positive if A is better. " + legend,
                "tab:" + metric + "_per_cell",
                ["Cell", "A", "B", "Median A", "Median B", "$p$", "$p_{\\mathrm{Holm}}$", "$r$", ""],
                per_cell_latex, True)

    # Across instances: each instance's mean over its five weight counts.
    per_instance = configurations.pivot_table(index=["num_objectives", "instance"], columns="method", values=metric,
                                              aggfunc="mean")
    for group, ms in groups.items():
        data = per_instance[per_instance.index.get_level_values("num_objectives").isin(ms)]
        if data.empty:  # a selection without this number of objectives
            continue
        tests = [signed_rank_test(data[a], data[b], maximize) for a, b in pairs]
        p_holm = holm([p for _, p, _ in tests])
        across_rows, across_latex = [], []
        cells = sorted({(m, level) for m, level, _, _ in outcomes if m in ms})
        for (a, b), (w, p, r), ph in zip(pairs, tests, p_holm):
            result = outcome(ph, r)
            wins, ties, losses = ([outcomes[(m, level, a, b)] for m, level in cells].count(o)
                                  for o in ("win", "no sig. diff.", "loss"))
            across_rows.append([labels[a], labels[b], len(data), data[a].median(), data[b].median(),
                                wins, ties, losses, w, p, ph, r, magnitude(r), result])
            across_latex.append([labels[a], labels[b], f"{data[a].median():#.4g}", f"{data[b].median():#.4g}",
                                 f"{wins}/{ties}/{losses}", latex_p(p, False), latex_p(ph, ph < ALPHA),
                                 f"{r:.3f} ({magnitude(r)[:1].upper()})", OUTCOME_SYMBOLS[result]])
        prefix = os.path.join(out, metric + "_" + group + "_across_instances")
        write_csv(prefix + ".csv",
                  ["algorithm_a", "algorithm_b", "n_instances", "median_a", "median_b", "wins", "no_diff", "losses",
                   "W", "p_raw", "p_holm", "r_rb", "magnitude", "outcome"], across_rows)
        scope = "all objective counts" if group == "all" else "$m = " + group[1:] + "$"
        write_latex(prefix + ".tex",
                    "Two-sided Wilcoxon signed-rank tests of " + metric_label + " (" + direction + ") over "
                    + str(len(data)) + " instances, " + scope + ", paired by instance on each instance's mean over "
                    "its five weight counts. Median: median of those means. $+/\\approx/-$: cells (objectives "
                    "$\\times$ weight count) in which A is significantly better/not different/worse (per-cell "
                    "signed-rank tests, Holm-adjusted per cell). $p_{\\mathrm{Holm}}$: Holm-adjusted over the "
                    + str(len(pairs)) + " pairs, bold if below " + str(ALPHA) + ". $r$: matched-pairs rank-biserial "
                    "correlation, positive if A is better. " + legend,
                    "tab:" + metric + "_" + group + "_across_instances",
                    ["A", "B", "Median A", "Median B", "$+/\\approx/-$", "$p$", "$p_{\\mathrm{Holm}}$", "$r$", ""],
                    across_latex, False)
        text += ["", f"{name}, {group} ({len(data)} instances; signed-rank on per-instance means; per-cell +/=/-):"]
        text += [f"  {row[0]} vs {row[1]}: {row[13]} (per-cell {row[5]}/{row[6]}/{row[7]}, p = {row[9]:.3g}, "
                 f"p_holm = {row[10]:.3g}, r = {row[11]:.3f}, {row[12]})" for row in across_rows]

with open(os.path.join(out, "metrics_stats.txt"), "w") as f:
    f.write("\n".join(text) + "\n")
print("\n".join(text))
