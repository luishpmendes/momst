# momst
Multi-Objective Minimum Spanning Tree: a comparison of pagmo's weight generators
used as weighted-sum scalarizations.

The study asks which `pagmo::decomposition_weights` method (`"barycentric"`, `"grid"`,
`"low discrepancy"` or `"random"`) gives the best weighted-sum front for the same number of
weight vectors, and at what runtime. It covers 130 instances with 2–5 objectives and 100–2000
vertices. Each weight vector is solved exactly with Kruskal's algorithm. Methods are compared only
on raw hypervolume (HV, higher is better) and runtime (lower is better), at equal weight counts.
Each run also records five cumulative snapshots of its front, so HV can be followed against
elapsed time. The layout, scripts and plot style follow [`../motsp`](../motsp).

## Findings

These come from the full study: 13,000 runs (5 per configuration), 6 h 58 min wall time on
4 cores, 27.7 h of solver time, all in `results/csv/`. Unless stated otherwise, the HV is the
normalized HV of the final front. A *configuration* is instance × $k$, with HV averaged over its
5 runs. There are 650 configurations: 250 each for $m$ = 2 and 3, 125 for $m = 4$ and 25 for
$m = 5$. No configuration had a tie for the best method.

| method | mean ± std | median | min | best configurations ($m$ = 2 / 3 / 4 / 5) |
|---|---|---|---|---|
| low discrepancy | **0.954 ± 0.076** | 0.989 | 0.495 | 3 / 143 / 125 / 21 |
| random | 0.945 ± 0.082 | 0.982 | 0.413 | 0 / 0 / 0 / 4 |
| grid | 0.910 ± 0.176 | 0.988 | 0.020 | 213 / 107 / 0 / 0 |
| barycentric | 0.902 ± 0.117 | 0.946 | 0.427 | 34 / 0 / 0 / 0 |

* **The number of objectives decides the ranking.**

  | m | barycentric | grid | low discrepancy | random |
  |---|---|---|---|---|
  | 2 | 0.9969 | **0.9970** | 0.9966 | 0.9942 |
  | 3 | 0.9078 | 0.9498 | **0.9597** | 0.9467 |
  | 4 | 0.7598 | 0.7476 | **0.8861** | 0.8735 |
  | 5 | 0.6121 | 0.4565 | **0.8004** | 0.7879 |

  * With 2 objectives the methods are within 0.3% of each other. Grid has the best HV on 213
    of 250 configurations.
  * Random is last at $m = 2$ because its weights cluster: it finds fewer distinct trees, for
    example 271 against 313–317 for the others at $k = 378$.
  * From 3 objectives on, low discrepancy has the best mean.
* **Grid needs many weights when $m$ is large.**
  * At $m = 5$, $k = 15$ ($H = 2$), the grid holds only the 5 vertices and the 10 edge midpoints
    of the simplex. Each weight then puts its mass on at most 2 of the 5 objectives, giving a normalized HV
    of 0.051, against 0.533 for low discrepancy.
  * At $m = 4$, $k = 20$ it scores 0.375 against 0.745.
  * Grid passes barycentric only from $k = 84$ ($m = 4$) and $k = 210$ ($m = 5$), and stays
    behind low discrepancy and random at every $k$ for $m \ge 4$.
  * At $m = 3$ it is the best method at the two largest counts (0.988 and 1.000).
  * Its spread over instances is the widest of the four methods (std 0.176, min 0.020).
* **Barycentric gains least from more weights.** Between levels 1 and 5:

  | method | $m = 3$ | $m = 5$ |
  |---|---|---|
  | barycentric | 0.826 → 0.965 | 0.445 → 0.754 |
  | low discrepancy | 0.900 → 0.999 | 0.533 → 1.000 |

  At level 5 barycentric is last for every $m \ge 3$.
* **More weights always help** every method at every $m$ (see `hv_per_num_weights`).
  * Low discrepancy leads at every count for $m \ge 4$, except $m = 5$, $k = 210$, where
    random edges it out: 0.951 against 0.948.
* **The number of vertices barely matters.** From $n = 100$ to $2000$, the means move by less
  than 0.02:

  | method | $n = 100$ | $n = 2000$ |
  |---|---|---|
  | low discrepancy | 0.949 | 0.959 |
  | random | 0.940 | 0.952 |
  | barycentric | 0.900 | 0.907 |
  | grid | 0.920 | 0.904 |

  The ranking is the same at every $n$, except that grid drops below barycentric at $n = 2000$.
* **Grid's early snapshots are poor.** Its lexicographic order makes every prefix cover one corner
  of the simplex.

  | snapshot | grid | other three methods |
  |---|---|---|
  | 3rd (for example 4 of 21 weights) | 0.30 | 0.69–0.77 |
  | 4th | 0.62 | 0.85–0.90 |

  * Grid catches up only at the last snapshot, so it should not be stopped early.
  * Pooled over all instances, low discrepancy has the highest mean HV at the 2nd–5th
    snapshots. At $m = 2$ it ties with barycentric (0.963 and 0.957 at the 3rd).
  * The first snapshot is a single weight for every method, with a mean HV of 0.048.
* **Runtime is set by $n$, not by the method.**
  * One Kruskal call takes 0.23, 1.04, 8.3, 45 and 218 ms at $n$ = 100, 200, 500, 1000 and 2000.
    That is 4.6–5.4× per doubling of $n$, a little above the ≈4.4× that sorting $n(n-1)/2$
    edges predicts.
  * Within the same instance, count and seed, each method is within 8% of the mean of the
    four. Random is the fastest at every $n$, 1–4% below that mean.
  * Grid is the slowest at $m = 5$ (+7%).
  * The cause of these small gaps was not investigated.

## Problem

An instance is a complete graph $G = (V, E)$ with $m$ edge-cost functions
$c_i : E \to \mathbb{Z}_{\ge 0}$. A spanning tree $T$ has objective vector
$f(T) = (\sum_{e \in T} c_1(e), \ldots, \sum_{e \in T} c_m(e))$, and every objective is
minimized. The set of Pareto-optimal trees can be exponentially large, and computing it is hard
(Hamacher & Ruhe 1994; Ehrgott 2005). A weighted sum $\lambda \cdot f$ with $\lambda$ on the
simplex is a single-objective MST, solvable exactly in $O(|E| \log |E|)$. Sweeping $\lambda$
therefore yields an inexpensive approximation of the front.

## Instances

There are 130 instances: $n \in \{100, 200, 500, 1000, 2000\}$ times every combination of 2–5 of
the coordinate sets A–E (10 pairs, 10 triples, 5 quadruples and 1 quintuple per size). Objective
$i$ of `kroXY…n` uses the coordinates of the $i$-th set. Edge costs follow TSPLIB `EUC_2D`
(Reinelt 1991): $\mathrm{nint}(\sqrt{dx^2 + dy^2})$ with $\mathrm{nint}(x) = \lfloor x + 0.5 \rfloor$.

| n | A | B | C | D | E |
|---|---|---|---|---|---|
| 100 | TSPLIB | TSPLIB | TSPLIB | TSPLIB | TSPLIB |
| 200 | TSPLIB | TSPLIB | motsp | motsp | generated |
| 500 | Lust | Lust | motsp | motsp | generated |
| 1000 | Lust | Lust | motsp | motsp | generated |
| 2000 | motsp | motsp | motsp | motsp | generated |

* **Inputs** are in `instances/`:
  * TSPLIB's kroA–E100 and kroA/B200 (Krolak, Felts and Nelson).
  * Lust's kroA/B500 and kroA/B1000.
  * The variants that `../motsp/instance_generator.sh` generated ("motsp" in the table). They are
    copied from `../motsp/instances`, so every instance shared with motsp is the same.
* **Generated**: `instance_generator.sh` creates kroE200, kroE500, kroE1000 and kroE2000 in
  `results/instances/tsp/`. It uses motsp's generator, copied verbatim as
  `src/exec/instance_generator_exec.cpp`, with motsp's settings: uniform integer coordinates in
  [0, 4000] × [0, 2000]. The seeds are 271828182, 314159265, 161803398 and 141421356.
* **Why motsp's variants are copied rather than regenerated.** Regenerating them here with
  motsp's seeds reproduces 7 of the 10 files byte for byte. kroC500, kroD500 and kroC1000 differ
  by ±1 in a few coordinates, because `std::uniform_int_distribution` is implementation-defined
  and this toolchain's libstdc++ (GCC 15.2) maps the generator's output differently from the one
  motsp used. For the same reason, the kroE files are reproducible only with a comparable
  standard library. They are kept in `results/instances/tsp/`, which git tracks.
* **Combined instances**: `instance_parser.sh` writes the 130 instances to
  `results/instances/<name>.txt`, in motsp's format: `m n`, then one line per vertex with `x y`
  for each objective. The parser rejects any file that is not `EUC_2D`, has non-consecutive node
  ids, or whose `DIMENSION` differs from the other files. The 24 instances that
  `../motsp/instances` also contains are byte-identical to it.

## Method

**Weights.** `pagmo::decomposition_weights(m, k, method, rng)` comes from pagmo 2.20.0, built
from branch `feature/new-decomposition` of
[luishpmendes/pagmo2](https://github.com/luishpmendes/pagmo2/tree/feature/new-decomposition)
(commit `bb36a3d6`; upstream PR [esa/pagmo2#655](https://github.com/esa/pagmo2/pull/655)). That
PR adds `"barycentric"`: a deterministic recursive barycentric subdivision of the simplex that
extends Algorithm 1 of Cid et al. (2023). `"grid"` is the uniform simplex lattice,
`"low discrepancy"` maps a Halton sequence onto the simplex, and `"random"` samples it uniformly.
`"barycentric"`, `"low discrepancy"` and `"random"` emit the $m$ canonical weights first.
`"grid"` emits its lattice in lexicographic order, from $(0,\dots,0,1)$ to $(1,0,\dots,0)$. Only
`"random"` uses `rng`, a `std::mt19937` seeded per run.

**Weight counts.** Every method uses the same five counts (levels 1–5). `"grid"` needs
$k = \binom{H+m-1}{m-1}$:

| m | counts | H |
|---|---|---|
| 2, 3 | 21, 45, 91, 190, 378 | 5, 8, 12, 18, 26 (any $k$ works for $m = 2$) |
| 4 | 20, 35, 84, 165, 364 | 3, 4, 6, 8, 11 |
| 5 | 15, 35, 70, 210, 330 | 2, 3, 4, 6, 7 |

**Weighted-sum MST.** `momst::kruskal` is MST-KRUSKAL from CLRS 3e §23.2 (p. 631). It uses the
disjoint-set forest of §21.3 (p. 571), with union by rank and path compression. The loop stops
once $n-1$ edges are accepted. Edges are sorted by the strict total order
$(\lambda \cdot c(e),\ \sum_i c_i(e),\ e)$.

* **Why the middle key.** Greedy over a lexicographic key is optimal on a matroid for
  $\lambda + \varepsilon \mathbf{1}$, whose components are all positive. Every returned tree is
  therefore Pareto-optimal, including for weights with zero components, and the result is
  deterministic.
* **Why the first key is exact.** It is computed as $2^S \lambda \cdot c(e)$ in `__int128`, with
  $S = 125 - \lfloor \log_2 \max c \rfloor$ ($S = 113$ here). This is exact because the costs are
  integers and $\lambda \cdot c \le \max c$. A floating-point sum splits real ties by rounding,
  so the middle key never applies to them. The brute-force test showed the effect with five
  objectives: grid weight $(0, \tfrac56, 0, 0, \tfrac16)$ produced a weakly dominated tree. The
  exact key fixed it at no runtime cost.

**Snapshots.** `momst::solve` records five cumulative snapshots per run. Snapshot $j$ is taken
after the first $s_j$ weights. The schedule follows motsp's geometric iteration recurrence
(`../motsp/src/solver/nsga2/nsga2_solver.cpp`): $s_0 = 1$, then
$s_j = \mathrm{round}(s_{j-1} \cdot (k / s_{j-1})^{1/(5-j)})$, kept strictly increasing, so
$s_4 = k$. Snapshots are therefore denser early: $k = 15$ gives 1, 2, 4, 8, 15; $k = 21$ gives 1,
2, 4, 9, 21; and $k = 378$ gives 1, 4, 18, 82, 378. The schedule starts at 1, not at motsp's
iteration 0, because a front of no trees is empty.

* The snapshot front is the distinct nondominated objective vectors of those trees.
* Its time is the solver time elapsed when its last tree is found. The clock starts before weight
  generation.
* The last snapshot is the run's final front. Its time, taken after the final nondominated
  filtering, is the run's runtime.
* The earlier snapshot fronts are built after the clock stops. Snapshot work, file output and HV
  are therefore never solver time.

## Performance measures

* **Hypervolume.** Raw HV from `pagmo::hypervolume` (minimization), against one reference point
  per instance. That point is $1.1 \times$ the componentwise maximum over every snapshot of every
  run of the instance: 4 methods × 5 counts × 5 runs × 5 snapshots = 500 fronts. It is common to
  all methods, runs, counts and snapshots (`results/csv/reference_points.csv`).
* **Normalized HV** is used for aggregation across instances: raw HV divided by the largest raw
  HV observed on the same instance (any method, count, run or snapshot; listed in
  `results/csv/normalization.csv`). It lies in (0, 1], and 1 is the best front found on that
  instance. Raw HV is kept in every CSV.
* **Runtime.** This is the last snapshot's elapsed time. It covers weight generation, one Kruskal
  call per weight and the final nondominated filtering. Reading the instance, snapshot work,
  writing files and HV are excluded.

`num_nondominated`, the size of each front, is reported for context only. It is not a
performance measure.

## Protocol

* There are 5 runs per configuration (instance × method × $k$): 130 × 4 × 5 × 5 =
  **13,000 runs** and 65,000 snapshots. The seeds are the first 5 of `../motsp/run.sh`. All methods
  receive the same seed, and only `"random"` uses it.
* `runner.py` executes the runs with **4 workers**. Each worker is pinned with `taskset` to its own
  physical core (CPUs 0–3; logical CPUs $i$ and $i + 8$ are siblings on the study machine).
* A job is one (instance, $k$, seed). Its four methods run back to back on the job's core, in an
  order rotated by the run index, so the methods share conditions. Jobs are queued largest first.
* Concurrent runs share the L3 cache and memory bandwidth. Absolute times are therefore higher
  than in a serial run, while comparisons between methods remain fair.
* Results are reported as the mean and sample standard deviation (ddof = 1, as in `../motsp`).

**Resumability.** Every step skips finished work, so `./run.sh` can be interrupted and rerun:

* Instance files that exist are kept.
* A run file is written under a temporary name and renamed once complete, and a run whose file
  exists is skipped. To redo a run, delete its file.
* An instance's HV is recomputed only when its CSV or reference point is missing, older than one
  of its run files, or covering other runs.
* The aggregation and the plots are rebuilt every time, from the selected instances and seeds only.

## Reproducing

Dependencies. The `Makefile` hardcodes these prefixes:

* **pagmo** from branch `feature/new-decomposition`, installed to `/opt/pagmo`. Upstream pagmo has
  no `"barycentric"` method.

  ```bash
  git clone -b feature/new-decomposition https://github.com/luishpmendes/pagmo2.git
  cmake -S pagmo2 -B pagmo2/build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/opt/pagmo -DCMAKE_PREFIX_PATH=/opt/boost
  cmake --build pagmo2/build -j"$(nproc)"
  sudo cmake --install pagmo2/build
  ```

  Check with `nm -DC /opt/pagmo/lib/libpagmo.so | grep barycentric_weights`, which must print a
  symbol.
* **Boost** headers at `/opt/boost/include`: the Boost that pagmo was built against.
* **TBB**, `taskset` (util-linux) and a C++17 compiler with `__int128` (`g++`).
* **Python 3** with `venv`. `run.sh` installs `requirements.txt` (pandas, matplotlib, seaborn,
  ptitprince) into `.venv`.

Everything, from the instances to the plots, runs from the repository root with:

```bash
./run.sh
```

Environment variables:
* `RESULTS_DIR` (default `results`).
* `INSTANCES`: space-separated names; default all 130.
* `NUM_RUNS`: default 5.
* `WORKERS`: default 4.

The smoke test used before the full run:

```bash
RESULTS_DIR=results/smoke INSTANCES="kroAB100 kroABC100 kroABCD100 kroABCDE100 kroABCDE200" NUM_RUNS=2 ./run.sh
```

The steps are:
1. `make execs`
2. `./instance_generator.sh`
3. `./instance_parser.sh`
4. `make tests` (always runs; `INSTANCES_DIR` defaults to `results/instances`)
5. `runner.py`
6. `results_aggregator.py`
7. `plotter.py`

`study.py` holds the configuration that the Python scripts share. A bare `make` builds and tests;
it does not clean. One run can be reproduced on its own with:

```bash
./bin/exec/weighted_sum_solver_exec --instance results/instances/kroABC500.txt --method "low discrepancy" --num-weights 91 --seed 829249666 --snapshots run.txt
```

The reported results were produced on an Intel Core i7-11700KF (8 cores), Linux 7.0.0, g++
15.2.0 (`-O3`), Boost 1.92, oneTBB 2022.3, Python 3.14.4 and pandas 3.1.2. The CPU governor was
left at `powersave` (intel_pstate). Fronts and HV are exactly reproducible. Runtimes depend on the
machine and the load.

## Layout of `results/`

| Path | Content |
|---|---|
| `instances/tsp/kroE*.tsp` | The generated TSPLIB variants |
| `instances/<instance>.txt` | The 130 instances |
| `fronts/<instance>/<method>_<k>_<seed>.txt` | One run: 5 blocks of `num_weights time_seconds num_points`, then that many points |
| `hypervolume/<instance>.csv` | `file,snapshot,num_weights,time_seconds,num_nondominated,hypervolume`, one row per run and snapshot |
| `hypervolume/<instance>_reference_point.txt` | The instance's reference point |
| `csv/snapshots.csv` | Every snapshot: `instance,num_objectives,num_vertices,method,num_weights,level,seed,snapshot,snapshot_num_weights,time_seconds,num_nondominated,hypervolume,normalized_hypervolume` |
| `csv/runs.csv` | The final snapshot of every run (same columns, without the snapshot ones) |
| `csv/summary.csv` | Mean and std of raw HV, normalized HV, time and front size per instance × method × $k$ |
| `csv/hv_table.csv`, `csv/time_table.csv` | The four methods side by side per instance and $k$ |
| `csv/ranks.csv` | Mean rank (1 = best) over instances per level and method, for $m$ = 2, 3, 4, 5 and all; ties share the average rank |
| `csv/reference_points.csv`, `csv/normalization.csv` | Reference points and normalization maxima |
| `plots/*.{png,pdf}` | The five plots below |
| `logs/run.log`, `logs/runner.log` | Pipeline output, and one line per run with its core and runtime |
| `smoke/` | The smoke test, with the same layout |

Git ignores `fronts/`, `hypervolume/`, `logs/` and `smoke/`, which are large and reproducible.

## Plots

All five plots are in motsp's style (colours, markers, dashed grid, its $10^y$ y-scale) and use
normalized HV:

1. `hv_raincloud`: the final fronts of every instance, count and run, per method. It is drawn as
   a half violin, strip and box plot, with mean ± std on the right axis.
2. `hv_per_num_weights`: HV against the weight-count level. Each tick lists the counts for
   $m \le 3$, $m = 4$ and $m = 5$.
3. `hv_per_num_vertices`: HV against $n$ (log axis).
4. `hv_per_num_objectives`: HV against $m$.
5. `hv_per_runtime`: one point per snapshot index, at the mean elapsed time (log axis) and the
   mean normalized HV over every run.

Plots 2–5 draw one curve per method, with a mean ± std band. The bands are clipped to [0, 1],
the range normalized HV can take. ../motsp draws interquartile bands instead.

## Validation

* `instance_test` loads all 130 instances and checks $m$, $n$, $|E|$, that `is_valid` holds
  (integer costs bounded by `max_cost`), and two EUC_2D spot checks.
* `weighted_sum_solver_test`:
  * The CLRS Figure 23.1 MST weighs 37.
  * A large-cost triangle checks that the exact key scales down instead of overflowing.
  * Brute force for $m$ = 2–5, on 10 random 6-vertex instances each, with ties frequent. All 1,296
    spanning trees come from Prüfer sequences.
    * For every method, the study's counts and every weight, the Kruskal tree must reach
      $\min_T \lambda \cdot f(T)$ and must not be dominated by any tree.
    * Every snapshot must follow the schedule, with non-decreasing times, and must equal the
      distinct trees found so far.
  * Nondominated filtering is checked on hand-made sets, and the weights for all $m$ and counts.
  * Runs are deterministic, and only `"random"` depends on the seed.
  * The snapshot schedule is checked for exact values, for every $k$ from 5 to 400, and for its
    edge cases.
* `hypervolume_test` checks hand-computed volumes in 2D–5D and the $1.1 \times$ max reference
  point.
* The smoke test runs the whole pipeline on 5 instances ($m$ = 2–5). The resume checks: a rerun
  executes 0 runs. Deleting 2 run files and leaving a stale `.tmp` reruns exactly those 2, with
  identical HV. A deleted reference point is recomputed.
* A Codex review of the whole change found three issues, all fixed and checked:
  * The aggregation ignored the instance and seed selection.
  * A cost bound in the exact key rejected valid large-coordinate instances.
  * The HV skip check did not cover the reference-point file.

## Limitations

* **Only supported trees are reachable.** A weighted sum only finds Pareto-optimal trees on the
  boundary of the convex hull of the attainable set. Nonsupported trees, which are in general
  numerous for the MOMST (Hamacher & Ruhe 1994; Ehrgott 2005), are missed for every choice of
  weights. The fronts are inner approximations, and normalized HV compares methods with the best
  front found, not with the true Pareto front.
* **Many weights map to one tree**, and even weights do not give evenly spread points.
* **Aggregates mix different instance sets.** The aggregated curves pool unequal groups: 50
  instances each for $m$ = 2 and 3, 25 for $m = 4$, 5 for $m = 5$. In the runtime plot, the mean
  times are dominated by the 2000-vertex instances. The per-instance tables (`csv/summary.csv`,
  `csv/hv_table.csv`) hold the unpooled numbers.
* **Five runs.** The standard deviations are coarse estimates. The three deterministic methods
  repeat the same front in every run, so their HV has no variance, and their runs only sample
  timing noise.
* **Parallel timing.** Four concurrent runs share cache and memory bandwidth, so absolute
  runtimes are inflated and somewhat noisier than in a serial run.
* **HV depends on its reference point and scale.** Raw HV is comparable only within one instance.

## References

* Cid, L. M., San Felice, M. C., Hokama, P. H. D. B. (2023). Uma Abordagem Multiobjetivo para o
  Problema do Escalonamento de Médicos. *Anais do XXIII SBCAS*, 372–383.
  doi:10.5753/sbcas.2023.230040
* Cormen, T. H., Leiserson, C. E., Rivest, R. L., Stein, C. (2009). *Introduction to
  Algorithms*, 3rd ed. MIT Press. §21.3 and §23.2.
* Ehrgott, M. (2005). *Multicriteria Optimization*, 2nd ed. Springer.
* Hamacher, H. W., Ruhe, G. (1994). On spanning tree problems with multiple objectives. *Ann.
  Oper. Res.* 52:209–230.
* Reinelt, G. (1991). TSPLIB — A traveling salesman problem library. *ORSA J. Comput.*
  3(4):376–384.
