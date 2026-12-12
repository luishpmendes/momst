# momst
Multi-Objective Minimum Spanning Tree: a comparison of pagmo's weight generators
used as weighted-sum scalarizations.

The study asks which `pagmo::decomposition_weights` method (`"barycentric"`, `"grid"`,
`"low discrepancy"` or `"random"`) gives the best weighted-sum front for the same number of
weight vectors, and at what runtime. It covers 130 instances with 2–5 objectives and 100–2000
vertices. Each weight vector is solved exactly with Kruskal's algorithm. Methods are compared at
equal weight counts on ../motsp's two indicators, both measured against one reference front per
instance:
* the hypervolume ratio (HVR, higher is better);
* the normalized modified inverted generational distance (NIGD+, lower is better).

They are also compared on runtime (lower is better). Each run records five cumulative snapshots
of its front, so both indicators can be followed against elapsed time. The layout, scripts,
statistics and plot style follow [`../motsp`](../motsp).

## Findings

These come from the full study: 13,000 runs (5 per configuration), 6 h 58 min wall time on 4 cores
and 27.7 h of solver time. The analysis, a later and separate step, reads only the saved runs.
Tables are in `results/csv/` and the tests in `results/stats/`.

A *configuration* is instance × weight count $k$; there are 650. Its value is the deterministic
method's single value, or random's median over its 5 runs (see *Statistical analysis*). Means are
over configurations, of the final fronts.

| method | HVR, mean ± std | NIGD+, mean ± std |
|---|---|---|
| low discrepancy | 0.9830 ± 0.0289 | **0.0065 ± 0.0079** |
| random | 0.9809 ± 0.0304 | 0.0074 ± 0.0085 |
| grid | **0.9838 ± 0.0362** | 0.0107 ± 0.0176 |
| barycentric | 0.9562 ± 0.0597 | 0.0098 ± 0.0108 |

* **The two indicators disagree about grid.** Over the 130 instances (signed-rank tests on
  per-instance means, Holm-adjusted, every comparison significant):

  | indicator | ranking | effect sizes $r$ |
  |---|---|---|
  | HVR | grid > low discrepancy > random > barycentric | grid over low discrepancy and random: 0.85; the other pairs: 0.70–1.00 |
  | NIGD+ | low discrepancy > random > grid > barycentric | random over grid: 0.36; grid over barycentric: 0.29; the others: 0.70–1.00 |

  * The reference point is the primal bound, far from the front. HV then rewards the extreme
    trees, which carry the large boxes that reach towards it.
  * Grid's lattice holds every boundary weight (weights with zero components), so it finds those
    extremes.
  * NIGD+ instead measures how closely a front covers every point of the reference front, the
    interior included.
* **Low discrepancy beats random on both indicators.**
  * Across instances it wins for all 130 instances and for $m$ = 2, 3 and 4 separately, with
    $r = 1.00$: it is better on every instance.
  * Per cell, it wins 14 of the 15 testable cells on HVR (the exception is $m = 4$, $k = 35$:
    $p_{\mathrm{Holm}} = 0.22$) and all 15 on NIGD+. The 5 cells with $m = 5$ cannot be
    significant.
* **The number of objectives decides the ranking:**

  | m | HVR (mean) | NIGD+ (mean) |
  |---|---|---|
  | 2 | grid 0.9996, LD 0.9995, bary 0.9995, random 0.9991 | grid, LD, bary 0.0007; random 0.0011 |
  | 3 | grid 0.9908, LD 0.9884, random 0.9852, bary 0.9683 | LD 0.0060, random 0.0074, grid 0.0078, bary 0.0101 |
  | 4 | grid 0.9579, LD 0.9541, random 0.9508, bary 0.8827 | LD 0.0154, random 0.0164, bary 0.0225, grid 0.0264 |
  | 5 | LD 0.9084, random 0.9052, grid 0.8864, bary 0.7701 | LD 0.0254, random 0.0265, bary 0.0338, grid 0.0607 |

  * At $m = 2$ the methods differ only in the fourth decimal of HVR. Even so, grid and
    barycentric beat low discrepancy and random on every instance on HVR, and on all but at
    most one instance on NIGD+ ($r \le -0.995$).
  * From $m = 3$ on, barycentric has the lowest median HVR in every cell except $m = 5$,
    $k = 15$, where grid is lower.
  * At $m = 4$ grid is last on NIGD+, behind barycentric ($r = -0.74$).
  * At $m = 5$, with 5 instances, no test can reach significance. Low discrepancy has the best
    mean on both indicators, and on their per-instance means all 5 instances agree on the
    direction of every pair. Per cell, random beats it on HVR at $k = 210$ and 330.
* **Grid needs many weights when $m$ is large.**
  * At $m = 5$, $k = 15$ ($H = 2$), its weights are only the simplex's vertices and edge
    midpoints. Its median NIGD+ is 0.132, against 0.043 for low discrepancy; its median HVR is
    0.698 against 0.815.
  * It overtakes on HVR from $k = 210$ ($m = 5$, 0.973 against 0.958) and $k = 35$ ($m = 4$).
* **The number of vertices barely matters.** From $n = 100$ to $2000$:
  * HVR rises slightly for every method, for example 0.980 → 0.986 for low discrepancy.
  * NIGD+ falls for every method except grid (low discrepancy 0.0076 → 0.0055; grid stays at
    about 0.0105).
  * The HVR ranking is the same at every $n$. On NIGD+, barycentric passes grid from
    $n = 500$ on.
* **Low discrepancy is the best anytime method; grid's early snapshots are poor.** Median HVR
  and NIGD+ at the 5 snapshots (pooled over every configuration):

  | method | HVR | NIGD+ |
  |---|---|---|
  | low discrepancy | 0.383, 0.815, 0.962, 0.986, 0.996 | 0.251, 0.153, 0.0179, 0.00679, 0.00329 |
  | random | 0.383, 0.764, 0.953, 0.983, 0.995 | 0.251, 0.153, 0.0262, 0.00975, 0.00381 |
  | barycentric | 0.383, 0.742, 0.940, 0.962, 0.980 | 0.251, 0.157, 0.0245, 0.0115, 0.00612 |
  | grid | 0.386, 0.561, 0.615, 0.869, 0.998 | 0.250, 0.177, 0.151, 0.0449, 0.00334 |

  * Grid emits its lattice in lexicographic order, so every prefix covers one corner of the
    simplex. It catches up only at the last snapshot.
  * The first snapshot is one canonical weight for every method.
* **Reference fronts.** The nondominated union of an instance holds 209–3290 distinct points.
  * It exceeds 500, and is crowding-truncated, on 112 of the 130 instances: every one with
    $m \ge 3$, and 32 of the 50 with $m = 2$.
  * Truncation lets a front beat its reference front. HVR exceeds 1 in 1,393 of the 65,000
    snapshots, by at most 0.0018.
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

The two quality indicators follow ../motsp
(`hypervolume_ratio_calculator_exec.cpp`, `normalized_modified_generational_distance_calculator_exec.cpp`).
`indicator_calculator_exec` computes them for every snapshot of every run, after the
experiments, from the saved run files.

* **Reference point $r$**, one per instance: ../motsp's primal bound. ../motsp sums the $n$
  largest arc costs, a bound on any tour. The MST analogue is, per objective, the sum of the
  $n-1$ largest edge costs: an upper bound on the cost of every spanning tree. It depends on the
  instance only, not on the results (`results/csv/reference_fronts.csv`).
* **Reference front $R$**, one per instance:
  1. Take the union of every point of every snapshot of every run: 4 methods × 5 counts × 5 runs ×
     5 snapshots = 500 fronts.
  2. Remove exact duplicates.
  3. Keep the nondominated points.
  4. If more than 500 remain, sort them once by ../motsp's crowding distance (`crowdingSort` of
     `../nsbrkga/nsbrkga/nsbrkga.hpp`, ported, ties included) and keep the first 500.

  ../motsp applies its cap of 800 after each file it reads. A single truncation of the whole
  union, as here, does not depend on the order of the files.
* **HVR** $= HV(A, r) / HV(R, r)$, with `pagmo::hypervolume`. Points that do not strictly dominate
  $r$ are left out, as in ../motsp. None exists here: every snapshot point lies below $0.50\,r$
  in every objective. HVR is 1 for $R$ itself, and it can exceed
  1 when $R$ was truncated.
* **NIGD+** $= IGD^+(R, A) / IGD^+(R, \{r\})$, where
  $IGD^+(R, A) = \frac{1}{|R|} \sum_{z \in R} \min_{a \in A} \lVert \max(a - z, 0) \rVert_2$
  (Ishibuchi et al. 2015). It is 0 exactly when $A$ contains $R$, and 1 for the front $\{r\}$.
* **Raw HV against $1.1 \times$ max.** The experiment pipeline (`runner.py`) also stored a raw HV
  in `results/hypervolume/`. Its reference point is $1.1 \times$ the componentwise maximum over
  every snapshot of the instance. It is kept unchanged as provenance and is not used by the
  analysis. Its normalized variant was replaced by HVR and NIGD+.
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
* Results are reported as the mean and sample standard deviation (ddof = 1, as in `../motsp`), or
  as the median and interquartile range.

## Statistical analysis

`metrics_stats.py` follows `../motsp/metrics_stats.py`: two-sided Wilcoxon tests, Holm (1979)
correction, effect sizes with Vargha–Delaney magnitudes, and win/tie/loss summaries. Its helper
functions and their self-checks are copied unchanged. One adaptation is needed.

**Avoiding pseudoreplication.** ../motsp compares the 30 independent runs of two solvers on each
instance with a rank-sum test. Here three methods are deterministic: their 5 runs repeat one front,
which the aggregator asserts at every snapshot. Testing them as 5 observations would be
pseudoreplication; for example, scipy's rank-sum test of 5 copies of one value against 5 copies
of a smaller one gives p = 0.004.
So no test compares runs:

* **The unit is the configuration.** Each method has one value per configuration: the
  deterministic methods' single value, and random's median over its 5 runs (../motsp's summary of
  runs). Random's run mean and std are kept in `results/csv/configurations.csv`.
* **The replicates are instances.**
* **Per cell** (in place of ../motsp's per-instance tables). A cell is a number of objectives $m$
  at one weight-count level, 20 cells in all.
  * For each pair of methods: a signed-rank test (`zsplit`) paired by instance, over the 50, 50,
    25 or 5 instances with that $m$.
  * Holm correction over the 6 pairs of the cell.
  * Effect size: the matched-pairs rank-biserial $r$, positive when the first method is better.
* **Across instances**, per group (all 130 instances, and $m$ = 2, 3, 4, 5 separately).
  * A signed-rank test paired by instance, on each instance's mean over its 5 weight counts.
    The counts are design levels, not replicates, so they are averaged; ../motsp takes a median
    over runs.
  * Holm correction over the 6 pairs.
  * Win/tie/loss counts the group's per-cell outcomes.

With 5 instances, an $m = 5$ test cannot reach $p < 0.05$, since the smallest exact two-sided $p$
is $2/2^5 = 0.0625$. Those outcomes are ties by construction. The tables are in `results/stats/`:

* `<indicator>_per_cell.{csv,tex}`
* `<indicator>_<group>_across_instances.{csv,tex}`
* `metrics_stats.txt`

The LaTeX uses booktabs, plus longtable for the per-cell tables.

**Resumability.** Every step skips finished work, so `./run.sh` can be interrupted and rerun:

* Instance files that exist are kept.
* A run file is written under a temporary name and renamed once complete, and a run whose file
  exists is skipped. To redo a run, delete its file.
* An instance's HV is recomputed only when its CSV or reference point is missing, older than one
  of its run files, or covering other runs.
* The analysis (indicators, aggregation, tests and plots) is rebuilt every time, from the
  selected instances and seeds only. It reads the run files and never writes them.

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
* **Python 3** with `venv`. `run.sh` installs `requirements.txt` (pandas, scipy, matplotlib,
  seaborn, ptitprince) into `.venv`.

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
6. `indicators.py`
7. `results_aggregator.py`
8. `metrics_stats.py`
9. `plotter.py`

The analysis alone (steps 6–9) reruns from the saved runs without touching them. It needs only
`make execs` and the Python environment:

```bash
python3 indicators.py && python3 results_aggregator.py && python3 metrics_stats.py && python3 plotter.py
```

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
| `indicators/<instance>.csv` | `file,snapshot,num_weights,time_seconds,num_nondominated,hypervolume,hvr,nigd_plus`, one row per run and snapshot (HV against the primal bound) |
| `indicators/<instance>_reference_front.txt` | The reference front $R$, one point per line |
| `indicators/<instance>_reference.txt` | $r$, $HV(R, r)$, $IGD^+(R, \{r\})$, and the sizes of the nondominated union and of $R$ |
| `csv/snapshots.csv` | Every snapshot: `instance,num_objectives,num_vertices,method,num_weights,level,seed,snapshot,snapshot_num_weights,time_seconds,num_nondominated,hypervolume,hvr,nigd_plus` |
| `csv/runs.csv` | The final snapshot of every run (same columns, without the snapshot ones) |
| `csv/configuration_snapshots.csv`, `csv/configurations.csv` | One row per configuration (and snapshot): the median HVR, NIGD+ and front size over runs, the mean time, and random's run mean and std |
| `csv/<indicator>[_by_vertices\|_by_objectives\|_by_weights]_stats.csv` | ../motsp's mean, std and rank (1 = best) per method, over configurations |
| `csv/reference_fronts.csv` | Per instance: $r$, the normalizers, the union and retained sizes, and whether $R$ was truncated |
| `stats/` | The significance tests, as CSV, LaTeX and text (see *Statistical analysis*) |
| `plots/*.{png,pdf}` | The 18 figures below |
| `validation/raw_sha256.txt`, `validation/raw_counts.txt` | Checksums and file counts of the raw results, taken before the analysis was rewritten |
| `logs/run.log`, `logs/runner.log` | Pipeline output, and one line per run with its core and runtime |
| `smoke/` | The smoke test, with the same layout |

Git ignores `fronts/`, `hypervolume/`, `indicators/`, `logs/` and `smoke/`, which are large and
reproducible.

## Plots

Every plot uses configuration values (one per instance and $k$; random's median over its runs).
The methods are always drawn in the same order and colours (PuOr):

| method | colour |
|---|---|
| low discrepancy | `#e66101` |
| random | `#fdb863` |
| grid | `#b2abd2` |
| barycentric | `#5e3c99` |

* `hvr_raincloud`, `nigd_plus_raincloud`: the final fronts per method, in ../motsp's ptitprince
  style (half violin, strip and box plot), with mean ± std on the right axis.
* `<indicator>_<version>_<axis>` for both indicators, with these axes:
  * `num_weights`: the actual weight count on a log axis. Every $m$ is pooled into one curve per
    method, without curves or panels per objective. Counts too close to label (20, 84, 190, 364)
    keep an unlabelled tick.
  * `num_vertices`: log axis.
  * `num_objectives`.
  * `runtime`: one point per snapshot index, at the mean elapsed time (log axis), as in
    `../motsp/plotter_hvr_snapshots.py`.
* The two versions of every line plot:
  * `mean`: the mean with vertical ±1 std error bars, in the style of commit `4a46f00`'s
    `plotter.py`. That means its rcParams (small sans fonts, no top or right spines, light grid,
    frameless legend above), its error bars and its o/s/^/D markers, on a linear y axis. A small
    horizontal dodge keeps the bars apart. The indicators are skewed, so a bar can run past the
    attainable range, for example below 0 for NIGD+. The `median` version shows that skew.
  * `median`: the median with a shaded interquartile range (`statistics.quantiles`), in
    ../motsp's style. That means large fonts, a dashed grid and `(i+3,2,0)` markers, with its
    $10^y$ scale for HVR and a log scale for NIGD+.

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
* `indicators_test` checks hand-computed cases:
  * the primal bound of a triangle;
  * IGD+ (0 on and beyond $R$, and 1 and 5 on small fronts);
  * duplicates and dominated points removed from the reference front;
  * crowding truncation keeping the extremes and the most isolated point, in NSBRKGA's order;
  * a point beyond $r$ adding no HV.
* Checks of the analysis:
  * **Raw results unchanged.** `results/validation/raw_sha256.txt` holds checksums of all 13,396
    files in `fronts/`, `hypervolume/`, `instances/` and `logs/`, taken before any analysis code
    changed. They still verify (`sha256sum -c`), and the file counts are unchanged.
  * **Refactored HV exec unchanged.** Moving the run-file parser into `src/utils/snapshots.cpp`
    left `hypervolume_calculator_exec`'s output byte-identical to the stored files (checked on
    kroAB100 and kroABCDE2000).
  * **Independent reimplementation.** Numpy code, on 27 instances and 324 random snapshot fronts,
    reproduces the primal bound exactly and NIGD+ to a relative error of $2.3 \times 10^{-15}$. A
    2D sweep reproduces HV exactly. In 4D and 5D, a Monte Carlo HV (4 million samples) agrees
    within one standard error.
  * **Reference fronts.** On those instances, $R$ is mutually nondominated and a subset of the
    union. Untruncated, it equals the nondominated union; truncated, it keeps every objective's
    extremes.
  * **Aggregator assertions.** The deterministic runs are identical at every snapshot. HVR
    is at most 1 wherever $R$ was not truncated. Every count is complete.
* The smoke test runs the whole pipeline on 5 instances ($m$ = 2–5). The resume checks: a rerun
  executes 0 runs. Deleting 2 run files and leaving a stale `.tmp` reruns exactly those 2, with
  identical HV. A deleted reference point is recomputed.
* A Codex review of the extension to 130 instances found three issues, all fixed and checked:
  * The aggregation ignored the instance and seed selection.
  * A cost bound in the exact key rejected valid large-coordinate instances.
  * The HV skip check did not cover the reference-point file.
* A second Codex review, of the analysis rewrite, found two issues, both fixed and checked. The
  full analysis outputs were byte-identical before and after the fixes.
  * The statistics failed on an instance selection without every number of objectives
    (`INSTANCES=kroAB100` raised a `KeyError`). Cells and groups now come from the selected
    instances.
  * `statistics.quantiles` rejects one-value groups before Python 3.13, which smoke selections
    produce. Such a group is now its own quartiles.

## Limitations

* **Only supported trees are reachable.** A weighted sum only finds Pareto-optimal trees on the
  boundary of the convex hull of the attainable set. Nonsupported trees, which are in general
  numerous for the MOMST (Hamacher & Ruhe 1994; Ehrgott 2005), are missed for every choice of
  weights. The reference front is the best union found, not the true Pareto front, so HVR and
  NIGD+ are relative to it.
* **The reference point drives HVR.**
  * The primal bound lies far beyond the front, so HVR crowds near 1: at $m = 2$ every method
    exceeds 0.999.
  * HVR mostly rewards extreme trees. The far point is why grid leads on HVR but not on NIGD+.
  * The raw HV against $1.1 \times$ max, in `results/hypervolume/`, ranks the methods
    differently. Conclusions about grid depend on the indicator.
* **Truncation.** On 112 instances $R$ keeps 500 of up to 3,290 nondominated points. A front can
  then enclose more volume than $R$: HVR reaches 1.0018. NIGD+ measures coverage of those 500
  crowding-selected points only.
* **Pooled weight counts.** The `num_weights` plots pool every $m$, as requested, so their
  composition changes from count to count:
  * 21, 45, 91, 190 and 378 are $m$ = 2 and 3;
  * 20, 84, 165 and 364 are $m = 4$ only;
  * 15, 70, 210 and 330 are $m = 5$ only;
  * 35 is $m$ = 4 and 5.

  Their zigzag reflects the number of objectives, not the count. The per-$m$ numbers are in
  `csv/configurations.csv` and the per-cell tests.
* **Power and pooling.** The groups are unequal: 50 instances each for $m$ = 2 and 3, 25 for
  $m = 4$ and 5 for $m = 5$.
  * No $m = 5$ test can be significant.
  * Instances of one $m$ share coordinate sets, so they are not fully independent.
  * In the runtime plots, the mean times are dominated by the 2000-vertex instances.
* **Five runs.** Random's median rests on 5 runs. The deterministic methods have no run-to-run
  variance; their runs only sample timing noise.
* **Parallel timing.** Four concurrent runs share cache and memory bandwidth, so absolute
  runtimes are inflated and somewhat noisier than in a serial run.

## References

* Cid, L. M., San Felice, M. C., Hokama, P. H. D. B. (2023). Uma Abordagem Multiobjetivo para o
  Problema do Escalonamento de Médicos. *Anais do XXIII SBCAS*, 372–383.
  doi:10.5753/sbcas.2023.230040
* Cormen, T. H., Leiserson, C. E., Rivest, R. L., Stein, C. (2009). *Introduction to
  Algorithms*, 3rd ed. MIT Press. §21.3 and §23.2.
* Ehrgott, M. (2005). *Multicriteria Optimization*, 2nd ed. Springer.
* Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scand. J. Stat.*
  6(2):65–70.
* Ishibuchi, H., Masuda, H., Tanigaki, Y., Nojima, Y. (2015). Modified distance calculation in
  generational distance and inverted generational distance. *EMO 2015*, LNCS 9019, 110–125.
* Hamacher, H. W., Ruhe, G. (1994). On spanning tree problems with multiple objectives. *Ann.
  Oper. Res.* 52:209–230.
* Reinelt, G. (1991). TSPLIB — A traveling salesman problem library. *ORSA J. Comput.*
  3(4):376–384.
