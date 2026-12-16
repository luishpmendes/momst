# momst
Multi-Objective Minimum Spanning Tree: a comparison of pagmo's weight generators
used as weighted-sum scalarizations.

The study asks which `pagmo::decomposition_weights` method (`"barycentric"`,
`"canonical barycentric"`, `"grid"`, `"low discrepancy"` or `"random"`) gives the best weighted-sum front for the same number of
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

These come from the full study: 16,250 runs (5 per configuration) in two sessions on 4 cores. The
first four methods' 13,000 runs took 6 h 58 min wall time and 27.7 h of solver time. The 3,250
`"canonical barycentric"` runs took 1 h 48 min and 7.2 h (see *Protocol*). The analysis, a later
and separate step, reads only the saved runs. Tables are in `results/csv/` and the tests in
`results/stats/`.

A *configuration* is instance × weight count $k$; there are 650. Its value is the deterministic
method's single value, or random's median over its 5 runs (see *Statistical analysis*). Means are
over configurations, of the final fronts. LD stands for low discrepancy, CB for canonical
barycentric and bary for barycentric.

| method | HVR, mean ± std | NIGD+, mean ± std |
|---|---|---|
| low discrepancy | 0.9831 ± 0.0289 | **0.0065 ± 0.0079** |
| random | 0.9809 ± 0.0304 | 0.0074 ± 0.0085 |
| grid | **0.9839 ± 0.0362** | 0.0106 ± 0.0175 |
| canonical barycentric | 0.9641 ± 0.0516 | 0.0076 ± 0.0088 |
| barycentric | 0.9563 ± 0.0597 | 0.0098 ± 0.0108 |

Adding canonical barycentric's points changed the reference fronts of the 80 instances with
$m \ge 3$. The first four methods' configuration values moved by at most 0.0008 in HVR and 0.0013
in NIGD+ as a result.

* **Canonical barycentric beats barycentric, but it does not catch up with the others.**
  * At $m = 2$ the two variants are identical: their weights and fronts are the same.
  * From $m = 3$ on, canonical barycentric is better on both indicators for every instance
    ($r = 1.00$ at $m$ = 3 and 4, and all 5 instances at $m = 5$). It also wins all 10 testable
    cells. The 50 ties at $m = 2$ bring the effect over all 130 instances down to $r = 0.85$.
  * On HVR it stays fourth, ahead of barycentric only. Grid beats it in 14 of the 15 testable
    cells (the exception is $m = 2$, $k = 21$). From $m = 3$ on, low discrepancy and random beat it
    in every testable cell.
  * On NIGD+ it is second across instances, behind low discrepancy (see the next finding). Its
    lead over random comes from the smallest weight counts. Random is better per cell at $m = 3$,
    $k \ge 45$ and at $m = 4$, $k \ge 84$: 7 of the 15 testable cells. Canonical barycentric wins
    the 5 cells with $m = 2$ and the cell $m = 3$, $k = 21$. That cell has the largest NIGD+ values
    at $m = 3$, so it weighs most in the per-instance means.
  * At its second snapshot it has the best median HVR of all methods (table below).
* **The two indicators disagree about grid.** Over the 130 instances (signed-rank tests on
  per-instance means, Holm-adjusted, every comparison significant):

  | indicator | ranking | effect sizes $r$ |
  |---|---|---|
  | HVR | grid > low discrepancy > random > canonical barycentric > barycentric | grid over low discrepancy and random: 0.85; canonical barycentric over barycentric: 0.85; the other pairs: 0.70–1.00 |
  | NIGD+ | low discrepancy > canonical barycentric > random > grid > barycentric | canonical barycentric over random: 0.37, over grid: 0.56; random over grid: 0.37; grid over barycentric: 0.28; the others: 0.68–1.00 |

  * The NIGD+ means in the first table order the methods differently. The large values at
    $m$ = 4 and 5 dominate those means, while the tests rank the per-instance differences
    instead of averaging their sizes.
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
  | 2 | grid 0.9996; LD, CB, bary 0.9995; random 0.9991 | grid, LD, CB, bary 0.0007; random 0.0011 |
  | 3 | grid 0.9910, LD 0.9886, random 0.9854, CB 0.9767, bary 0.9684 | LD 0.0060, CB 0.0072, random 0.0074, grid 0.0078, bary 0.0101 |
  | 4 | grid 0.9579, LD 0.9541, random 0.9508, CB 0.9012, bary 0.8827 | LD 0.0154, random 0.0164, CB 0.0180, bary 0.0224, grid 0.0264 |
  | 5 | LD 0.9086, random 0.9054, grid 0.8866, CB 0.7975, bary 0.7703 | LD 0.0254, random 0.0266, CB 0.0298, bary 0.0340, grid 0.0605 |

  * At $m = 2$ the methods differ only in the fourth decimal of HVR. Even so, grid and both
    barycentric variants beat low discrepancy and random on every instance on HVR. On NIGD+ the
    same holds, except that the barycentric variants lose to low discrepancy on two instances
    (kroBE100 and kroCE200, by less than 0.000005; $r = -0.995$).
  * From $m = 3$ on, the two barycentric variants have the two lowest median HVRs in every cell
    except $m = 5$, $k = 15$, where grid is lowest.
  * At $m = 4$ grid is last on NIGD+, behind barycentric ($r = -0.74$).
  * At $m = 5$, with 5 instances, no test can reach significance. Low discrepancy has the best
    mean on both indicators, and on their per-instance means all 5 instances agree on the
    direction of every pair. Per cell, low discrepancy is beaten in a few places:
    * random beats it on HVR at $k$ = 210 and 330;
    * random beats it on NIGD+ at $k = 70$, by 0.00002;
    * canonical barycentric beats it on NIGD+ at $k = 15$ (0.041 against 0.043).
* **Grid needs many weights when $m$ is large.**
  * At $m = 5$, $k = 15$ ($H = 2$), its weights are only the simplex's vertices and edge
    midpoints. Its median NIGD+ is 0.131, against 0.043 for low discrepancy; its median HVR is
    0.698 against 0.815.
  * It overtakes on HVR from $k = 210$ ($m = 5$, 0.973 against 0.960 for random, the next best)
    and from $k = 35$ ($m = 4$).
* **The number of vertices barely matters.** From $n = 100$ to $2000$:
  * HVR rises slightly for every method, for example 0.980 → 0.986 for low discrepancy.
  * NIGD+ falls for every method except grid. Low discrepancy goes from 0.0076 to 0.0055, while
    grid stays at about 0.0106.
  * The HVR ranking is the same at every $n$. On NIGD+, barycentric passes grid from $n = 500$
    on, and canonical barycentric passes random from $n = 1000$ on.
* **Low discrepancy leads at the intermediate snapshots; grid's early snapshots are poor.**
  Median HVR and NIGD+ at the 5 snapshots (pooled over every configuration):

  | method | HVR | NIGD+ |
  |---|---|---|
  | low discrepancy | 0.383, 0.815, 0.963, 0.986, 0.996 | 0.252, 0.153, 0.0180, 0.00679, 0.00327 |
  | random | 0.383, 0.763, 0.953, 0.984, 0.995 | 0.252, 0.153, 0.0261, 0.00968, 0.00383 |
  | grid | 0.386, 0.561, 0.615, 0.869, 0.998 | 0.250, 0.176, 0.149, 0.0444, 0.00333 |
  | canonical barycentric | 0.383, 0.847, 0.947, 0.971, 0.985 | 0.252, 0.153, 0.0192, 0.00845, 0.00442 |
  | barycentric | 0.383, 0.742, 0.940, 0.962, 0.981 | 0.252, 0.157, 0.0244, 0.0116, 0.00609 |

  * Grid emits its lattice in lexicographic order, so every prefix covers one corner of the
    simplex. It catches up only at the last snapshot.
  * The first snapshot is one canonical weight for every method.
  * Low discrepancy has the best NIGD+ from the third snapshot on, and the best HVR at the third
    and fourth. Grid has the best final HVR.
  * Canonical barycentric leads on HVR at the second snapshot, then falls behind low
    discrepancy and random.
  * Every method reaches snapshot $j$ after the same number of weights, and the per-weight time
    differs by a few percent between methods (see the runtime finding). Each column therefore
    compares the methods at about the same elapsed time. The columns pool configurations with
    different weight counts and times.
* **Reference fronts.** The nondominated union of an instance holds 209–3478 distinct points.
  * It exceeds 500, and is crowding-truncated, on 112 of the 130 instances: every one with
    $m \ge 3$, and 32 of the 50 with $m = 2$.
  * Truncation lets a front beat its reference front. HVR exceeds 1 in 1,768 of the 81,250
    snapshots, by at most 0.0018.
* **Runtime is set by $n$, not by the method.**
  * One Kruskal call (runtime / $k$, averaged over the first four methods' runs) takes 0.23,
    1.04, 8.3, 45 and 218 ms at $n$ = 100, 200, 500, 1000 and 2000. That is 4.6–5.4× per doubling
    of $n$, a little above the ≈4.4× that sorting $n(n-1)/2$ edges predicts.
  * Each run is compared with the mean of the first four methods on the same instance, count and
    seed. Each method's median run is within 2.5% of that mean, and single runs lie between −12%
    and +19%.
  * Random is the fastest at every $n$, 1–4% below that mean. Grid is the slowest at $m = 5$
    (+7%).
  * Canonical barycentric costs the same as barycentric. At $m \ge 3$ its runs take a median
    1.005× as long as barycentric's (IQR 0.996–1.019). That is within the drift between the two
    sessions, 1.007× (see *Protocol*).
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
(commit `41c7c4e1`; upstream PR [esa/pagmo2#655](https://github.com/esa/pagmo2/pull/655)). That
branch adds two deterministic methods built on recursive barycentric subdivision of the simplex:

* `"canonical barycentric"` is Algorithm 1 of Cid et al. (2023), stopped after $k$ weights. It
  emits the $m$ canonical weights, then the centroid, then the centroids of the sub-simplices of
  the canonical simplex in breadth-first order. The $j$-th sub-simplex replaces the $j$-th vertex
  with the centroid.
* `"barycentric"` extends it with the complementary simplex, whose vertices are the centroids of
  the canonical simplex's facets. It emits the canonical weights, the complementary vertices and
  the centroid, then alternates between the two subdivisions. Dropping the complementary weights
  gives back `"canonical barycentric"`, in the same order. For $m = 2$ the two simplices
  coincide, and so do the two methods.

`"grid"` is the uniform simplex lattice, `"low discrepancy"` maps a Halton sequence onto the
simplex, and `"random"` samples it uniformly. Every method except `"grid"` emits the $m$
canonical weights first.
`"grid"` emits its lattice in lexicographic order, from $(0,\dots,0,1)$ to $(1,0,\dots,0)$. Only
`"random"` uses `rng`, a `std::mt19937` seeded per run.

**Weight counts.** Every method uses the same five counts (levels 1–5). `"grid"` needs
$k = \binom{H+m-1}{m-1}$; the other methods accept any $k \ge m$:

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
  1. Take the union of every point of every snapshot of every run: 5 methods × 5 counts × 5 runs ×
     5 snapshots = 625 fronts.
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
  every snapshot of the instance. It is kept as provenance and is not used by the analysis. Its
  normalized variant was replaced by HVR and NIGD+. Adding `"canonical barycentric"` recomputed
  it, because its reference point covers every run of the instance.
* **Runtime.** This is the last snapshot's elapsed time. It covers weight generation, one Kruskal
  call per weight and the final nondominated filtering. Reading the instance, snapshot work,
  writing files and HV are excluded.

`num_nondominated`, the size of each front, is reported for context only. It is not a
performance measure.

## Protocol

* There are 5 runs per configuration (instance × method × $k$): 130 × 5 × 5 × 5 =
  **16,250 runs** and 81,250 snapshots. The seeds are the first 5 of `../motsp/run.sh`. All methods
  receive the same seed, and only `"random"` uses it.
* `runner.py` executes the runs with **4 workers**. Each worker is pinned with `taskset` to its own
  physical core (CPUs 0–3; logical CPUs $i$ and $i + 8$ are siblings on the study machine).
* A job is one (instance, $k$, seed). Its methods run back to back on the job's core, in an
  order rotated by the run index, so the methods share conditions. Jobs are queued largest first.
* **Two sessions.** The 13,000 runs of the first four methods ran on 2026-12-12. The 3,250
  `"canonical barycentric"` runs were added on 2026-12-16 with the same runner, workers, pinning
  and job order. Before that, the rebuilt pagmo was checked to reproduce the stored fronts (see
  *Validation*). In each job, `"canonical barycentric"` therefore ran alone instead of next to the
  other methods. At $m = 2$ both variants compute the same weights and trees, so their paired
  runtimes measure the drift between the sessions. Over the 1,250 pairs, canonical barycentric's
  runs took a median 1.0067× as long as barycentric's (IQR 0.9985–1.0145; per $n$, 0.9994–1.0122).
* Concurrent runs share the L3 cache and memory bandwidth. Absolute times are therefore higher
  than in a serial run, while comparisons between methods remain fair.
* Results are reported as the mean and sample standard deviation (ddof = 1, as in `../motsp`), or
  as the median and interquartile range.

## Statistical analysis

`metrics_stats.py` follows `../motsp/metrics_stats.py`: two-sided Wilcoxon tests, Holm (1979)
correction, effect sizes with Vargha–Delaney magnitudes, and win/tie/loss summaries. Its helper
functions and their self-checks are copied unchanged, with one exception: `signed_rank_test` treats
fewer than two pairs as untestable, as it already treated none. Smoke selections need this, with
one instance per $m$. The analysis itself needs one adaptation.

**Avoiding pseudoreplication.** ../motsp compares the 30 independent runs of two solvers on each
instance with a rank-sum test. Here four methods are deterministic: their 5 runs repeat one front,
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
  * Holm correction over the 10 pairs of the cell.
  * Effect size: the matched-pairs rank-biserial $r$, positive when the first method is better.
* **Across instances**, per group (all 130 instances, and $m$ = 2, 3, 4, 5 separately).
  * A signed-rank test paired by instance, on each instance's mean over its 5 weight counts.
    The counts are design levels, not replicates, so they are averaged; ../motsp takes a median
    over runs.
  * Holm correction over the 10 pairs.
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

* **pagmo** from branch `feature/new-decomposition` at commit `41c7c4e1`, installed to
  `/opt/pagmo`. Upstream pagmo has neither barycentric method.

  ```bash
  git clone -b feature/new-decomposition https://github.com/luishpmendes/pagmo2.git
  git -C pagmo2 checkout 41c7c4e1
  cmake -S pagmo2 -B pagmo2/build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/opt/pagmo -DCMAKE_PREFIX_PATH=/opt/boost
  cmake --build pagmo2/build -j"$(nproc)"
  sudo cmake --install pagmo2/build
  ```

  Check with `nm -DC /opt/pagmo/lib/libpagmo.so | grep barycentric_weights`, which must print
  `pagmo::detail::barycentric_weights(unsigned long, unsigned long, bool)`. An older build
  without the `bool` parameter has no `"canonical barycentric"`, and the solver does not link
  against it.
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
The methods are always drawn in the same order and colours:

| method | colour | OKLab lightness | marker (mean plots) |
|---|---|---|---|
| low discrepancy | `#8b2938` | 0.44 | ▲ |
| random | `#bd6922` | 0.61 | ◆ |
| grid | `#53d29e` | 0.78 | ■ |
| canonical barycentric | `#4ba3ea` | 0.69 | ▼ |
| barycentric | `#2062cc` | 0.52 | ● |

The palette is safe for colour-blind readers, for print and for photocopies:
* Each colour has its own lightness, so the methods stay apart in grayscale. The Rec. 601 luma
  values are 0.28, 0.48, 0.65, 0.57 and 0.35.
* Every pair stays apart under simulated protanopia and deuteranopia. The worst-pair OKLab
  $\Delta E$ is 18.2 there (Machado et al. 2009), 8.5 under tritanopia and 18.4 for normal vision.
* The two barycentric variants share the blue family.
* Grid and canonical barycentric fall below 3:1 contrast with white. The legend and the
  per-method markers identify them as well.

* `hvr_raincloud`, `nigd_plus_raincloud`: the final fronts per method, in ../motsp's ptitprince
  style (half violin, strip and box plot), with mean ± std on the right axis. The violins have no
  outline and wear the palette's exact colours, which ptitprince would otherwise desaturate.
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
    frameless legend above), its error bars and its o/s/^/D markers (plus v for canonical barycentric), on a linear y axis. A small
    horizontal dodge keeps the bars apart. The indicators are skewed, so a bar can run past the
    attainable range, for example below 0 for NIGD+. The `median` version shows that skew.
  * `median`: the median with a shaded interquartile range (`statistics.quantiles`), in
    ../motsp's style. That means large fonts, a dashed grid and `(i+3,2,0)` markers, with its
    $10^y$ scale for HVR and a log scale for NIGD+. The median lines are opaque, so they keep
    their lightness in grayscale.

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
  * For $m = 2$, `"canonical barycentric"` and `"barycentric"` give identical weights for every
    $k$ from 2 to 400.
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
  * **Raw results unchanged.** `results/validation/raw_sha256.txt` holds checksums of the 13,396
    files of the four-method study in `fronts/`, `hypervolume/`, `instances/` and `logs/`, taken
    before any analysis code changed. They all verified before `"canonical barycentric"` was
    added. Afterwards the 13,000 run files and the instances still verify, while `hypervolume/`
    (recomputed over five methods) and `logs/` (appended) changed by design.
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
* **Adding `"canonical barycentric"`** (pagmo `41c7c4e1`):
  * pagmo's own `multi_objective`, `moead` and `moead_gen` tests pass, and the installed library
    exports `barycentric_weights(unsigned long, unsigned long, bool)`.
  * The rebuilt solver reproduces the stored fronts of all four earlier methods. On kroAB100,
    kroABC100, kroABCD100 and kroABCDE100, every method, count and seed was rerun, 400 runs in all,
    and every snapshot matched. The weights depend only on $m$, $k$, the method and the seed, so
    this covers every weight set of the study.
  * The 400 `"cid"` fronts of the earlier ablation (the local port of Algorithm 1, $m \ge 3$, first
    seed) equal the new `"canonical barycentric"` fronts.
  * For $m = 2$, all 1,250 `"canonical barycentric"` run files hold the same fronts as
    `"barycentric"`. `results_aggregator.py` asserts that their HVR, NIGD+ and front sizes agree at
    every snapshot.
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
* A third Codex review covered the canonical-barycentric extension. The code review found no
  issues. A fact check recomputed every Findings number and all 500 tests from `results/` and
  confirmed them. It found four wording problems, all fixed:
  * "all but at most one instance" was in fact two instances;
  * a signed-rank test was described as giving every instance one vote;
  * the $m = 2$ HVR bound held for the means only;
  * "best anytime method" overstated what the snapshot medians show.

## Limitations

* **Only supported trees are reachable.** A weighted sum only finds Pareto-optimal trees on the
  boundary of the convex hull of the attainable set. Nonsupported trees, which are in general
  numerous for the MOMST (Hamacher & Ruhe 1994; Ehrgott 2005), are missed for every choice of
  weights. The reference front is the best union found, not the true Pareto front, so HVR and
  NIGD+ are relative to it.
* **The reference point drives HVR.**
  * The primal bound lies far beyond the front, so HVR crowds near 1: at $m = 2$ every method's mean
    exceeds 0.999.
  * HVR mostly rewards extreme trees. The far point is why grid leads on HVR but not on NIGD+.
  * The raw HV against $1.1 \times$ max, in `results/hypervolume/`, ranks the methods
    differently. Conclusions about grid depend on the indicator.
* **Truncation.** On 112 instances $R$ keeps 500 of up to 3,478 nondominated points. A front can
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
* **Two sessions.** Canonical barycentric's runtimes come from a later session than the other
  methods', which ran a median 0.7% slower (see *Protocol*). Runtime gaps of that size between it
  and the other methods are not meaningful.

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
