# momst
Multi-Objective Minimum Spanning Tree: a comparison of pagmo's weight generators
used as weighted-sum scalarizations.

The study asks which `pagmo::decomposition_weights` method (`"barycentric"`, `"grid"`,
`"low discrepancy"` or `"random"`) gives the best weighted-sum front for the same number of
weight vectors, and at what runtime. Each weight vector is solved exactly with Kruskal's
algorithm. Methods are compared only on raw hypervolume (HV, higher is better) and runtime
(lower is better), at equal weight counts. The layout, scripts and conventions follow
[`../motsp`](../motsp).

## Findings

All 13,200 runs completed: 22 instances × 4 methods × 5 weight counts × 30 runs. The numbers
below come from `results/summary.csv` and `results/ranks.csv`. A "gap" is
$(\mathrm{HV}_\mathrm{best} - \mathrm{HV}_\mathrm{method}) / \mathrm{HV}_\mathrm{best}$, measured
against the best mean HV on the same instance at the same $k$.

**Hypervolume, two objectives (12 instances).**

* `"grid"` is best. Its mean HV rank is 1.08–1.50, and it has the best mean HV on 8–11 of the 12
  instances at every $k$.
* `"barycentric"` is a close second, with a mean gap of at most 0.034%.
* `"low discrepancy"` is third, with a mean gap of at most 0.115%.
* `"random"` is last on every instance at every $k$. Its mean gap is 1.28% at $k = 21$ and falls
  to 0.05% at $k = 378$.

**Hypervolume, three objectives (10 instances).**

* `"low discrepancy"` is best on all 10 instances at $k = 21$ and $45$.
* `"grid"` is best on all 10 instances at every $k \ge 91$, with `"low discrepancy"` within a mean
  gap of 0.46%.
* `"random"` is third.
* `"barycentric"` is last on every instance at every $k$. Its mean gap is 8.1% at $k = 21$
  (9.6% at worst) and is still 2.9% at $k = 378$.

The cause is where barycentric puts its weights. At every $k$ it places only 6 weights on the
boundary of the simplex (the canonical and complementary vertices). The mean of its smallest
weight component is 0.15, against about 0.11 for uniform sampling and 0.06–0.10 for `"grid"`, so
the weights cluster toward the centroid. `"grid"` puts $3H$ weights on the simplex edges (78 at
$k = 378$), and those weights reach the bi-objective trade-off extremes, which contribute most to
HV.

**Variability.** The three deterministic methods give the same front in every run (HV std = 0).
The HV of `"random"` varies little: its coefficient of variation has a median of 0.07% with two
objectives and 0.37% with three (2.65% at worst, at $k = 21$). Its mean HV is still below the
best deterministic method in every configuration.

**Front sizes.** With two objectives, weights collide on the same tree. At $k = 378$ the
deterministic methods find about 190 distinct points and `"random"` 159, so HV gains flatten as
$k$ grows. With three objectives almost every weight yields a new tree (`"grid"`: 377.9 of 378).

**Runtime.** Runtime is linear in $k$ and dominated by Kruskal: about 0.20 ms per weight at
$n = 100$, 0.49 ms at $n = 150$ and 0.92 ms at $n = 200$, in line with $O(|E| \log |E|)$.
Differences between methods are small:

* The mean overhead over the fastest method at the same instance and $k$ is at most 4.7% (7.3% at
  worst), and it shrinks as $k$ grows, to below 1.4% at $k = 378$.
* `"random"` is consistently fastest (mean runtime rank 1.05–1.27).
* With three objectives, `"grid"` is slowest.

This ordering is not an artefact of the fixed loop order: timing again with the method order
reversed gave the same ranking. It follows from how often scalarized keys tie in the sort.
Regular weights (dyadic or $j/H$ fractions) make many exactly equal keys, and the sort then falls
through to the secondary keys:

* On kroAB100 at $k = 21$, 11–13% of the sorted keys are tied for the three deterministic methods,
  against 4.5% for `"random"`.
* On kroABC100, `"grid"` has 17.8% tied keys at $k = 21$ and 4.0% at $k = 378$, against 0.4% for
  `"random"` and `"low discrepancy"` at $k = 378$.

The median timing coefficient of variation is 0.98%.

**Recommendation.** At equal weight counts:

* Use `"grid"` for two objectives, and for three objectives once $k \ge 91$.
* Use `"low discrepancy"` for three objectives at small $k$.
* `"random"` is consistently worse in HV.
* In its current form, `"barycentric"` is competitive with two objectives but clearly worse with
  three, because it barely covers the simplex boundary.

Runtime does not separate the methods. The cost of a weight-sum run is set by $k$ and the
instance size, not by the generator.

## Problem

An instance is a complete graph $G = (V, E)$ with $m$ edge-cost functions
$c_i : E \to \mathbb{Z}_{\ge 0}$. A spanning tree $T$ has objective vector
$f(T) = (\sum_{e \in T} c_1(e), \ldots, \sum_{e \in T} c_m(e))$, and every objective is
minimized. The set of Pareto-optimal trees can be exponentially large, and computing it is hard
(Hamacher & Ruhe 1994; Ehrgott 2005). A weighted sum $\lambda \cdot f$ with $\lambda$ on the
simplex is a single-objective MST, solvable exactly in $O(|E| \log |E|)$. Sweeping $\lambda$
therefore yields an inexpensive approximation of the front.

## Instances

`instance_parser.sh` builds 22 instances in `instances/*.txt` from the TSPLIB files in
`instances/*.tsp`:

| Group | Instances | m | n |
|---|---|---|---|
| pairs of kroA100–kroE100 | kroAB100, kroAC100, kroAD100, kroAE100, kroBC100, kroBD100, kroBE100, kroCD100, kroCE100, kroDE100 | 2 | 100 |
| triples of kroA100–kroE100 | kroABC100, kroABD100, kroABE100, kroACD100, kroACE100, kroADE100, kroBCD100, kroBCE100, kroBDE100, kroCDE100 | 3 | 100 |
| larger pairs | kroAB150, kroAB200 | 2 | 150, 200 |

Objective $i$ of `kroXY…` uses the coordinates of the $i$-th TSPLIB file. Its edge costs follow
TSPLIB `EUC_2D` (Reinelt 1991): $\mathrm{nint}(\sqrt{dx^2 + dy^2})$ with
$\mathrm{nint}(x) = \lfloor x + 0.5 \rfloor$. The parser rejects any file that is not `EUC_2D`,
has non-consecutive node ids, or whose `DIMENSION` differs from the other files. The file format
is the one used by `../motsp`: `m n`, then one line per vertex with `x y` for each objective. The
13 instances that `../motsp/instances` also contains are byte-identical to it.

## Method

**Weights.** `pagmo::decomposition_weights(m, k, method, rng)` comes from pagmo 2.20.0, built
from branch `feature/new-decomposition` of
[luishpmendes/pagmo2](https://github.com/luishpmendes/pagmo2/tree/feature/new-decomposition)
(commit `bb36a3d6`; upstream PR [esa/pagmo2#655](https://github.com/esa/pagmo2/pull/655)). That
PR adds `"barycentric"`: a deterministic recursive barycentric subdivision of the simplex that
extends Algorithm 1 of Cid et al. (2023). `"grid"` is the uniform simplex lattice,
`"low discrepancy"` maps a Halton sequence onto the simplex, and `"random"` samples the simplex
uniformly. Every method emits the $m$ canonical weights first. `"grid"`, `"barycentric"` and
`"low discrepancy"` are deterministic, and only `"random"` uses `rng`, a `std::mt19937` seeded
per run.

**Weight counts.** The counts are $k \in \{21, 45, 91, 190, 378\}$ for every method. `"grid"`
accepts any $k$ for $m = 2$ but needs $k = \binom{H+2}{2}$ for $m = 3$. These counts are
$H = 5, 8, 12, 18, 26$, so all four methods are compared at identical $k$.

**Weighted-sum MST.** `momst::kruskal` is MST-KRUSKAL from CLRS 3e §23.2 (p. 631). It uses the
disjoint-set forest of §21.3 (p. 571): MAKE-SET, UNION, LINK with union by rank, and FIND-SET
with path compression. The loop stops as soon as $n-1$ edges have been accepted, which does not
change the tree. Edges are sorted by the strict total order
$(\lambda \cdot c(e),\ \sum_i c_i(e),\ e)$.

The middle key matters. Greedy over a lexicographic key is optimal on a matroid for the weight
$\lambda + \varepsilon \mathbf{1}$, whose components are all positive. Every returned tree is
therefore Pareto-optimal, including for the canonical weights such as $(1, 0)$, where plain
index tie-breaking can return weakly dominated trees. The last key makes the result fully
deterministic.

The guarantee holds up to floating-point rounding of $\lambda \cdot c(e)$. Two edges whose real
keys are equal but round apart skip the middle key. This cannot happen for the canonical
weights, whose keys are exact integers.

**Front.** Each run keeps the distinct nondominated objective vectors of its $k$ trees. Duplicates
are removed with `std::sort` and `std::unique`, and the first front of
`pagmo::fast_non_dominated_sorting` is kept.

## Performance measures

* **Hypervolume.** Raw HV from `pagmo::hypervolume` (minimization). Each instance has one common
  reference point: $1.1 \times$ the componentwise maximum over every front observed on that
  instance (4 methods × 5 counts × 30 runs = 600 fronts). The points are listed in
  `results/reference_points.csv`. Every point lies strictly inside the reference box.
* **Runtime.** `std::chrono::steady_clock` wraps `momst::solve`, which covers weight generation,
  one Kruskal call per weight (including building and sorting its keys) and the nondominated
  filtering. Process start-up, reading the instance, building the edge list, writing the front
  and computing HV are not timed.

`num_nondominated`, the size of each front, is reported for context only. It is not a
performance measure.

## Protocol

* There are 30 timed runs per configuration (instance × method × $k$): 22 × 4 × 5 × 30 =
  13,200 runs.
* The seeds are the first 30 seeds of `../motsp/run.sh`. All methods receive the same seed, and
  only `"random"` uses it, so its 30 runs see 30 different reproducible weight sets.
* Runs execute serially, one process each, pinned with `taskset` to one core (the last). The loop
  order is seed → instance → $k$ → method, so the four methods run back to back at each weight
  count, under the same conditions.
* Results are reported as the mean and sample standard deviation (ddof = 1, as in `../motsp`) per
  configuration. Methods are compared at equal $k$. Raw HV is not comparable across instances, so
  cross-instance summaries use mean ranks.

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
  symbol. (The build used here also enabled Eigen, NLopt and Ipopt. None of them is used by this
  study.)
* **Boost** headers at `/opt/boost/include`: the Boost that pagmo was built against.
* **TBB** and a C++17 compiler (`libtbb-dev`, `g++`).
* **Python 3** with `venv`. `run.sh` installs `requirements.txt` into `.venv`.

Everything, from the instances to the plots, runs from the repository root with:

```bash
./run.sh
```

To smoke-test the pipeline (`results/` and `pareto/` are rebuilt on every run):

```bash
INSTANCES="kroAB100 kroABC100" NUM_RUNS=2 ./run.sh
```

The individual steps are `./instance_parser.sh`, `make execs`, `make tests` (it always runs and
reads `instances/` by relative path), the run loop, `hypervolume_calculator_exec`,
`results_aggregator.py` and `plotter.py`. A bare `make` builds and tests; it does not clean. One
run can be reproduced on its own with:

```bash
./bin/exec/weighted_sum_solver_exec --instance instances/kroAB100.txt --method "low discrepancy" --num-weights 91 --seed 829249666 --pareto front.txt
```

The reported results were produced on an Intel Core i7-11700KF, Linux 7.0.0, g++ 15.2.0
(`-O3`), Boost 1.92, oneTBB 2022.3, Python 3.14.4, pandas 3.1.2, NumPy 2.5.5 and matplotlib
3.11.2. The CPU governor was left at `powersave` (intel_pstate). The fronts and HV are exactly
reproducible. Runtimes depend on the machine, and only their comparison across methods is
meaningful.

## Outputs

| File | Content |
|---|---|
| `pareto/<instance>_<method>_<k>_<seed>.txt` | The front of one run, one objective vector per line |
| `results/runtime.csv` | `instance,method,num_weights,seed,pareto,time_seconds` |
| `results/hypervolume/<instance>.csv` | `pareto,num_nondominated,hypervolume` |
| `results/runs.csv` | One row per run: `instance,num_objectives,num_vertices,method,num_weights,seed,num_nondominated,hypervolume,time_seconds` |
| `results/summary.csv` | Mean and std of HV, time and front size per instance × method × $k$ |
| `results/hv_table.csv`, `results/time_table.csv` | The four methods side by side (`<method>_mean`, `<method>_std`) per instance and $k$ |
| `results/ranks.csv` | Mean rank (1 = best) over instances per $k$ and method, for 2 objectives, 3 objectives and all instances; ties share the average rank |
| `results/reference_points.csv` | The HV reference point of each instance |
| `plots/hypervolume_m{2,3}.{pdf,png}` | HV (mean ± std) against $k$, one panel per instance |
| `plots/runtime_m{2,3}.{pdf,png}` | Runtime (mean ± std, log scale) against $k$, one panel per instance |
| `plots/mean_ranks.{pdf,png}` | Mean HV rank and mean runtime rank against $k$ |

## Validation

These checks ran before the full experiment. `make tests` repeats the first three on every
`run.sh`.

* `instance_test` loads all 22 instances and checks $m$, $n$, $|E| = n(n-1)/2$, and that the costs
  are non-negative integers. It spot-checks the EUC_2D distance of kroA100 vertices 1–2 (1693)
  and the rounding of a half up.
* `weighted_sum_solver_test`:
  * The CLRS Figure 23.1 graph gives an MST of weight 37.
  * Brute force: 10 random 6-vertex instances for each of $m = 2$ and $m = 3$, with coordinates
    in 0..9 so that ties are frequent. All $6^4 = 1296$ spanning trees are enumerated through
    Prüfer sequences. For every method, every $k$ and every weight, the Kruskal tree must reach
    $\min_T \lambda \cdot f(T)$ and must not be dominated by any tree. `solve` must return
    exactly the distinct trees found.
  * Nondominated filtering is checked on hand-made sets.
  * Every method yields exactly $k$ non-negative weights summing to 1, for every $k$ of the
    study and $m \in \{2, 3\}$.
  * Runs are deterministic for a fixed seed, and only `"random"` depends on the seed.
* `hypervolume_test` checks 2D and 3D hand-computed volumes and the $1.1 \times$ max reference
  point.
* A mutation check removed the $\sum_i c_i(e)$ tie key. The brute-force test then fails
  (`!dominates(tree, f)`), so it does detect weakly dominated trees.
* All tests also pass under AddressSanitizer and UndefinedBehaviorSanitizer.

## Limitations of the weighted-sum approach

* **Only supported trees are reachable.** A weighted sum can only find Pareto-optimal trees whose
  objective vectors lie on the boundary of the convex hull of the attainable set. Nonsupported
  Pareto-optimal trees, which are in general numerous for the MOMST (Hamacher & Ruhe 1994;
  Ehrgott 2005), are missed for every choice of weights. The fronts are therefore inner
  approximations, and their HV is a lower bound on the HV of the true Pareto front. This study
  ranks weight generators. It does not measure the distance to the optimum, because the exact
  fronts are not computed.
* **Many weights map to one tree.** Each supported tree is optimal for a whole cone of weights.
  Fronts therefore have fewer distinct points than weights (`num_nondominated`), and HV gains
  diminish as $k$ grows.
* **Even weights do not give even points.** Where points land on the front depends on the slopes
  of the hull's facets, not on the spacing of the weights. A uniform grid of weights does not
  produce a uniform front.
* **Ties and zero weights.** For canonical weights such as $(1, 0)$, ties in the scalarized cost
  can return weakly dominated trees unless they are broken carefully. The lexicographic key
  prevents this, and the mutation check shows it is needed.
* **Deterministic generators have no HV variance.** For `"grid"`, `"barycentric"` and
  `"low discrepancy"`, the 30 runs repeat the same front and only sample timing noise. Only
  `"random"` has a spread in HV.
* **HV depends on its reference point and scale.** Raw HV depends on the $1.1 \times$ max
  reference point and on the magnitude of the objectives, so it is comparable only within one
  instance.
* **Runtime is dominated by Kruskal.** Every method pays the same $O(|E| \log |E|)$ per weight,
  so the differences in weight-generation cost are small relative to the total, and the timings
  are specific to this machine.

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
* Zitzler, E., Thiele, L. (1999). Multiobjective evolutionary algorithms: a comparative case
  study and the strength Pareto approach. *IEEE Trans. Evol. Comput.* 3(4):257–271.
