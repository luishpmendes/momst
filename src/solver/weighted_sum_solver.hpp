#pragma once

#include "instance/instance.hpp"
#include <string>
#include <vector>

namespace momst {

/**************************************************************************
 * Returns the objective vector of a minimum spanning tree for the weighted
 * sum of the objectives with weights lambda. The tree is built by Kruskal's
 * algorithm (CLRS 3e, Sec. 23.2) on a disjoint-set forest with union by rank
 * and path compression (CLRS 3e, Sec. 21.3).
 *
 * Edges are sorted by the strict total order (lambda . c(e), sum_i c_i(e), e).
 * On a matroid, greedy over this lexicographic key is optimal for
 * lambda + epsilon * (1, ..., 1), a strictly positive weight vector, so the
 * tree is Pareto-optimal even when some lambda_i is zero, and the result is
 * fully deterministic. Near-equal first keys are compared exactly, so real
 * ties that floating-point rounding splits still reach the tie key.
 **************************************************************************/
std::vector<double> kruskal(const Instance &instance,
                            const std::vector<double> &lambda);

/************************************************************
 * Returns the distinct nondominated points of points, for
 * minimization, in lexicographic order.
 ************************************************************/
std::vector<std::vector<double>>
non_dominated(std::vector<std::vector<double>> points);

/*************************************************************************
 * A cumulative snapshot: the distinct nondominated objective vectors of
 * the trees of the first num_weights weights, and the solver time elapsed
 * when the last of them was found.
 *************************************************************************/
struct Snapshot {
    unsigned num_weights;
    double time_seconds;
    std::vector<std::vector<double>> front;
};

/**************************************************************************
 * Returns the num_snapshots weight counts after which solve takes its
 * snapshots: ../motsp's geometric iteration schedule (nsga2_solver.cpp),
 * factor = (num_weights / last)^(1 / remaining) and next = round(last *
 * factor), from 1 up to num_weights, so snapshots are denser early. Each
 * count is clamped to stay strictly increasing and leave room for the rest.
 **************************************************************************/
std::vector<unsigned> snapshot_schedule(unsigned num_weights,
                                        unsigned num_snapshots);

/****************************************************************************
 * Generates num_weights weight vectors with pagmo::decomposition_weights,
 * using method and a std::mt19937 seeded with seed, and solves the
 * weighted-sum MST for each one, in order. Returns num_snapshots cumulative
 * snapshots on snapshot_schedule; the last one is the run's front.
 *
 * The timer starts before weight generation. A snapshot's time is taken
 * once its last tree is found, and the last snapshot's time once the final
 * nondominated filtering is done, which is the run's runtime. The fronts of
 * the earlier snapshots are built after the timer stops, so snapshot work is
 * not solver time.
 ****************************************************************************/
std::vector<Snapshot> solve(const Instance &instance, unsigned num_weights,
                            const std::string &method, unsigned seed,
                            unsigned num_snapshots);

} // namespace momst
