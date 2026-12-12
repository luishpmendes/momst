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
 * fully deterministic. The first key is a floating-point sum, so the claim
 * holds up to its rounding: equal real keys that round apart skip the tie key.
 **************************************************************************/
std::vector<double> kruskal(const Instance &instance,
                            const std::vector<double> &lambda);

/************************************************************
 * Returns the distinct nondominated points of points, for
 * minimization, in lexicographic order.
 ************************************************************/
std::vector<std::vector<double>>
non_dominated(std::vector<std::vector<double>> points);

/****************************************************************************
 * Generates num_weights weight vectors with pagmo::decomposition_weights,
 * using method and a std::mt19937 seeded with seed, solves the weighted-sum
 * MST for each one and returns the distinct nondominated objective vectors.
 ****************************************************************************/
std::vector<std::vector<double>> solve(const Instance &instance,
                                       unsigned num_weights,
                                       const std::string &method,
                                       unsigned seed);

} // namespace momst
