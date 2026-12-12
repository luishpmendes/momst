#pragma once

#include "instance/instance.hpp"
#include <cstddef>
#include <vector>

namespace momst {

/****************************************************************************
 * Per objective, the sum of the num_vertices - 1 largest edge costs: an
 * upper bound on the cost of every spanning tree, the MST analogue of
 * ../motsp's Instance::primal_bound (the n largest arc costs, for a tour).
 * It is the reference point of HVR and NIGD+.
 ****************************************************************************/
std::vector<double> primal_bound(const Instance &instance);

/****************************************************************************
 * Sorts points by descending NSGA-II crowding distance, boundary points
 * first: a port of NSBRKGA::Population::crowdingSort
 * (../nsbrkga/nsbrkga/nsbrkga.hpp), with its ties broken the same way, by
 * descending index.
 ****************************************************************************/
void crowding_sort(std::vector<std::vector<double>> &points);

/****************************************************************************
 * The distinct nondominated points of points, for minimization, in
 * lexicographic order; when there are more than max_size, the first
 * max_size after crowding_sort, as ../motsp's
 * Solver::update_best_individuals with max_num_solutions.
 ****************************************************************************/
std::vector<std::vector<double>>
reference_front(std::vector<std::vector<double>> points, std::size_t max_size);

/****************************************************************************
 * The hypervolume of the points of front that strictly dominate reference,
 * or 0 if none does, as ../motsp's compute_hypervolume.
 ****************************************************************************/
double bounded_hypervolume(const std::vector<std::vector<double>> &front,
                           const std::vector<double> &reference);

/****************************************************************************
 * IGD+ (Ishibuchi et al. 2015): the mean, over z in reference_front, of the
 * minimum over a in front of ||max(a - z, 0)||_2, as ../motsp's
 * modified_inverted_generational_distance. Throws on an empty argument.
 ****************************************************************************/
double igd_plus(const std::vector<std::vector<double>> &reference_front,
                const std::vector<std::vector<double>> &front);

} // namespace momst
