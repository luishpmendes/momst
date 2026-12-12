#pragma once

#include <vector>

namespace momst {

/***************************************************************
 * Returns factor times the componentwise maximum over every
 * point of every front.
 ***************************************************************/
std::vector<double>
reference_point(const std::vector<std::vector<std::vector<double>>> &fronts,
                double factor = 1.1);

/***********************************************************
 * Returns the raw hypervolume of front, for minimization,
 * with respect to reference, computed by pagmo::hypervolume.
 ***********************************************************/
double hypervolume(const std::vector<std::vector<double>> &front,
                   const std::vector<double> &reference);

} // namespace momst
