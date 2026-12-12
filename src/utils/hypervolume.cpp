#include "utils/hypervolume.hpp"
#include <algorithm>
#include <pagmo/utils/hypervolume.hpp>

namespace momst {

std::vector<double>
reference_point(const std::vector<std::vector<std::vector<double>>> &fronts,
                double factor) {
    std::vector<double> reference;

    for (const auto &front : fronts) {
        for (const auto &point : front) {
            reference.resize(point.size(), 0.0);

            for (std::size_t i = 0; i < point.size(); i++) {
                reference[i] = std::max(reference[i], point[i]);
            }
        }
    }

    for (double &r : reference) {
        r *= factor;
    }

    return reference;
}

double hypervolume(const std::vector<std::vector<double>> &front,
                   const std::vector<double> &reference) {
    return pagmo::hypervolume(front, true).compute(reference);
}

} // namespace momst
