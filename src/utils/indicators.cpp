#include "utils/indicators.hpp"
#include "utils/hypervolume.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace momst {

namespace {

bool dominates(const std::vector<double> &a, const std::vector<double> &b) {
    bool strictly = false;

    for (std::size_t i = 0; i < a.size(); i++) {
        if (a[i] > b[i]) {
            return false;
        }

        strictly = strictly || a[i] < b[i];
    }

    return strictly;
}

} // namespace

std::vector<double> primal_bound(const Instance &instance) {
    std::vector<double> bound(instance.num_objectives, 0.0);
    const std::size_t num_edges = instance.num_vertices - 1;

    if (instance.num_vertices < 2 || instance.costs.size() < num_edges) {
        throw std::invalid_argument("An instance needs two vertices.");
    }

    std::vector<double> costs(instance.costs.size());

    for (unsigned i = 0; i < instance.num_objectives; i++) {
        for (std::size_t e = 0; e < costs.size(); e++) {
            costs[e] = instance.costs[e][i];
        }

        std::nth_element(costs.begin(), costs.begin() + num_edges,
                         costs.end(), std::greater<double>());
        bound[i] = std::accumulate(costs.begin(), costs.begin() + num_edges,
                                   0.0);
    }

    return bound;
}

void crowding_sort(std::vector<std::vector<double>> &points) {
    const std::size_t n = points.size();

    if (n <= 1) {
        return;
    }

    const double infinity = std::numeric_limits<double>::max();
    std::vector<double> distance(n, 0.0);
    std::vector<unsigned> order(n);
    std::iota(order.begin(), order.end(), 0u);

    for (std::size_t m = 0; m < points.front().size(); m++) {
        std::sort(order.begin(), order.end(), [&points, m](unsigned a, unsigned b) {
            return points[a][m] < points[b][m];
        });

        const double f_min = points[order.front()][m];
        const double f_max = points[order.back()][m];
        distance[order.front()] = infinity;
        distance[order.back()] = infinity;

        for (std::size_t i = 1; i + 1 < n; i++) {
            const unsigned index = order[i];

            if (std::fabs(f_max - f_min) <
                std::numeric_limits<double>::epsilon()) {
                distance[index] = infinity;
            } else if (distance[index] < infinity) {
                distance[index] += (points[order[i + 1]][m] -
                                    points[order[i - 1]][m]) /
                                   (f_max - f_min);
            }
        }
    }

    std::vector<std::pair<double, unsigned>> aux(n);

    for (std::size_t i = 0; i < n; i++) {
        aux[i] = {distance[order[i]], order[i]};
    }

    std::sort(aux.begin(), aux.end(),
              std::greater<std::pair<double, unsigned>>());

    std::vector<std::vector<double>> sorted(n);

    for (std::size_t i = 0; i < n; i++) {
        sorted[i] = std::move(points[aux[i].second]);
    }

    points = std::move(sorted);
}

std::vector<std::vector<double>>
reference_front(std::vector<std::vector<double>> points, std::size_t max_size) {
    std::sort(points.begin(), points.end());
    points.erase(std::unique(points.begin(), points.end()), points.end());

    // A dominator precedes the point in lexicographic order, and a dropped
    // dominator is itself dominated by a kept point, so comparing with the
    // kept points suffices.
    std::vector<std::vector<double>> front;

    for (auto &point : points) {
        if (std::none_of(front.begin(), front.end(),
                         [&point](const std::vector<double> &kept) {
                             return dominates(kept, point);
                         })) {
            front.push_back(std::move(point));
        }
    }

    if (front.size() > max_size) {
        crowding_sort(front);
        front.resize(max_size);
    }

    return front;
}

double bounded_hypervolume(const std::vector<std::vector<double>> &front,
                           const std::vector<double> &reference) {
    std::vector<std::vector<double>> inside;

    for (const auto &point : front) {
        bool strictly = true;

        for (std::size_t i = 0; i < point.size(); i++) {
            strictly = strictly && point[i] < reference[i];
        }

        if (strictly) {
            inside.push_back(point);
        }
    }

    return inside.empty() ? 0.0 : hypervolume(inside, reference);
}

double igd_plus(const std::vector<std::vector<double>> &reference_front,
                const std::vector<std::vector<double>> &front) {
    if (reference_front.empty() || front.empty()) {
        throw std::invalid_argument("IGD+ needs two nonempty fronts.");
    }

    double sum = 0.0;

    for (const auto &z : reference_front) {
        double best = std::numeric_limits<double>::infinity();

        for (const auto &a : front) {
            double squared = 0.0;

            for (std::size_t i = 0; i < z.size(); i++) {
                const double delta = std::max(a[i] - z[i], 0.0);
                squared += delta * delta;
            }

            best = std::min(best, squared);
        }

        sum += std::sqrt(best);
    }

    return sum / static_cast<double>(reference_front.size());
}

} // namespace momst
