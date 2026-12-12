#include "solver/weighted_sum_solver.hpp"
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <pagmo/utils/multi_objective.hpp>
#include <random>
#include <tuple>

namespace momst {

namespace {

/*******************************************************************
 * Disjoint-set forest with union by rank and path compression,
 * exactly as MAKE-SET, UNION, LINK and FIND-SET in CLRS 3e, p. 571.
 *******************************************************************/
class Disjoint_Set_Forest {
    std::vector<unsigned> p, rank;

    void link(unsigned x, unsigned y) {
        if (this->rank[x] > this->rank[y]) {
            this->p[y] = x;
        } else {
            this->p[x] = y;

            if (this->rank[x] == this->rank[y]) {
                this->rank[y]++;
            }
        }
    }

  public:
    // MAKE-SET for every vertex.
    explicit Disjoint_Set_Forest(unsigned n) : p(n), rank(n, 0) {
        std::iota(this->p.begin(), this->p.end(), 0u);
    }

    unsigned find_set(unsigned x) {
        if (x != this->p[x]) {
            this->p[x] = this->find_set(this->p[x]);
        }

        return this->p[x];
    }

    void union_sets(unsigned x, unsigned y) {
        this->link(this->find_set(x), this->find_set(y));
    }
};

} // namespace

std::vector<double> kruskal(const Instance &instance,
                            const std::vector<double> &lambda) {
    const unsigned m = instance.num_objectives, n = instance.num_vertices;
    // The key lambda . c(e) is computed exactly, as 2^S lambda . c(e) in
    // __int128: a floating-point sum would split real ties by rounding and
    // skip the tie key. The weights sum to 1, so no key exceeds max_cost, and
    // S = 125 - floor(log2(max_cost)) keeps every partial sum below 2^127;
    // lambda_i 2^S is an exact integer unless 0 < lambda_i < 2^(52 - S).
    const int scale = 125 - std::ilogb(std::max(instance.max_cost, 1.0));
    std::vector<__int128> scaled(m);

    for (unsigned i = 0; i < m; i++) {
        const double x = std::ldexp(lambda[i], scale);

        if (x != std::floor(x)) {
            throw std::invalid_argument("Weight " + std::to_string(lambda[i]) +
                                        " is too small for an exact key.");
        }

        scaled[i] = static_cast<__int128>(x);
    }

    std::vector<std::tuple<__int128, double, std::size_t>> order(
        instance.edges.size());

    for (std::size_t e = 0; e < instance.edges.size(); e++) {
        __int128 key = 0;
        double tie = 0.0;

        for (unsigned i = 0; i < m; i++) {
            key += scaled[i] * static_cast<long>(instance.costs[e][i]);
            tie += instance.costs[e][i];
        }

        order[e] = {key, tie, e};
    }

    std::sort(order.begin(), order.end());

    Disjoint_Set_Forest forest(n);
    std::vector<double> f(m, 0.0);
    unsigned num_tree_edges = 0;

    // MST-KRUSKAL, lines 5-8; it stops once the tree spans every vertex,
    // since no later edge can join two distinct trees.
    for (std::size_t k = 0; k < order.size() && num_tree_edges + 1 < n; k++) {
        const std::size_t e = std::get<2>(order[k]);
        const auto [u, v] = instance.edges[e];

        if (forest.find_set(u) != forest.find_set(v)) {
            for (unsigned i = 0; i < m; i++) {
                f[i] += instance.costs[e][i];
            }

            forest.union_sets(u, v);
            num_tree_edges++;
        }
    }

    assert(num_tree_edges + 1 == n);

    return f;
}

std::vector<std::vector<double>>
non_dominated(std::vector<std::vector<double>> points) {
    std::sort(points.begin(), points.end());
    points.erase(std::unique(points.begin(), points.end()), points.end());

    // pagmo's sorting needs at least two points.
    if (points.size() < 2) {
        return points;
    }

    // Bound to a local: in C++17 a range-for over std::get<0>(f())[0] would
    // outlive the temporary tuple.
    const auto fronts = std::get<0>(pagmo::fast_non_dominated_sorting(points));
    std::vector<std::vector<double>> front;

    for (auto i : fronts[0]) {
        front.push_back(points[i]);
    }

    return front;
}

std::vector<unsigned> snapshot_schedule(unsigned num_weights,
                                        unsigned num_snapshots) {
    if (num_snapshots < 1 || num_weights < num_snapshots) {
        throw std::invalid_argument("Need 1 <= num_snapshots <= num_weights.");
    }

    if (num_snapshots == 1) {
        return {num_weights};
    }

    std::vector<unsigned> schedule = {1};

    for (unsigned j = 1; j < num_snapshots; j++) {
        const double factor =
            std::pow(double(num_weights) / schedule.back(),
                     1.0 / double(num_snapshots - j));
        const unsigned next = std::lround(schedule.back() * factor);

        schedule.push_back(
            std::clamp(next, schedule.back() + 1,
                       num_weights - (num_snapshots - 1 - j)));
    }

    return schedule;
}

std::vector<Snapshot> solve(const Instance &instance, unsigned num_weights,
                            const std::string &method, unsigned seed,
                            unsigned num_snapshots) {
    const auto schedule = snapshot_schedule(num_weights, num_snapshots);
    const auto start = std::chrono::steady_clock::now();
    const auto elapsed = [&start]() {
        return std::chrono::duration<double>(
                   std::chrono::steady_clock::now() - start)
            .count();
    };
    std::mt19937 rng(seed);
    std::vector<std::vector<double>> points;
    std::vector<Snapshot> snapshots;

    for (const auto &lambda : pagmo::decomposition_weights(
             instance.num_objectives, num_weights, method, rng)) {
        points.push_back(kruskal(instance, lambda));

        if (snapshots.size() + 1 < schedule.size() &&
            points.size() == schedule[snapshots.size()]) {
            snapshots.push_back({unsigned(points.size()), elapsed(), {}});
        }
    }

    auto front = non_dominated(points);
    snapshots.push_back({num_weights, elapsed(), std::move(front)});

    for (std::size_t j = 0; j + 1 < snapshots.size(); j++) {
        snapshots[j].front = non_dominated(
            {points.begin(), points.begin() + snapshots[j].num_weights});
    }

    return snapshots;
}

} // namespace momst
