#include "solver/weighted_sum_solver.hpp"
#include <algorithm>
#include <cassert>
#include <numeric>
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
    std::vector<std::tuple<double, double, std::size_t>> order(
        instance.edges.size());

    for (std::size_t e = 0; e < instance.edges.size(); e++) {
        double key = 0.0, tie = 0.0;

        for (unsigned i = 0; i < m; i++) {
            key += lambda[i] * instance.costs[e][i];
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

std::vector<std::vector<double>> solve(const Instance &instance,
                                       unsigned num_weights,
                                       const std::string &method,
                                       unsigned seed) {
    std::mt19937 rng(seed);
    std::vector<std::vector<double>> points;

    for (const auto &lambda : pagmo::decomposition_weights(
             instance.num_objectives, num_weights, method, rng)) {
        points.push_back(kruskal(instance, lambda));
    }

    return non_dominated(std::move(points));
}

} // namespace momst
