#include "solver/weighted_sum_solver.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <pagmo/utils/multi_objective.hpp>
#include <random>
#include <stdexcept>

namespace {

const std::vector<std::string> methods = {
    "barycentric", "canonical barycentric", "grid", "low discrepancy",
    "random"};
// The study's weight counts per number of objectives; "grid" needs
// C(H + m - 1, m - 1) weights.
const std::map<unsigned, std::vector<unsigned>> counts = {
    {2, {21, 45, 91, 190, 378}},
    {3, {21, 45, 91, 190, 378}},
    {4, {20, 35, 84, 165, 364}},
    {5, {15, 35, 70, 210, 330}}};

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

double dot(const std::vector<double> &a, const std::vector<double> &b) {
    double result = 0.0;

    for (std::size_t i = 0; i < a.size(); i++) {
        result += a[i] * b[i];
    }

    return result;
}

momst::Instance random_instance(unsigned m, unsigned n, int max_coordinate,
                                std::mt19937 &rng) {
    std::uniform_int_distribution<int> coordinate(0, max_coordinate);
    std::vector<std::vector<std::pair<double, double>>> coord(m);

    for (auto &objective : coord) {
        for (unsigned v = 0; v < n; v++) {
            objective.emplace_back(coordinate(rng), coordinate(rng));
        }
    }

    return momst::Instance(coord);
}

// The objective vectors of every spanning tree of the complete graph, decoded
// from all n^(n-2) Pruefer sequences.
std::vector<std::vector<double>>
all_spanning_trees(const momst::Instance &instance) {
    const unsigned n = instance.num_vertices, m = instance.num_objectives;
    std::vector<std::vector<std::size_t>> index(n, std::vector<std::size_t>(n));
    std::vector<std::vector<double>> trees;
    std::vector<unsigned> sequence(n - 2, 0);

    for (std::size_t e = 0; e < instance.edges.size(); e++) {
        const auto [u, v] = instance.edges[e];
        index[u][v] = index[v][u] = e;
    }

    for (std::size_t k = 0; k < sequence.size();) {
        std::vector<unsigned> degree(n, 1);
        std::vector<double> f(m, 0.0);
        const auto add = [&](unsigned u, unsigned v) {
            for (unsigned i = 0; i < m; i++) {
                f[i] += instance.costs[index[u][v]][i];
            }
        };

        for (unsigned x : sequence) {
            degree[x]++;
        }

        for (unsigned x : sequence) {
            unsigned leaf = 0;

            while (degree[leaf] != 1) {
                leaf++;
            }

            add(leaf, x);
            degree[leaf]--;
            degree[x]--;
        }

        unsigned u = 0;

        while (degree[u] != 1) {
            u++;
        }

        unsigned v = u + 1;

        while (degree[v] != 1) {
            v++;
        }

        add(u, v);
        trees.push_back(f);

        // Next sequence, as a base-n counter.
        for (k = 0; k < sequence.size() && ++sequence[k] == n; k++) {
            sequence[k] = 0;
        }
    }

    return trees;
}

} // namespace

int main() {
    // (a) CLRS 3e, Figure 23.1, with vertices a..i numbered 0..8.
    momst::Instance clrs;
    clrs.num_objectives = 1;
    clrs.num_vertices = 9;
    clrs.edges = {{0, 1}, {0, 7}, {1, 2}, {1, 7}, {2, 3}, {2, 5}, {2, 8},
                  {3, 4}, {3, 5}, {4, 5}, {5, 6}, {6, 7}, {6, 8}, {7, 8}};
    clrs.costs = {{4}, {8},  {8},  {11}, {7}, {4}, {2},
                  {9}, {14}, {10}, {2},  {1}, {6}, {7}};
    clrs.max_cost = 14;

    assert(clrs.is_valid());
    assert(momst::kruskal(clrs, {1.0}) == std::vector<double>{37.0});

    std::cout << "CLRS Figure 23.1 OK" << std::endl;

    // Large costs: the exact keys scale down with max_cost instead of
    // overflowing. A triangle with sides 1e7, 2e7 and nint(sqrt(5) 1e7).
    const momst::Instance large(std::vector<std::vector<std::pair<double, double>>>(
        2, {{0, 0}, {1e7, 0}, {0, 2e7}}));

    assert(large.is_valid() && large.max_cost == 22360680.0);
    assert(momst::kruskal(large, {0.3, 0.7}) == (std::vector<double>{3e7, 3e7}));
    assert(momst::kruskal(large, {1.0, 0.0}) == (std::vector<double>{3e7, 3e7}));

    std::cout << "Large costs OK" << std::endl;

    // (b) Brute force on small instances whose coordinates in 0..9 make
    // ties frequent: every weighted-sum tree must reach the minimum of
    // lambda . f over all spanning trees and be Pareto-optimal, and each
    // snapshot of solve must hold every distinct tree of its weights so far.
    std::mt19937 rng(20261211);

    for (unsigned m : {2u, 3u, 4u, 5u}) {
        for (unsigned t = 0; t < 10; t++) {
            const momst::Instance instance = random_instance(m, 6, 9, rng);
            const auto trees = all_spanning_trees(instance);

            assert(instance.is_valid());
            assert(trees.size() == 1296);

            for (const auto &method : methods) {
                for (unsigned k : counts.at(m)) {
                    std::mt19937 weights_rng(t);
                    std::vector<std::vector<double>> points;

                    for (const auto &lambda : pagmo::decomposition_weights(
                             m, k, method, weights_rng)) {
                        const auto f = momst::kruskal(instance, lambda);
                        double best = std::numeric_limits<double>::infinity();

                        for (const auto &tree : trees) {
                            best = std::min(best, dot(lambda, tree));
                            assert(!dominates(tree, f));
                        }

                        assert(dot(lambda, f) <= best + 1e-9);
                        points.push_back(f);
                    }

                    const auto snapshots = momst::solve(instance, k, method, t, 5);
                    const auto schedule = momst::snapshot_schedule(k, 5);

                    assert(snapshots.size() == 5);

                    for (std::size_t j = 0; j < snapshots.size(); j++) {
                        auto prefix = std::vector<std::vector<double>>(
                            points.begin(),
                            points.begin() + snapshots[j].num_weights);
                        std::sort(prefix.begin(), prefix.end());
                        prefix.erase(std::unique(prefix.begin(), prefix.end()),
                                     prefix.end());

                        // Every tree is Pareto-optimal, so the snapshot keeps
                        // all distinct ones found so far.
                        assert(snapshots[j].num_weights == schedule[j]);
                        assert(snapshots[j].front == prefix);
                        assert(snapshots[j].time_seconds >= 0.0);
                        assert(j == 0 || snapshots[j].time_seconds >=
                                             snapshots[j - 1].time_seconds);
                    }
                }
            }
        }

        std::cout << "Brute force m = " << m << " OK" << std::endl;
    }

    // (c) Nondominated filtering with duplicates and dominated points.
    using Points = std::vector<std::vector<double>>;

    assert(momst::non_dominated(
               {{3, 3}, {1, 5}, {2, 2}, {2, 2}, {5, 1}, {4, 4}, {1, 6}}) ==
           (Points{{1, 5}, {2, 2}, {5, 1}}));
    assert(momst::non_dominated({{2, 2}, {2, 2}}) == (Points{{2, 2}}));
    assert(momst::non_dominated(
               {{2, 2, 3}, {1, 2, 3}, {3, 1, 1}, {1, 2, 3}}) ==
           (Points{{1, 2, 3}, {3, 1, 1}}));

    std::cout << "Nondominated filtering OK" << std::endl;

    // (d) Every method yields exactly k weights on the simplex for every
    // count of the study, grid included.
    for (unsigned m : {2u, 3u, 4u, 5u}) {
        for (const auto &method : methods) {
            for (unsigned k : counts.at(m)) {
                std::mt19937 weights_rng(1);
                const auto weights =
                    pagmo::decomposition_weights(m, k, method, weights_rng);

                assert(weights.size() == k);

                for (const auto &lambda : weights) {
                    double sum = 0.0;

                    assert(lambda.size() == m);

                    for (double x : lambda) {
                        assert(x >= 0.0);
                        sum += x;
                    }

                    assert(std::abs(sum - 1.0) < 1e-12);
                }
            }
        }
    }

    std::cout << "Weights OK" << std::endl;

    // (e) Determinism: a run repeats exactly for a fixed seed, only "random"
    // depends on the seed.
    const momst::Instance instance = random_instance(3, 30, 4000, rng);

    for (const auto &method : methods) {
        std::mt19937 rng_1(1), rng_2(2);
        const bool same_weights =
            pagmo::decomposition_weights(3, 91, method, rng_1) ==
            pagmo::decomposition_weights(3, 91, method, rng_2);

        const auto run_1 = momst::solve(instance, 91, method, 7, 5);
        const auto run_2 = momst::solve(instance, 91, method, 7, 5);

        for (std::size_t j = 0; j < 5; j++) {
            assert(run_1[j].num_weights == run_2[j].num_weights);
            assert(run_1[j].front == run_2[j].front);
        }

        assert(same_weights == (method != "random"));
    }

    std::cout << "Determinism OK" << std::endl;

    // (f) The snapshot schedule: ../motsp's geometric recurrence, from 1 to
    // k, strictly increasing, for every count of the study and edge cases.
    using Schedule = std::vector<unsigned>;

    assert(momst::snapshot_schedule(15, 5) == (Schedule{1, 2, 4, 8, 15}));
    assert(momst::snapshot_schedule(21, 5) == (Schedule{1, 2, 4, 9, 21}));
    assert(momst::snapshot_schedule(378, 5) == (Schedule{1, 4, 18, 82, 378}));
    assert(momst::snapshot_schedule(5, 5) == (Schedule{1, 2, 3, 4, 5}));
    assert(momst::snapshot_schedule(7, 1) == (Schedule{7}));

    for (unsigned k = 5; k <= 400; k++) {
        const auto schedule = momst::snapshot_schedule(k, 5);

        assert(schedule.size() == 5);
        assert(schedule.front() == 1 && schedule.back() == k);

        for (std::size_t j = 1; j < schedule.size(); j++) {
            assert(schedule[j] > schedule[j - 1]);
        }
    }

    bool thrown = false;

    try {
        momst::snapshot_schedule(4, 5);
    } catch (const std::invalid_argument &) {
        thrown = true;
    }

    assert(thrown);

    std::cout << "Snapshot schedule OK" << std::endl;

    // (g) The two barycentric variants coincide for two objectives, where the
    // complementary simplex is the canonical one.
    for (unsigned k = 2; k <= 400; k++) {
        std::mt19937 rng_1(1), rng_2(1);

        assert(pagmo::decomposition_weights(2, k, "canonical barycentric",
                                            rng_1) ==
               pagmo::decomposition_weights(2, k, "barycentric", rng_2));
    }

    std::cout << "Barycentric variants coincide for m = 2 OK" << std::endl;

    std::cout << std::endl << "Weighted Sum Solver Test PASSED" << std::endl;

    return 0;
}
