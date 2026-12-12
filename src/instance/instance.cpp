#include "instance/instance.hpp"
#include <cmath>
#include <iomanip>

namespace momst {

double euc_2d(const std::pair<double, double> &a,
              const std::pair<double, double> &b) {
    const double dx = a.first - b.first, dy = a.second - b.second;
    // TSPLIB's nint(x) is (int)(x + 0.5); distances are never negative.
    return static_cast<double>(
        static_cast<long>(std::sqrt(dx * dx + dy * dy) + 0.5));
}

void Instance::init() {
    this->edges.clear();
    this->costs.clear();
    this->max_cost = 0.0;

    for (unsigned u = 0; u < this->num_vertices; u++) {
        for (unsigned v = u + 1; v < this->num_vertices; v++) {
            std::vector<double> cost(this->num_objectives);

            for (unsigned i = 0; i < this->num_objectives; i++) {
                cost[i] = euc_2d(this->coord[i][u], this->coord[i][v]);
                this->max_cost = std::max(this->max_cost, cost[i]);
            }

            this->edges.emplace_back(u, v);
            this->costs.push_back(cost);
        }
    }
}

Instance::Instance(
    const std::vector<std::vector<std::pair<double, double>>> &coord)
    : num_objectives(coord.size()), num_vertices(coord.front().size()),
      coord(coord) {
    this->init();
}

Instance::Instance() {}

bool Instance::is_valid() const {
    if (this->num_objectives < 1 || this->num_vertices < 2 ||
        this->edges.size() != this->costs.size()) {
        return false;
    }

    for (unsigned e = 0; e < this->edges.size(); e++) {
        const auto [u, v] = this->edges[e];

        if (u >= v || v >= this->num_vertices ||
            this->costs[e].size() != this->num_objectives) {
            return false;
        }

        for (double cost : this->costs[e]) {
            if (!(cost >= 0.0) || cost != std::floor(cost) ||
                cost > this->max_cost) {
                return false;
            }
        }
    }

    return true;
}

std::istream &operator>>(std::istream &is, Instance &instance) {
    is >> instance.num_objectives >> instance.num_vertices;

    if (!is) {
        return is;
    }

    instance.coord = std::vector<std::vector<std::pair<double, double>>>(
        instance.num_objectives,
        std::vector<std::pair<double, double>>(instance.num_vertices));

    for (unsigned v = 0; v < instance.num_vertices; v++) {
        for (unsigned i = 0; i < instance.num_objectives; i++) {
            is >> instance.coord[i][v].first >> instance.coord[i][v].second;
        }
    }

    if (is) {
        instance.init();
    }

    return is;
}

std::ostream &operator<<(std::ostream &os, const Instance &instance) {
    // The default precision (6) would round coordinates with more digits.
    os << std::setprecision(17) << instance.num_objectives << ' ' << instance.num_vertices
       << std::endl;

    for (unsigned v = 0; v < instance.num_vertices; v++) {
        for (unsigned i = 0; i < instance.num_objectives; i++) {
            os << instance.coord[i][v].first << ' '
               << instance.coord[i][v].second
               << (i + 1 < instance.num_objectives ? ' ' : '\n');
        }
    }

    return os;
}

} // namespace momst
