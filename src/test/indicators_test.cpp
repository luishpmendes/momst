#include "utils/indicators.hpp"
#include <cassert>
#include <cmath>
#include <iostream>

using Front = std::vector<std::vector<double>>;

int main() {
    // Objective 0: a 3-4-5 triangle, so the two largest edges give 5 + 4.
    // Objective 1: collinear points with edges 1, 2 and 1, so 2 + 1.
    const momst::Instance triangle({{{0, 0}, {3, 0}, {0, 4}},
                                    {{0, 0}, {1, 0}, {2, 0}}});
    assert(momst::primal_bound(triangle) == std::vector<double>({9, 3}));

    // IGD+: the reference points are each one unit short of (1, 1); fronts
    // on or beyond them are at 0; (3, 4) is 5 away from the origin.
    assert(momst::igd_plus({{0, 1}, {1, 0}}, {{1, 1}}) == 1.0);
    assert(momst::igd_plus({{0, 1}, {1, 0}}, {{0, 2}, {2, 0}}) == 1.0);
    assert(momst::igd_plus({{0, 1}, {1, 0}}, {{0, 1}, {1, 0}}) == 0.0);
    assert(momst::igd_plus({{0, 1}, {1, 0}}, {{0, 0}}) == 0.0);
    assert(momst::igd_plus({{0, 0}}, {{3, 4}}) == 5.0);

    // Duplicates go, (2, 3) is dominated, the rest is in lexicographic order.
    assert(momst::reference_front({{2, 2}, {1, 3}, {2, 2}, {3, 1}, {2, 3}, {1, 3}},
                                  500) == Front({{1, 3}, {2, 2}, {3, 1}}));

    // Crowding distances on x + y = 10: the extremes are infinite, then
    // (6, 4) 1.6, (2, 8) 1.0 and (1, 9) 0.4, so three points keep the
    // extremes, last index first as in NSBRKGA, and (6, 4).
    const Front line = {{0, 10}, {1, 9}, {2, 8}, {6, 4}, {10, 0}};
    assert(momst::reference_front(line, 3) == Front({{10, 0}, {0, 10}, {6, 4}}));
    assert(momst::reference_front(line, 5) == line);

    // (5, 1) does not dominate (4, 4), so only the 3 x 3 box of (1, 1) counts.
    assert(momst::bounded_hypervolume({{1, 1}, {5, 1}}, {4, 4}) == 9.0);
    assert(momst::bounded_hypervolume({{4, 1}, {5, 5}}, {4, 4}) == 0.0);

    std::cout << "Indicators Test PASSED" << std::endl;

    return 0;
}
