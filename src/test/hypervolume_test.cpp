#include "utils/hypervolume.hpp"
#include <cassert>
#include <cmath>
#include <iostream>

int main() {
    // Rectangles of widths 1, 1, 1 and heights 1, 2, 3 under (4, 4).
    assert(momst::hypervolume({{1, 3}, {2, 2}, {3, 1}}, {4, 4}) == 6.0);

    // One box of sides 1, 2, 3.
    assert(momst::hypervolume({{1, 1, 1}}, {2, 3, 4}) == 6.0);

    const auto reference = momst::reference_point({{{1, 3}, {2, 2}}, {{3, 1}}});

    assert(reference.size() == 2);
    assert(std::abs(reference[0] - 3.3) < 1e-12);
    assert(std::abs(reference[1] - 3.3) < 1e-12);

    // 1 * 0.3 + 1 * 1.3 + 0.3 * 2.3.
    assert(std::abs(momst::hypervolume({{1, 3}, {2, 2}, {3, 1}}, reference) -
                    2.29) < 1e-12);

    std::cout << "Hypervolume Test PASSED" << std::endl;

    return 0;
}
