#include "instance/instance.hpp"
#include <cassert>
#include <fstream>
#include <iostream>
#include <string>

int main() {
    const std::string letters = "ABCDE";
    std::vector<std::string> names;

    for (unsigned a = 0; a < letters.size(); a++) {
        for (unsigned b = a + 1; b < letters.size(); b++) {
            names.push_back(std::string("kro") + letters[a] + letters[b] +
                            "100");

            for (unsigned c = b + 1; c < letters.size(); c++) {
                names.push_back(std::string("kro") + letters[a] + letters[b] +
                                letters[c] + "100");
            }
        }
    }

    names.push_back("kroAB150");
    names.push_back("kroAB200");

    assert(names.size() == 22);

    for (const auto &name : names) {
        std::ifstream ifs("instances/" + name + ".txt");
        momst::Instance instance;

        assert(ifs.is_open());
        ifs >> instance;
        assert(ifs);

        const auto digits = name.find_first_of("0123456789");
        const unsigned m = digits - 3, n = std::stoul(name.substr(digits));

        assert(instance.num_objectives == m);
        assert(instance.num_vertices == n);
        assert(instance.edges.size() == n * (n - 1) / 2);
        assert(instance.is_valid());

        std::cout << name << " OK" << std::endl;
    }

    // kroA100 vertices 1 and 2: (1380, 939), (2848, 96) -> nint(1692.83).
    assert(momst::euc_2d({1380, 939}, {2848, 96}) == 1693.0);

    // TSPLIB's nint rounds a half up: 2.5 -> 3.
    assert(momst::euc_2d({0, 0}, {1.5, 2}) == 3.0);

    {
        std::ifstream ifs("instances/kroAB100.txt");
        momst::Instance instance;
        ifs >> instance;

        assert(instance.edges[0] == std::make_pair(0u, 1u));
        assert(instance.costs[0][0] == 1693.0);
    }

    std::cout << std::endl << "Instance Test PASSED" << std::endl;

    return 0;
}
