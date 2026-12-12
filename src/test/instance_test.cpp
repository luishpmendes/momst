#include "instance/instance.hpp"
#include <cassert>
#include <fstream>
#include <iostream>
#include <string>

// Usage: instance_test [<instances_directory>], default results/instances.
int main(int argc, char *argv[]) {
    const std::string directory = argc > 1 ? argv[1] : "results/instances";
    const std::string letters = "ABCDE";
    std::vector<std::string> names;

    for (unsigned n : {100u, 200u, 500u, 1000u, 2000u}) {
        for (unsigned mask = 1; mask < 32; mask++) {
            std::string name = "kro";

            for (unsigned l = 0; l < letters.size(); l++) {
                if (mask >> l & 1) {
                    name += letters[l];
                }
            }

            if (name.size() >= 5) {
                names.push_back(name + std::to_string(n));
            }
        }
    }

    assert(names.size() == 130);

    for (const auto &name : names) {
        std::ifstream ifs(directory + "/" + name + ".txt");
        momst::Instance instance;

        assert(ifs.is_open());
        ifs >> instance;
        assert(ifs);

        const auto digits = name.find_first_of("0123456789");
        const unsigned m = digits - 3, n = std::stoul(name.substr(digits));

        assert(instance.num_objectives == m);
        assert(instance.num_vertices == n);
        assert(instance.edges.size() == std::size_t(n) * (n - 1) / 2);
        assert(instance.is_valid());

        std::cout << name << " OK" << std::endl;
    }

    // kroA100 vertices 1 and 2: (1380, 939), (2848, 96) -> nint(1692.83).
    assert(momst::euc_2d({1380, 939}, {2848, 96}) == 1693.0);

    // TSPLIB's nint rounds a half up: 2.5 -> 3.
    assert(momst::euc_2d({0, 0}, {1.5, 2}) == 3.0);

    {
        std::ifstream ifs(directory + "/kroAB100.txt");
        momst::Instance instance;
        ifs >> instance;

        assert(instance.edges[0] == std::make_pair(0u, 1u));
        assert(instance.costs[0][0] == 1693.0);
    }

    std::cout << std::endl << "Instance Test PASSED" << std::endl;

    return 0;
}
