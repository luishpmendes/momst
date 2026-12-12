#include "solver/weighted_sum_solver.hpp"
#include "utils/argument_parser.hpp"
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

// One run: writes the nondominated front to --pareto and prints the elapsed
// seconds of weight generation, every Kruskal call and the nondominated
// filtering. Reading the instance and writing the front are not timed.
int main(int argc, char *argv[]) {
    Argument_Parser arg_parser(argc, argv);

    for (const std::string option :
         {"--instance", "--method", "--num-weights", "--seed", "--pareto"}) {
        if (arg_parser.option_value(option).empty()) {
            std::cerr << "./weighted_sum_solver_exec "
                      << "--instance <instance_filename> "
                      << "--method <barycentric|grid|'low discrepancy'|random> "
                      << "--num-weights <num_weights> --seed <seed> "
                      << "--pareto <pareto_filename>" << std::endl;
            return 1;
        }
    }

    momst::Instance instance;
    std::ifstream ifs(arg_parser.option_value("--instance"));

    if (!(ifs >> instance) || !instance.is_valid()) {
        throw std::runtime_error("Error reading file " +
                                 arg_parser.option_value("--instance") + ".");
    }

    const std::string method = arg_parser.option_value("--method");
    const unsigned num_weights =
        std::stoul(arg_parser.option_value("--num-weights"));
    const unsigned seed = std::stoul(arg_parser.option_value("--seed"));

    const auto start = std::chrono::steady_clock::now();
    const auto front = momst::solve(instance, num_weights, method, seed);
    const std::chrono::duration<double> elapsed =
        std::chrono::steady_clock::now() - start;

    std::ofstream ofs(arg_parser.option_value("--pareto"));
    ofs << std::setprecision(17);

    for (const auto &point : front) {
        for (std::size_t i = 0; i < point.size(); i++) {
            ofs << point[i] << (i + 1 < point.size() ? ' ' : '\n');
        }
    }

    if (!ofs) {
        throw std::runtime_error("Error writing file " +
                                 arg_parser.option_value("--pareto") + ".");
    }

    std::cout << std::setprecision(9) << elapsed.count() << std::endl;

    return 0;
}
