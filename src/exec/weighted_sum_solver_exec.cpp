#include "solver/weighted_sum_solver.hpp"
#include "utils/argument_parser.hpp"
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

// One run: writes its five cumulative snapshots to --snapshots and prints the
// run's runtime, the elapsed seconds of the last snapshot. Each snapshot is a
// "num_weights time_seconds num_points" line followed by its points. Reading
// the instance and writing the file are not timed. The file appears only once
// complete (written to <file>.tmp, then renamed), so a rerun can skip every
// run whose file exists.
int main(int argc, char *argv[]) {
    Argument_Parser arg_parser(argc, argv);

    for (const std::string option : {"--instance", "--method", "--num-weights",
                                     "--seed", "--snapshots"}) {
        if (arg_parser.option_value(option).empty()) {
            std::cerr << "./weighted_sum_solver_exec "
                      << "--instance <instance_filename> "
                      << "--method <barycentric|'canonical barycentric'|grid|'low discrepancy'|random> "
                      << "--num-weights <num_weights> --seed <seed> "
                      << "--snapshots <snapshots_filename>" << std::endl;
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
    const auto snapshots = momst::solve(instance, num_weights, method, seed, 5);

    const std::string filename = arg_parser.option_value("--snapshots");
    const std::string tmp = filename + ".tmp";
    std::ofstream ofs(tmp);
    ofs << std::setprecision(17);

    for (const auto &snapshot : snapshots) {
        ofs << snapshot.num_weights << ' ' << snapshot.time_seconds << ' '
            << snapshot.front.size() << '\n';

        for (const auto &point : snapshot.front) {
            for (std::size_t i = 0; i < point.size(); i++) {
                ofs << point[i] << (i + 1 < point.size() ? ' ' : '\n');
            }
        }
    }

    ofs.close();

    if (!ofs || std::rename(tmp.c_str(), filename.c_str()) != 0) {
        throw std::runtime_error("Error writing file " + filename + ".");
    }

    std::cout << std::setprecision(9) << snapshots.back().time_seconds
              << std::endl;

    return 0;
}
