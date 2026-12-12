#include "utils/argument_parser.hpp"
#include "utils/hypervolume.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

// Reads every front of one instance (--pareto-0, --pareto-1, ...), sets the
// common reference point to 1.1 times their componentwise maximum and writes
// "pareto,num_nondominated,hypervolume" rows to --hypervolume and the
// reference point to --reference-point.
int main(int argc, char *argv[]) {
    Argument_Parser arg_parser(argc, argv);
    std::vector<std::string> filenames;
    std::vector<std::vector<std::vector<double>>> fronts;

    for (unsigned i = 0;
         arg_parser.option_exists("--pareto-" + std::to_string(i)); i++) {
        filenames.push_back(
            arg_parser.option_value("--pareto-" + std::to_string(i)));
    }

    if (filenames.empty() ||
        arg_parser.option_value("--hypervolume").empty() ||
        arg_parser.option_value("--reference-point").empty()) {
        std::cerr << "./hypervolume_calculator_exec "
                  << "--pareto-i <pareto_filename> "
                  << "--hypervolume <csv_filename> "
                  << "--reference-point <reference_point_filename>"
                  << std::endl;
        return 1;
    }

    for (const auto &filename : filenames) {
        std::ifstream ifs(filename);

        if (!ifs.is_open()) {
            throw std::runtime_error("File " + filename + " not found.");
        }

        fronts.emplace_back();

        for (std::string line; std::getline(ifs, line);) {
            std::istringstream iss(line);
            std::vector<double> point;

            for (double x; iss >> x;) {
                point.push_back(x);
            }

            if (!point.empty()) {
                if (!fronts.front().empty() &&
                    point.size() != fronts.front().front().size()) {
                    throw std::runtime_error("Inconsistent point dimension "
                                             "in " + filename + ".");
                }

                fronts.back().push_back(point);
            }
        }

        if (fronts.back().empty()) {
            throw std::runtime_error("File " + filename + " is empty.");
        }
    }

    const auto reference = momst::reference_point(fronts);

    std::ofstream hv_ofs(arg_parser.option_value("--hypervolume"));
    hv_ofs << std::setprecision(17) << "pareto,num_nondominated,hypervolume\n";

    for (std::size_t i = 0; i < fronts.size(); i++) {
        hv_ofs << filenames[i] << ',' << fronts[i].size() << ','
               << momst::hypervolume(fronts[i], reference) << '\n';
    }

    std::ofstream ref_ofs(arg_parser.option_value("--reference-point"));
    ref_ofs << std::setprecision(17);

    for (std::size_t i = 0; i < reference.size(); i++) {
        ref_ofs << reference[i] << (i + 1 < reference.size() ? ' ' : '\n');
    }

    if (!hv_ofs || !ref_ofs) {
        throw std::runtime_error("Error writing the hypervolume files.");
    }

    return 0;
}
