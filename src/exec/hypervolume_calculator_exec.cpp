#include "utils/argument_parser.hpp"
#include "utils/hypervolume.hpp"
#include "utils/snapshots.hpp"
#include <iostream>
#include <map>

// Reads every run file of one instance (--snapshots-0, --snapshots-1, ...),
// as written by weighted_sum_solver_exec, sets the common reference point to
// 1.1 times the componentwise maximum over every snapshot of every file, and
// writes "file,snapshot,num_weights,time_seconds,num_nondominated,hypervolume"
// rows to --hypervolume and the reference point to --reference-point,
// each written under a temporary name and renamed, the CSV last.
int main(int argc, char *argv[]) {
    Argument_Parser arg_parser(argc, argv);
    std::vector<std::string> filenames;
    std::vector<std::vector<momst::Snapshot>> runs;
    std::vector<std::vector<std::vector<double>>> fronts;
    std::size_t dimension = 0;

    for (unsigned i = 0;
         arg_parser.option_exists("--snapshots-" + std::to_string(i)); i++) {
        filenames.push_back(
            arg_parser.option_value("--snapshots-" + std::to_string(i)));
    }

    if (filenames.empty() ||
        arg_parser.option_value("--hypervolume").empty() ||
        arg_parser.option_value("--reference-point").empty()) {
        std::cerr << "./hypervolume_calculator_exec "
                  << "--snapshots-i <snapshots_filename> "
                  << "--hypervolume <csv_filename> "
                  << "--reference-point <reference_point_filename>"
                  << std::endl;
        return 1;
    }

    for (const auto &filename : filenames) {
        runs.push_back(momst::read_snapshots(filename, dimension));

        for (const auto &snapshot : runs.back()) {
            fronts.push_back(snapshot.front);
        }
    }

    const auto reference = momst::reference_point(fronts);

    // The reference point is published first, so an existing CSV implies the
    // reference point of the same computation.
    momst::write_atomically(arg_parser.option_value("--reference-point"),
                     [&](std::ostream &os) {
        for (std::size_t i = 0; i < reference.size(); i++) {
            os << reference[i] << (i + 1 < reference.size() ? ' ' : '\n');
        }
    });

    // The deterministic methods repeat their fronts in every run.
    std::map<std::vector<std::vector<double>>, double> cache;

    momst::write_atomically(arg_parser.option_value("--hypervolume"),
                     [&](std::ostream &os) {
        os << "file,snapshot,num_weights,time_seconds,num_nondominated,"
              "hypervolume\n";

        for (std::size_t i = 0; i < runs.size(); i++) {
            for (std::size_t j = 0; j < runs[i].size(); j++) {
                const auto &snapshot = runs[i][j];
                auto it = cache.find(snapshot.front);

                if (it == cache.end()) {
                    it = cache.emplace(snapshot.front,
                                       momst::hypervolume(snapshot.front,
                                                          reference))
                             .first;
                }

                os << filenames[i] << ',' << j << ',' << snapshot.num_weights
                   << ',' << snapshot.time_seconds << ','
                   << snapshot.front.size() << ',' << it->second << '\n';
            }
        }
    });

    return 0;
}
