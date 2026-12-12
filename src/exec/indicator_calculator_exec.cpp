#include "utils/argument_parser.hpp"
#include "utils/indicators.hpp"
#include "utils/snapshots.hpp"
#include <iostream>
#include <limits>
#include <map>
#include <utility>

// Reads one instance (--instance) and every run file of it (--snapshots-0,
// --snapshots-1, ...), as written by weighted_sum_solver_exec, and computes
// ../motsp's indicators against one reference front:
//   reference point r = momst::primal_bound(instance);
//   reference front R = the distinct nondominated points of the union of
//     every snapshot of every file, crowding-truncated to
//     --max-num-solutions (500);
//   HVR(A) = HV(A, r) / HV(R, r);
//   NIGD+(A) = IGD+(R, A) / IGD+(R, {r}).
// Writes R to --reference-front, r and the normalizers to --reference, and
// "file,snapshot,num_weights,time_seconds,num_nondominated,hypervolume,hvr,
// nigd_plus" rows to --indicators, each under a temporary name and renamed,
// the CSV last. Run files are only read.
int main(int argc, char *argv[]) {
    Argument_Parser arg_parser(argc, argv);
    std::vector<std::string> filenames;

    for (unsigned i = 0;
         arg_parser.option_exists("--snapshots-" + std::to_string(i)); i++) {
        filenames.push_back(
            arg_parser.option_value("--snapshots-" + std::to_string(i)));
    }

    if (filenames.empty() || arg_parser.option_value("--instance").empty() ||
        arg_parser.option_value("--reference-front").empty() ||
        arg_parser.option_value("--reference").empty() ||
        arg_parser.option_value("--indicators").empty()) {
        std::cerr << "./indicator_calculator_exec "
                  << "--instance <instance_filename> "
                  << "--snapshots-i <snapshots_filename> "
                  << "[--max-num-solutions <500>] "
                  << "--reference-front <front_filename> "
                  << "--reference <reference_filename> "
                  << "--indicators <csv_filename>" << std::endl;
        return 1;
    }

    const std::size_t max_num_solutions =
        arg_parser.option_exists("--max-num-solutions")
            ? std::stoul(arg_parser.option_value("--max-num-solutions"))
            : 500;
    momst::Instance instance;
    std::ifstream ifs(arg_parser.option_value("--instance"));

    if (!(ifs >> instance) || !instance.is_valid()) {
        throw std::runtime_error("Bad instance " +
                                 arg_parser.option_value("--instance") + ".");
    }

    std::vector<std::vector<momst::Snapshot>> runs;
    std::vector<std::vector<double>> points;
    std::size_t dimension = 0;

    for (const auto &filename : filenames) {
        runs.push_back(momst::read_snapshots(filename, dimension));

        for (const auto &snapshot : runs.back()) {
            points.insert(points.end(), snapshot.front.begin(),
                          snapshot.front.end());
        }
    }

    if (dimension != instance.num_objectives) {
        throw std::runtime_error("Run files do not match the instance.");
    }

    const auto reference = momst::primal_bound(instance);
    const auto union_front = momst::reference_front(
        std::move(points), std::numeric_limits<std::size_t>::max());
    const auto front = momst::reference_front(union_front, max_num_solutions);
    const double reference_hypervolume =
        momst::bounded_hypervolume(front, reference);
    const double reference_igd_plus = momst::igd_plus(front, {reference});

    if (!(reference_hypervolume > 0.0) || !(reference_igd_plus > 0.0)) {
        throw std::runtime_error("Degenerate reference front.");
    }

    momst::write_atomically(
        arg_parser.option_value("--reference-front"), [&](std::ostream &os) {
            for (const auto &point : front) {
                for (std::size_t i = 0; i < point.size(); i++) {
                    os << point[i] << (i + 1 < point.size() ? ' ' : '\n');
                }
            }
        });

    momst::write_atomically(
        arg_parser.option_value("--reference"), [&](std::ostream &os) {
            os << "reference_point";

            for (double r : reference) {
                os << ' ' << r;
            }

            os << "\nreference_hypervolume " << reference_hypervolume
               << "\nreference_igd_plus " << reference_igd_plus
               << "\nnum_nondominated " << union_front.size()
               << "\nnum_retained " << front.size() << '\n';
        });

    // The deterministic methods repeat their fronts in every run.
    std::map<std::vector<std::vector<double>>, std::pair<double, double>> cache;

    momst::write_atomically(
        arg_parser.option_value("--indicators"), [&](std::ostream &os) {
            os << "file,snapshot,num_weights,time_seconds,num_nondominated,"
                  "hypervolume,hvr,nigd_plus\n";

            for (std::size_t i = 0; i < runs.size(); i++) {
                for (std::size_t j = 0; j < runs[i].size(); j++) {
                    const auto &snapshot = runs[i][j];
                    auto it = cache.find(snapshot.front);

                    if (it == cache.end()) {
                        it = cache
                                 .emplace(snapshot.front,
                                          std::make_pair(
                                              momst::bounded_hypervolume(
                                                  snapshot.front, reference),
                                              momst::igd_plus(front,
                                                              snapshot.front)))
                                 .first;
                    }

                    os << filenames[i] << ',' << j << ','
                       << snapshot.num_weights << ',' << snapshot.time_seconds
                       << ',' << snapshot.front.size() << ','
                       << it->second.first << ','
                       << it->second.first / reference_hypervolume << ','
                       << it->second.second / reference_igd_plus << '\n';
                }
            }
        });

    return 0;
}
