#include "instance/instance.hpp"
#include "utils/argument_parser.hpp"
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

// Reads one TSPLIB EUC_2D file per objective (--instance-0, --instance-1, ...)
// and writes the combined MOMST instance to the standard output.
int main(int argc, char *argv[]) {
    Argument_Parser arg_parser(argc, argv);
    std::vector<std::vector<std::pair<double, double>>> coord;

    for (unsigned i = 0;
         arg_parser.option_exists("--instance-" + std::to_string(i)); i++) {
        const std::string filename =
            arg_parser.option_value("--instance-" + std::to_string(i));
        std::ifstream ifs(filename);

        if (!ifs.is_open()) {
            throw std::runtime_error("File " + filename + " not found.");
        }

        std::string line, edge_weight_type;
        unsigned dimension = 0;

        // Header lines are "KEY : VALUE" up to NODE_COORD_SECTION.
        while (std::getline(ifs, line) &&
               line.rfind("NODE_COORD_SECTION", 0) != 0) {
            const auto colon = line.find(':');

            if (colon != std::string::npos) {
                std::string key, value;
                std::istringstream(line.substr(0, colon)) >> key;
                std::istringstream(line.substr(colon + 1)) >> value;

                if (key == "EDGE_WEIGHT_TYPE") {
                    edge_weight_type = value;
                } else if (key == "DIMENSION") {
                    dimension = std::stoul(value);
                }
            }
        }

        if (edge_weight_type != "EUC_2D") {
            throw std::runtime_error(filename + " is not EUC_2D.");
        }

        coord.emplace_back();

        for (unsigned v = 0; v < dimension; v++) {
            unsigned id;
            double x, y;

            if (!(ifs >> id >> x >> y) || id != v + 1) {
                throw std::runtime_error("Bad node " + std::to_string(v + 1) +
                                         " in " + filename + ".");
            }

            coord.back().emplace_back(x, y);
        }

        if (dimension == 0 || dimension != coord.front().size()) {
            throw std::runtime_error(filename +
                                     " has a different or zero DIMENSION.");
        }
    }

    if (coord.size() < 2) {
        std::cerr << "./instance_parser_exec --instance-0 <tsp_filename> "
                  << "--instance-1 <tsp_filename> [--instance-2 ...]"
                  << std::endl;
        return 1;
    }

    std::cout << momst::Instance(coord);

    return 0;
}
