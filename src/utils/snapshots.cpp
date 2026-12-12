#include "utils/snapshots.hpp"
#include <limits>
#include <sstream>

namespace momst {

std::vector<Snapshot> read_snapshots(const std::string &filename,
                                     std::size_t &dimension) {
    std::ifstream ifs(filename);

    if (!ifs.is_open()) {
        throw std::runtime_error("File " + filename + " not found.");
    }

    std::vector<Snapshot> snapshots;
    Snapshot snapshot;
    std::size_t num_points;

    while (ifs >> snapshot.num_weights >> snapshot.time_seconds >>
           num_points) {
        ifs.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
        snapshot.front.assign(num_points, {});

        for (auto &point : snapshot.front) {
            std::string line;
            std::getline(ifs, line);
            std::istringstream iss(line);

            for (double x; iss >> x;) {
                point.push_back(x);
            }

            if (dimension == 0) {
                dimension = point.size();
            }

            if (point.empty() || point.size() != dimension) {
                throw std::runtime_error("Bad point in " + filename + ".");
            }
        }

        if (snapshot.front.empty()) {
            throw std::runtime_error("Empty snapshot in " + filename + ".");
        }

        snapshots.push_back(snapshot);
    }

    if (!ifs.eof() || snapshots.empty()) {
        throw std::runtime_error("Malformed file " + filename + ".");
    }

    return snapshots;
}

} // namespace momst
