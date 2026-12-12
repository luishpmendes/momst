#pragma once

#include "solver/weighted_sum_solver.hpp"
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

namespace momst {

/****************************************************************************
 * Reads the snapshots of one run file, as written by
 * weighted_sum_solver_exec: blocks of "num_weights time_seconds num_points"
 * followed by num_points lines of objective values. dimension, 0 until the
 * first point is read, is set by it and checked against every later point,
 * across calls too. Throws on a missing, empty or malformed file.
 ****************************************************************************/
std::vector<Snapshot> read_snapshots(const std::string &filename,
                                     std::size_t &dimension);

/***************************************************************
 * Writes to <filename>.tmp, then renames, so the file appears
 * only once complete.
 ***************************************************************/
template <typename Write>
void write_atomically(const std::string &filename, Write write) {
    const std::string tmp = filename + ".tmp";
    std::ofstream ofs(tmp);
    ofs << std::setprecision(17);
    write(ofs);
    ofs.close();

    if (!ofs || std::rename(tmp.c_str(), filename.c_str()) != 0) {
        throw std::runtime_error("Error writing file " + filename + ".");
    }
}

} // namespace momst
