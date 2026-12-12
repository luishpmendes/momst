#pragma once

#include <istream>
#include <ostream>
#include <utility>
#include <vector>

namespace momst {
/*****************************************************************
 * The Instance class represents an instance of the Multi-Objective
 * Minimum Spanning Tree Problem on a complete graph, with one
 * TSPLIB EUC_2D metric per objective.
 *****************************************************************/
class Instance {
  public:
    /****************************
     * The number of objectives.
     ****************************/
    unsigned num_objectives = 0;

    /**************************
     * The number of vertices.
     **************************/
    unsigned num_vertices = 0;

    /********************************************************
     * The coordinates of each vertex v under objective i,
     * coord[i][v].
     ********************************************************/
    std::vector<std::vector<std::pair<double, double>>> coord;

    /*****************************************************
     * The edges (u, v), u < v, in lexicographic order.
     *****************************************************/
    std::vector<std::pair<unsigned, unsigned>> edges;

    /*********************************************************
     * The cost of each edge e under objective i, costs[e][i].
     *********************************************************/
    std::vector<std::vector<double>> costs;

    /*******************************************************
     * The largest edge cost; kruskal sizes its exact keys
     * by it, and is_valid checks it bounds every cost.
     *******************************************************/
    double max_cost = 0.0;

  private:
    /*************************************************
     * Builds the edges and their costs from coord.
     *************************************************/
    void init();

  public:
    /***************************************************
     * Constructs a new instance.
     *
     * @param coord the coordinates of the vertices.
     ***************************************************/
    Instance(const std::vector<std::vector<std::pair<double, double>>> &coord);

    /********************************
     * Constructs an empty instance.
     ********************************/
    Instance();

    /***********************************************************
     * Verifies whether this instance is valid.
     *
     * @return true if this instance is valid; false otherwise.
     ***********************************************************/
    bool is_valid() const;

    /********************************************************
     * Standard input operator, in the motsp instance format:
     * "m n", then one line per vertex with "x y" for each
     * objective.
     ********************************************************/
    friend std::istream &operator>>(std::istream &is, Instance &instance);

    /****************************
     * Standard output operator.
     ****************************/
    friend std::ostream &operator<<(std::ostream &os,
                                    const Instance &instance);
};

/********************************************************************
 * The TSPLIB EUC_2D distance: nint(sqrt(dx^2 + dy^2)) (Reinelt 1991).
 ********************************************************************/
double euc_2d(const std::pair<double, double> &a,
              const std::pair<double, double> &b);

} // namespace momst
