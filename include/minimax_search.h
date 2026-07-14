#ifndef TUTRAST_MINIMAX_SEARCH_H
#define TUTRAST_MINIMAX_SEARCH_H

#include "path_graph.h"

#include <array>
#include <limits>
#include <vector>

enum class PathMetric {
    Minimax,
    Lexicographic,
};

struct PathCost {
    double maximum_energy_kjmol = std::numeric_limits<double>::infinity();
    double integrated_energy_kjmol_angstrom = std::numeric_limits<double>::infinity();
    double path_length_angstrom = std::numeric_limits<double>::infinity();
    double curvature_proxy = std::numeric_limits<double>::infinity();
};

struct DiscretePath {
    bool found = false;
    PathCost cost;
    std::vector<PathNodeIndex> nodes;
    std::vector<PeriodicImage> images;
};

DiscretePath minimax_search(const PathGraph& graph,
                            PathNodeIndex start,
                            const std::vector<PathNodeIndex>& targets,
                            PathMetric metric = PathMetric::Lexicographic);

#endif
