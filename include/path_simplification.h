#ifndef TUTRAST_PATH_SIMPLIFICATION_H
#define TUTRAST_PATH_SIMPLIFICATION_H

#include "path_graph.h"

#include <cstddef>
#include <vector>

struct SimplificationVertex {
    Vector3d unwrapped_grid_coordinate;
    Vector3d cartesian;
    PeriodicImage image;
    double energy_kjmol = 0.0;
    int basin_id = 0;
    int ts_group_id = 0;
    bool in_requested_ts = false;
};

struct PathSimplificationResult {
    std::vector<std::size_t> retained_indices;
    std::size_t removed_points = 0;
    double maximum_checked_energy_kjmol = 0.0;
};

PathSimplificationResult simplify_path_energy_aware(
    const PathGraph& graph,
    const std::vector<SimplificationVertex>& vertices,
    double original_maximum_energy_kjmol,
    double maximum_energy_increase_kjmol);

#endif
