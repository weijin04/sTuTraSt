#ifndef TUTRAST_PATH_SMOOTHING_H
#define TUTRAST_PATH_SMOOTHING_H

#include "basin_labels.h"
#include "path_graph.h"

#include <string>
#include <vector>

struct PathSmoothingVertex {
    Vector3d cartesian;
    bool fixed = false;
    bool in_requested_ts = false;
};

struct PathCurveMetrics {
    double length_angstrom = 0.0;
    double curvature_proxy = 0.0;
    double maximum_energy_kjmol = 0.0;
    double integrated_energy_kjmol_angstrom = 0.0;
    double maximum_deviation_angstrom = 0.0;
};

struct PathSmoothingAttempt {
    double strength = 0.0;
    bool valid = false;
    std::string reason;
    PathCurveMetrics metrics;
};

struct PathSmoothingResult {
    std::vector<Vector3d> cartesian;
    PathCurveMetrics before;
    PathCurveMetrics after;
    std::vector<PathSmoothingAttempt> attempts;
    double accepted_strength = 0.0;
    bool applied = false;
    bool fallback = false;
};

PathSmoothingResult smooth_path_energy_aware(
    const PathGraph& graph,
    const std::vector<PathSmoothingVertex>& vertices,
    const BasinLabelGrid* basin_labels,
    int from_basin_id,
    int to_basin_id,
    int requested_ts_group_id,
    double original_maximum_energy_kjmol,
    double maximum_energy_increase_kjmol);

#endif
