#ifndef TUTRAST_COARSE_PATH_SEARCH_H
#define TUTRAST_COARSE_PATH_SEARCH_H

#include "minimax_search.h"

#include <array>
#include <cstddef>
#include <string>

struct CoarseFinePathResult {
    DiscretePath path;
    std::string status = "not_requested";
    std::array<int, 3> coarse_dimensions = {0, 0, 0};
    std::size_t coarse_path_points = 0;
    std::size_t corridor_nodes = 0;
    double coarse_guidance_barrier_kjmol = 0.0;
    bool coarse_guidance_barrier_available = false;
    bool corridor_used = false;
    bool fallback_full_grid = false;
};

CoarseFinePathResult search_coarse_then_refine(
    const PathGraph& fine_graph,
    PathNodeIndex start,
    PathNodeIndex target,
    const PeriodicSearchConstraint& fine_constraint,
    PathMetric metric,
    int coarse_factor,
    double refine_radius_angstrom);

#endif
