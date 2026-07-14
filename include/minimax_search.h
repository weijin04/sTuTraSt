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

DiscretePath reverse_periodic_path(const DiscretePath& input);

DiscretePath minimax_search(const PathGraph& graph,
                            PathNodeIndex start,
                            const std::vector<PathNodeIndex>& targets,
                            PathMetric metric = PathMetric::Minimax);

struct PeriodicSearchConstraint {
    PeriodicImage required_target_image;
    int image_extent = 1;
    std::vector<std::uint8_t> forbidden_nodes;
    std::vector<std::uint8_t> required_region;
    std::vector<std::uint8_t> pre_region_nodes;
    std::vector<std::uint8_t> post_region_nodes;
    bool require_region_passage = false;
    bool enforce_ordered_regions = false;
};

DiscretePath minimax_search_periodic(
    const PathGraph& graph,
    PathNodeIndex start,
    PathNodeIndex target,
    const PeriodicSearchConstraint& constraint,
    PathMetric metric = PathMetric::Minimax);

// Single-pass bounded search used by QC to establish whether a strictly lower
// path exists under an alternate region mask.
DiscretePath minimax_search_periodic_bounded(
    const PathGraph& graph,
    PathNodeIndex start,
    PathNodeIndex target,
    const PeriodicSearchConstraint& constraint,
    double maximum_energy_kjmol);

#endif
