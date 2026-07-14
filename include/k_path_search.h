#ifndef TUTRAST_K_PATH_SEARCH_H
#define TUTRAST_K_PATH_SEARCH_H

#include "minimax_search.h"

#include <cstddef>
#include <vector>

struct KPathCandidate {
    DiscretePath path;
    double minimum_hausdorff_distance_angstrom = 0.0;
    double maximum_overlap_fraction = 0.0;
};

struct KPathSearchResult {
    std::vector<KPathCandidate> candidates;
    std::size_t searches_attempted = 0;
    bool search_budget_exhausted = false;
};

// Generate distinct alternatives without materializing the full grid adjacency.
// Each deviation search forbids one interior node of an accepted path and
// reuses the predecessor-based periodic minimax solver.
KPathSearchResult search_topologically_distinct_paths(
    const PathGraph& graph,
    PathNodeIndex start,
    PathNodeIndex target,
    const PeriodicSearchConstraint& constraint,
    PathMetric metric,
    int requested_paths,
    std::size_t maximum_deviation_searches = 4096);

#endif
