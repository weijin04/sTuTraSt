#ifndef TUTRAST_BIDIRECTIONAL_PATH_SEARCH_H
#define TUTRAST_BIDIRECTIONAL_PATH_SEARCH_H

#include "minimax_search.h"

#include <cstddef>

struct BidirectionalPathResult {
    DiscretePath path;
    std::size_t meeting_candidates_tested = 0;
    std::size_t successful_joins = 0;
};

// Search from both basin endpoints toward the specified TS region. Each result
// is joined at one exact TS node/image and reconstructed in the original
// start-image coordinate system.
BidirectionalPathResult search_bidirectional_via_region(
    const PathGraph& graph,
    PathNodeIndex start,
    PathNodeIndex target,
    const PeriodicSearchConstraint& constraint,
    PathMetric metric = PathMetric::Minimax);

#endif
