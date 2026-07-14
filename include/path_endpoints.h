#ifndef TUTRAST_PATH_ENDPOINTS_H
#define TUTRAST_PATH_ENDPOINTS_H

#include "basin_labels.h"
#include "path_graph.h"
#include "path_io.h"

#include <array>
#include <cstdint>
#include <vector>

struct BasinEndpointChoice {
    LegacyBasisSite site;
    std::vector<std::array<int, 3>> degenerate_minima;
};

BasinEndpointChoice select_basin_endpoint(
    const LegacyBasisSite& legacy_site,
    const BasinLabelGrid* labels,
    const PathGraph& graph,
    const std::vector<std::uint8_t>& ts_mask);

#endif
