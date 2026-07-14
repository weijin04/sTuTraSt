#include "path_endpoints.h"

#include <cstdlib>
#include <vector>

namespace {

void require(bool condition) {
    if (!condition) std::abort();
}

}  // namespace

int main() {
    const GridGeometry geometry = GridGeometry::create(
        {5, 1, 1}, {}, {{{1.0, 0.0, 0.0},
                         {0.0, 1.0, 0.0},
                         {0.0, 0.0, 1.0}}}, 1);
    PotentialGrid potential(geometry, {0.0, 0.0, 5.0, 1.0, 2.0});
    PathGraph graph(potential, {NeighborConnectivity::Six, 10.0, 0.25});
    BasinLabelGrid labels;
    labels.dimensions = {5, 1, 1};
    labels.source_grid_sha256 = std::string(64, '0');
    labels.basin_ids = {1, 1, 1, 2, 2};
    labels.ts_group_ids = {0, 0, 7, 0, 0};
    labels.ts_flags = {0, 0, 1, 0, 0};
    labels.energies_kjmol = {0.0, 0.0, 5.0, 1.0, 2.0};
    std::vector<std::uint8_t> ts_mask(5, 0);
    ts_mask[2] = 1;

    LegacyBasisSite legacy;
    legacy.basis_id = 1;
    legacy.grid = {0, 0, 0};
    legacy.basin_id = 1;
    const BasinEndpointChoice choice = select_basin_endpoint(
        legacy, &labels, graph, ts_mask);
    require(choice.degenerate_minima.size() == 2);
    require(choice.degenerate_minima[0] == std::array<int, 3>{0, 0, 0});
    require(choice.degenerate_minima[1] == std::array<int, 3>{1, 0, 0});
    require(choice.site.grid == std::array<int, 3>{1, 0, 0});

    const BasinEndpointChoice compatibility = select_basin_endpoint(
        legacy, nullptr, graph, ts_mask);
    require(compatibility.site.grid == legacy.grid);
    require(compatibility.degenerate_minima.size() == 1);
    return 0;
}
