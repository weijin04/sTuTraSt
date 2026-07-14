#include "path_quality.h"

#include <cmath>
#include <cstdlib>
#include <vector>

namespace {
void require(bool condition) { if (!condition) std::abort(); }
}

int main() {
    require(polyline_has_self_intersection(
        {{0.0, 0.0, 0.0}, {1.0, 1.0, 0.0},
         {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}}, 1.0e-12));
    require(!polyline_has_self_intersection(
        {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0},
         {2.0, 0.0, 0.0}, {3.0, 0.0, 0.0}}, 1.0e-12));
    require(polyline_has_self_intersection(
        {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0},
         {1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}, 1.0e-12));

    const GridGeometry geometry = GridGeometry::create(
        {5, 1, 1}, {}, {{{1.0, 0.0, 0.0},
                         {0.0, 1.0, 0.0},
                         {0.0, 0.0, 1.0}}}, 1);
    std::vector<double> energy = {1.0e6, 0.0, 0.0, 0.0, 0.0};
    PotentialGrid potential(geometry, energy);
    PathGraph graph(potential, {NeighborConnectivity::Six, 10.0, 0.25});
    const auto clearance = compute_hard_mask_clearance(graph);
    require(clearance.has_hard_mask);
    require(std::abs(clearance.node_clearance_angstrom[1] - 0.5) < 1.0e-12);
    require(std::abs(clearance.node_clearance_angstrom[2] - 1.5) < 1.0e-12);
    require(std::abs(clearance.node_clearance_angstrom[4] - 0.5) < 1.0e-12);
    return 0;
}
