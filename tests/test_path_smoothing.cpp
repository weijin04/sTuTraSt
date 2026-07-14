#include "path_smoothing.h"

#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

namespace {

void require(bool condition) {
    if (!condition) std::abort();
}

std::vector<PathSmoothingVertex> corner_vertices() {
    return {{{0.0, 2.0, 0.0}, true, false},
            {{1.0, 2.0, 0.0}, false, false},
            {{1.0, 3.0, 0.0}, false, true},
            {{2.0, 3.0, 0.0}, true, false}};
}

}  // namespace

int main() {
    const GridGeometry geometry = GridGeometry::create(
        {4, 4, 1}, {}, {{{1.0, 0.0, 0.0},
                         {0.0, 1.0, 0.0},
                         {0.0, 0.0, 1.0}}}, 1);
    std::vector<double> open_energy(16, 0.0);
    PotentialGrid open_potential(geometry, open_energy);
    PathGraph open_graph(open_potential, {NeighborConnectivity::TwentySix, 10.0, 0.25});
    const auto open = smooth_path_energy_aware(
        open_graph, corner_vertices(), nullptr, 1, 2, 1, 0.0, 0.0);
    require(open.applied);
    require(!open.fallback);
    require(open.accepted_strength > 0.0);
    require(open.after.length_angstrom <= open.before.length_angstrom);
    require(open.after.curvature_proxy <= open.before.curvature_proxy);

    BasinLabelGrid labels;
    labels.dimensions = {4, 4, 1};
    labels.source_grid_sha256 = std::string(64, '0');
    labels.basin_ids.assign(16, 1);
    labels.ts_group_ids.assign(16, 0);
    labels.ts_flags.assign(16, 0);
    labels.energies_kjmol.assign(16, 0.0);
    for (int x = 0; x < 4; ++x) labels.basin_ids[x + 4 * 3] = 2;
    labels.ts_group_ids[1 + 4 * 3] = 1;
    labels.ts_flags[1 + 4 * 3] = 1;
    auto ordered_vertices = corner_vertices();
    ordered_vertices[2].fixed = true;
    const auto ordered = smooth_path_energy_aware(
        open_graph, ordered_vertices, &labels, 1, 2, 1, 0.0, 0.0);
    require(ordered.applied);
    require(!ordered.fallback);

    const GridGeometry skew_geometry = GridGeometry::create(
        {4, 4, 1}, {}, {{{1.0, 0.0, 0.0},
                         {0.4, 1.0, 0.0},
                         {0.0, 0.0, 1.0}}}, 1);
    PotentialGrid skew_potential(skew_geometry, open_energy);
    PathGraph skew_graph(skew_potential, {NeighborConnectivity::TwentySix, 10.0, 0.25});
    auto skew_vertices = ordered_vertices;
    const std::vector<Vector3d> skew_grid = {
        {0.0, 2.0, 0.0}, {1.0, 2.0, 0.0},
        {1.0, 3.0, 0.0}, {2.0, 3.0, 0.0}};
    for (std::size_t index = 0; index < skew_vertices.size(); ++index) {
        skew_vertices[index].cartesian = skew_geometry.grid_to_cartesian(skew_grid[index]);
    }
    const auto skew = smooth_path_energy_aware(
        skew_graph, skew_vertices, &labels, 1, 2, 1, 0.0, 0.0);
    require(skew.applied);
    require(!skew.fallback);

    std::vector<double> blocked_energy(16, 0.0);
    blocked_energy[2 + 4 * 2] = 1.0e6;
    PotentialGrid blocked_potential(geometry, blocked_energy);
    PathGraph blocked_graph(blocked_potential, {NeighborConnectivity::TwentySix, 10.0, 0.25});
    const auto blocked = smooth_path_energy_aware(
        blocked_graph, corner_vertices(), nullptr, 1, 2, 1, 0.0, 0.0);
    require(!blocked.applied);
    require(blocked.fallback);
    require(blocked.accepted_strength == 0.0);
    require(blocked.attempts.size() == 4);
    for (const auto& attempt : blocked.attempts) {
        require(!attempt.valid);
        require(std::isfinite(attempt.metrics.maximum_energy_kjmol));
        require(std::isfinite(attempt.metrics.length_angstrom));
    }

    std::vector<double> rollback_energy(16, 0.0);
    rollback_energy[2 + 4 * 2] = 20.0;
    PotentialGrid rollback_potential(geometry, rollback_energy);
    PathGraph rollback_graph(
        rollback_potential, {NeighborConnectivity::TwentySix, 100.0, 0.25});
    const auto rollback = smooth_path_energy_aware(
        rollback_graph, corner_vertices(), nullptr, 1, 2, 1, 0.0, 0.5);
    require(rollback.applied);
    require(!rollback.fallback);
    require(rollback.accepted_strength > 0.0);
    require(rollback.accepted_strength < 0.5);
    require(!rollback.attempts.front().valid);
    return 0;
}
