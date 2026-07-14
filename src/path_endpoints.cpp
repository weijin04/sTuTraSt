#include "path_endpoints.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace {

double squared_cartesian_distance_to_ts(
    const PathGraph& graph,
    const std::array<int, 3>& coordinate,
    const std::vector<std::uint8_t>& ts_mask) {
    const auto& geometry = graph.grid().geometry();
    const auto& dimensions = geometry.dimensions;
    double best = std::numeric_limits<double>::infinity();
    for (std::size_t node = 0; node < ts_mask.size(); ++node) {
        if (ts_mask[node] == 0) continue;
        const auto ts = graph.decode(static_cast<PathNodeIndex>(node));
        std::array<double, 3> delta = {
            static_cast<double>(coordinate[0] - ts[0]),
            static_cast<double>(coordinate[1] - ts[1]),
            static_cast<double>(coordinate[2] - ts[2])};
        for (int axis = 0; axis < 3; ++axis) {
            delta[axis] -= std::round(delta[axis] / dimensions[axis]) * dimensions[axis];
        }
        const Vector3d displacement = geometry.voxel_vectors_angstrom[0] * delta[0]
                                    + geometry.voxel_vectors_angstrom[1] * delta[1]
                                    + geometry.voxel_vectors_angstrom[2] * delta[2];
        best = std::min(best, displacement.x * displacement.x
                              + displacement.y * displacement.y
                              + displacement.z * displacement.z);
    }
    return best;
}

}  // namespace

BasinEndpointChoice select_basin_endpoint(
    const LegacyBasisSite& legacy_site,
    const BasinLabelGrid* labels,
    const PathGraph& graph,
    const std::vector<std::uint8_t>& ts_mask) {
    BasinEndpointChoice choice;
    choice.site = legacy_site;
    if (labels == nullptr) {
        choice.degenerate_minima.push_back(legacy_site.grid);
        return choice;
    }
    if (ts_mask.size() != labels->basin_ids.size()
        || std::none_of(ts_mask.begin(), ts_mask.end(),
                        [](std::uint8_t value) { return value != 0; })) {
        throw std::invalid_argument("endpoint selection requires a nonempty TS mask");
    }
    double minimum = std::numeric_limits<double>::infinity();
    for (std::size_t node = 0; node < labels->basin_ids.size(); ++node) {
        if (labels->basin_ids[node] != legacy_site.basin_id
            || labels->ts_flags[node] != 0
            || !graph.node_accessible(static_cast<PathNodeIndex>(node))) continue;
        const auto coordinate = graph.decode(static_cast<PathNodeIndex>(node));
        minimum = std::min(minimum, graph.grid().energy_at(
            coordinate[0], coordinate[1], coordinate[2]));
    }
    if (!std::isfinite(minimum)) {
        throw std::invalid_argument("basin " + std::to_string(legacy_site.basin_id)
                                    + " has no accessible non-TS endpoint");
    }
    const double tolerance = 1.0e-10 * std::max(1.0, std::abs(minimum));
    for (std::size_t node = 0; node < labels->basin_ids.size(); ++node) {
        if (labels->basin_ids[node] != legacy_site.basin_id
            || labels->ts_flags[node] != 0
            || !graph.node_accessible(static_cast<PathNodeIndex>(node))) continue;
        const auto coordinate = graph.decode(static_cast<PathNodeIndex>(node));
        const double energy = graph.grid().energy_at(
            coordinate[0], coordinate[1], coordinate[2]);
        if (std::abs(energy - minimum) <= tolerance) {
            choice.degenerate_minima.push_back(coordinate);
        }
    }
    std::sort(choice.degenerate_minima.begin(), choice.degenerate_minima.end());
    choice.site.grid = *std::min_element(
        choice.degenerate_minima.begin(), choice.degenerate_minima.end(),
        [&](const auto& left, const auto& right) {
            const double left_distance = squared_cartesian_distance_to_ts(
                graph, left, ts_mask);
            const double right_distance = squared_cartesian_distance_to_ts(
                graph, right, ts_mask);
            if (left_distance != right_distance) return left_distance < right_distance;
            return left < right;
        });
    return choice;
}
