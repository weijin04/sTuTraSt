#include "path_smoothing.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace {

double norm(const Vector3d& value) {
    return std::sqrt(value.x * value.x + value.y * value.y + value.z * value.z);
}

double dot(const Vector3d& left, const Vector3d& right) {
    return left.x * right.x + left.y * right.y + left.z * right.z;
}

PathNodeIndex nearest_grid_node(const PathGraph& graph,
                                const Vector3d& unwrapped_grid) {
    const auto& geometry = graph.grid().geometry();
    const Vector3d cartesian = geometry.grid_to_cartesian(unwrapped_grid);
    const std::array<int, 3> base = {
        static_cast<int>(std::floor(unwrapped_grid.x)),
        static_cast<int>(std::floor(unwrapped_grid.y)),
        static_cast<int>(std::floor(unwrapped_grid.z))};
    double best_distance = std::numeric_limits<double>::infinity();
    std::array<int, 3> best = base;
    for (int radius = 1; radius <= 32; radius *= 2) {
        std::array<int, 3> best_offset = {};
        for (int dz = -radius; dz <= radius + 1; ++dz) {
            for (int dy = -radius; dy <= radius + 1; ++dy) {
                for (int dx = -radius; dx <= radius + 1; ++dx) {
                    const std::array<int, 3> candidate = {
                        base[0] + dx, base[1] + dy, base[2] + dz};
                    const Vector3d candidate_cartesian = geometry.grid_to_cartesian(
                        {static_cast<double>(candidate[0]), static_cast<double>(candidate[1]),
                         static_cast<double>(candidate[2])});
                    const double distance = norm(candidate_cartesian - cartesian);
                    if (distance < best_distance) {
                        best_distance = distance;
                        best = candidate;
                        best_offset = {dx, dy, dz};
                    }
                }
            }
        }
        const bool on_boundary = std::any_of(
            best_offset.begin(), best_offset.end(), [radius](int offset) {
                return offset == -radius || offset == radius + 1;
            });
        if (!on_boundary) return graph.encode(best[0], best[1], best[2]);
    }
    return graph.encode(best[0], best[1], best[2]);
}

struct Evaluation {
    bool accessible = true;
    bool ordered_regions = true;
    bool passed_requested_ts = false;
    PathCurveMetrics metrics;
};

Evaluation evaluate_curve(const PathGraph& graph,
                          const std::vector<Vector3d>& points,
                          const std::vector<Vector3d>& original,
                          const BasinLabelGrid* labels,
                          int from_basin,
                          int to_basin,
                          int requested_ts_group) {
    Evaluation result;
    const auto& geometry = graph.grid().geometry();
    const auto& dimensions = geometry.dimensions;
    const double maximum_spacing = geometry.shortest_voxel_length() * 0.5;
    const double requested_spacing = graph.options().edge_sampling_spacing_angstrom > 0.0
        ? graph.options().edge_sampling_spacing_angstrom : maximum_spacing;
    const double spacing = std::min(maximum_spacing, requested_spacing);
    result.metrics.maximum_energy_kjmol = -std::numeric_limits<double>::infinity();
    for (std::size_t index = 0; index < points.size(); ++index) {
        result.metrics.maximum_deviation_angstrom = std::max(
            result.metrics.maximum_deviation_angstrom, norm(points[index] - original[index]));
        if (index == 0) continue;
        const Vector3d delta = points[index] - points[index - 1];
        const double length = norm(delta);
        result.metrics.length_angstrom += length;
        const int segments = std::max(1, static_cast<int>(std::ceil(length / spacing)));
        double previous_energy = 0.0;
        for (int sample = 0; sample <= segments; ++sample) {
            const double progress = static_cast<double>(sample) / segments;
            const Vector3d cartesian = points[index - 1] * (1.0 - progress)
                                     + points[index] * progress;
            const Vector3d fractional = geometry.cartesian_to_fractional(cartesian);
            const Vector3d grid_coordinate = {
                fractional.x * dimensions[0], fractional.y * dimensions[1],
                fractional.z * dimensions[2]};
            const EnergySample energy = graph.grid().interpolate(
                {grid_coordinate.x, grid_coordinate.y, grid_coordinate.z},
                graph.options().hard_mask_energy_kjmol);
            if (!energy.accessible) {
                result.accessible = false;
                return result;
            }
            result.metrics.maximum_energy_kjmol = std::max(
                result.metrics.maximum_energy_kjmol, energy.energy_kjmol);
            if (sample > 0) {
                result.metrics.integrated_energy_kjmol_angstrom
                    += 0.5 * (previous_energy + energy.energy_kjmol)
                     * (length / segments);
            }
            previous_energy = energy.energy_kjmol;
            if (labels != nullptr) {
                const std::size_t node = static_cast<std::size_t>(
                    nearest_grid_node(graph, grid_coordinate));
                const bool selected_ts = labels->ts_group_ids[node] == requested_ts_group;
                if (selected_ts) {
                    result.passed_requested_ts = true;
                } else {
                    const bool ordinary = labels->ts_group_ids[node] == 0
                                       && labels->ts_flags[node] == 0;
                    const int expected = result.passed_requested_ts ? to_basin : from_basin;
                    if (!ordinary || labels->basin_ids[node] != expected) {
                        result.ordered_regions = false;
                    }
                }
            }
        }
    }
    for (std::size_t index = 1; index + 1 < points.size(); ++index) {
        const Vector3d incoming = points[index] - points[index - 1];
        const Vector3d outgoing = points[index + 1] - points[index];
        const double incoming_length = norm(incoming);
        const double outgoing_length = norm(outgoing);
        if (incoming_length > 0.0 && outgoing_length > 0.0) {
            const double cosine = std::clamp(
                dot(incoming, outgoing) / (incoming_length * outgoing_length), -1.0, 1.0);
            result.metrics.curvature_proxy += std::acos(cosine);
        }
    }
    if (labels == nullptr) result.passed_requested_ts = true;
    return result;
}

std::vector<Vector3d> fair_points(const std::vector<PathSmoothingVertex>& vertices,
                                  double strength,
                                  double maximum_deviation) {
    std::vector<Vector3d> original;
    original.reserve(vertices.size());
    for (const auto& vertex : vertices) original.push_back(vertex.cartesian);
    std::vector<Vector3d> current = original;
    for (int iteration = 0; iteration < 4; ++iteration) {
        std::vector<Vector3d> next = current;
        for (std::size_t index = 1; index + 1 < current.size(); ++index) {
            if (vertices[index].fixed) continue;
            const Vector3d average = (current[index - 1] + current[index + 1]) * 0.5;
            Vector3d candidate = current[index] * (1.0 - strength) + average * strength;
            const Vector3d displacement = candidate - original[index];
            const double displacement_length = norm(displacement);
            if (displacement_length > maximum_deviation) {
                candidate = original[index]
                          + displacement * (maximum_deviation / displacement_length);
            }
            next[index] = candidate;
        }
        current = std::move(next);
    }
    return current;
}

}  // namespace

PathSmoothingResult smooth_path_energy_aware(
    const PathGraph& graph,
    const std::vector<PathSmoothingVertex>& vertices,
    const BasinLabelGrid* basin_labels,
    int from_basin_id,
    int to_basin_id,
    int requested_ts_group_id,
    double original_maximum_energy_kjmol,
    double maximum_energy_increase_kjmol) {
    if (vertices.size() < 2 || from_basin_id <= 0 || to_basin_id <= 0
        || requested_ts_group_id <= 0 || maximum_energy_increase_kjmol < 0.0
        || !std::isfinite(original_maximum_energy_kjmol)
        || !std::isfinite(maximum_energy_increase_kjmol)) {
        throw std::invalid_argument("invalid energy-aware smoothing request");
    }
    PathSmoothingResult result;
    std::vector<Vector3d> original;
    original.reserve(vertices.size());
    for (const auto& vertex : vertices) original.push_back(vertex.cartesian);
    const Evaluation before = evaluate_curve(
        graph, original, original, basin_labels, from_basin_id, to_basin_id,
        requested_ts_group_id);
    if (!before.accessible || !before.ordered_regions || !before.passed_requested_ts) {
        throw std::runtime_error("input polyline failed smoothing pre-validation");
    }
    result.before = before.metrics;
    const bool movable = std::any_of(vertices.begin() + 1, vertices.end() - 1,
                                     [](const PathSmoothingVertex& vertex) {
                                         return !vertex.fixed;
                                     });
    if (!movable || before.metrics.curvature_proxy <= 1.0e-14) {
        result.cartesian = original;
        result.after = before.metrics;
        return result;
    }
    constexpr std::array<double, 4> strengths = {0.5, 0.25, 0.125, 0.0625};
    const double numerical_tolerance = 1.0e-10
        * std::max(1.0, std::abs(original_maximum_energy_kjmol));
    for (const double strength : strengths) {
        const auto candidate = fair_points(
            vertices, strength, graph.grid().geometry().shortest_voxel_length() * strength);
        const Evaluation evaluation = evaluate_curve(
            graph, candidate, original, basin_labels, from_basin_id, to_basin_id,
            requested_ts_group_id);
        PathSmoothingAttempt attempt;
        attempt.strength = strength;
        attempt.metrics = evaluation.metrics;
        if (!evaluation.accessible) {
            attempt.reason = "hard_mask";
        } else if (!evaluation.ordered_regions || !evaluation.passed_requested_ts) {
            attempt.reason = "region_topology";
        } else if (evaluation.metrics.maximum_energy_kjmol
                   > original_maximum_energy_kjmol + maximum_energy_increase_kjmol
                     + numerical_tolerance) {
            attempt.reason = "barrier_increase";
        } else if (evaluation.metrics.integrated_energy_kjmol_angstrom
                   > before.metrics.integrated_energy_kjmol_angstrom
                     + maximum_energy_increase_kjmol * before.metrics.length_angstrom
                     + numerical_tolerance) {
            attempt.reason = "integrated_energy_increase";
        } else if (evaluation.metrics.length_angstrom
                   > before.metrics.length_angstrom + 1.0e-10) {
            attempt.reason = "length_increase";
        } else if (evaluation.metrics.curvature_proxy
                   > before.metrics.curvature_proxy + 1.0e-10) {
            attempt.reason = "curvature_increase";
        } else {
            attempt.valid = true;
            attempt.reason = "accepted";
        }
        result.attempts.push_back(attempt);
        if (attempt.valid) {
            result.cartesian = candidate;
            result.after = evaluation.metrics;
            result.accepted_strength = strength;
            result.applied = evaluation.metrics.maximum_deviation_angstrom > 1.0e-14;
            return result;
        }
    }
    result.cartesian = original;
    result.after = before.metrics;
    result.fallback = true;
    return result;
}
