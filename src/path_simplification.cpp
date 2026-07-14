#include "path_simplification.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace {

double norm(const Vector3d& value) {
    return std::sqrt(value.x * value.x + value.y * value.y + value.z * value.z);
}

double dot(const Vector3d& left, const Vector3d& right) {
    return left.x * right.x + left.y * right.y + left.z * right.z;
}

Vector3d cross(const Vector3d& left, const Vector3d& right) {
    return {left.y * right.z - left.z * right.y,
            left.z * right.x - left.x * right.z,
            left.x * right.y - left.y * right.x};
}

bool same_image(const PeriodicImage& left, const PeriodicImage& right) {
    return left.a == right.a && left.b == right.b && left.c == right.c;
}

bool same_region(const SimplificationVertex& left,
                 const SimplificationVertex& right) {
    return left.basin_id == right.basin_id
        && left.ts_group_id == right.ts_group_id
        && left.in_requested_ts == right.in_requested_ts;
}

bool forward_collinear(const Vector3d& incoming, const Vector3d& outgoing) {
    const double product = norm(incoming) * norm(outgoing);
    if (!(product > 0.0) || dot(incoming, outgoing) <= 0.0) return false;
    return norm(cross(incoming, outgoing)) <= 1.0e-12 * product;
}

struct SegmentCheck {
    bool valid = false;
    double maximum_energy_kjmol = -std::numeric_limits<double>::infinity();
};

SegmentCheck check_segment(const PathGraph& graph,
                           const SimplificationVertex& start,
                           const SimplificationVertex& target) {
    const Vector3d displacement = target.cartesian - start.cartesian;
    const double length = norm(displacement);
    const auto& geometry = graph.grid().geometry();
    const double maximum_spacing = geometry.shortest_voxel_length() * 0.5;
    const double requested = graph.options().edge_sampling_spacing_angstrom > 0.0
        ? graph.options().edge_sampling_spacing_angstrom : maximum_spacing;
    const double spacing = std::min(maximum_spacing, requested);
    const int segments = std::max(1, static_cast<int>(std::ceil(length / spacing)));
    SegmentCheck result;
    for (int sample = 0; sample <= segments; ++sample) {
        const double progress = static_cast<double>(sample) / segments;
        const Vector3d coordinate = start.unwrapped_grid_coordinate * (1.0 - progress)
                                  + target.unwrapped_grid_coordinate * progress;
        const EnergySample energy = graph.grid().interpolate(
            {coordinate.x, coordinate.y, coordinate.z},
            graph.options().hard_mask_energy_kjmol);
        if (!energy.accessible) return result;
        result.maximum_energy_kjmol = std::max(
            result.maximum_energy_kjmol, energy.energy_kjmol);
    }
    result.valid = true;
    return result;
}

}  // namespace

PathSimplificationResult simplify_path_energy_aware(
    const PathGraph& graph,
    const std::vector<SimplificationVertex>& vertices,
    double original_maximum_energy_kjmol,
    double maximum_energy_increase_kjmol) {
    if (vertices.size() < 2 || !std::isfinite(original_maximum_energy_kjmol)
        || !std::isfinite(maximum_energy_increase_kjmol)
        || maximum_energy_increase_kjmol < 0.0) {
        throw std::invalid_argument("invalid energy-aware path simplification request");
    }
    std::vector<std::uint8_t> mandatory(vertices.size(), 0);
    mandatory.front() = 1;
    mandatory.back() = 1;
    std::size_t maximum_vertex = 0;
    std::size_t ts_representative = vertices.size();
    for (std::size_t index = 0; index < vertices.size(); ++index) {
        if (vertices[index].energy_kjmol > vertices[maximum_vertex].energy_kjmol) {
            maximum_vertex = index;
        }
        if (vertices[index].in_requested_ts
            && (ts_representative == vertices.size()
                || vertices[index].energy_kjmol
                    < vertices[ts_representative].energy_kjmol)) {
            ts_representative = index;
        }
        if (index == 0) continue;
        if (!same_image(vertices[index].image, vertices[index - 1].image)
            || !same_region(vertices[index], vertices[index - 1])) {
            mandatory[index - 1] = 1;
            mandatory[index] = 1;
        }
    }
    mandatory[maximum_vertex] = 1;
    if (ts_representative != vertices.size()) mandatory[ts_representative] = 1;
    for (std::size_t index = 1; index + 1 < vertices.size(); ++index) {
        const Vector3d incoming = vertices[index].cartesian - vertices[index - 1].cartesian;
        const Vector3d outgoing = vertices[index + 1].cartesian - vertices[index].cartesian;
        if (!forward_collinear(incoming, outgoing)) mandatory[index] = 1;
        const double energy = vertices[index].energy_kjmol;
        if ((energy > vertices[index - 1].energy_kjmol
             && energy > vertices[index + 1].energy_kjmol)
            || (energy < vertices[index - 1].energy_kjmol
                && energy < vertices[index + 1].energy_kjmol)) {
            mandatory[index] = 1;
        }
    }
    PathSimplificationResult result;
    result.retained_indices.reserve(vertices.size());
    for (std::size_t index = 0; index < vertices.size(); ++index) {
        if (!result.retained_indices.empty()
            && norm(vertices[index].cartesian
                    - vertices[result.retained_indices.back()].cartesian) <= 1.0e-14) {
            result.retained_indices.back() = index;
            ++result.removed_points;
        } else {
            result.retained_indices.push_back(index);
        }
    }
    if (result.retained_indices.size() < 2) {
        throw std::invalid_argument("path simplification collapsed to fewer than two points");
    }
    result.maximum_checked_energy_kjmol = -std::numeric_limits<double>::infinity();
    std::size_t position = 1;
    const double allowed_maximum = original_maximum_energy_kjmol
                                 + maximum_energy_increase_kjmol;
    while (position + 1 < result.retained_indices.size()) {
        const std::size_t previous = result.retained_indices[position - 1];
        const std::size_t current = result.retained_indices[position];
        const std::size_t next = result.retained_indices[position + 1];
        if (mandatory[current]
            || !same_region(vertices[previous], vertices[current])
            || !same_region(vertices[current], vertices[next])
            || !forward_collinear(vertices[current].cartesian - vertices[previous].cartesian,
                                  vertices[next].cartesian - vertices[current].cartesian)) {
            ++position;
            continue;
        }
        const SegmentCheck check = check_segment(graph, vertices[previous], vertices[next]);
        result.maximum_checked_energy_kjmol = std::max(
            result.maximum_checked_energy_kjmol, check.maximum_energy_kjmol);
        if (!check.valid || check.maximum_energy_kjmol > allowed_maximum) {
            ++position;
            continue;
        }
        result.retained_indices.erase(result.retained_indices.begin()
                                      + static_cast<std::ptrdiff_t>(position));
        ++result.removed_points;
        if (position > 1) --position;
    }
    if (!std::isfinite(result.maximum_checked_energy_kjmol)) {
        result.maximum_checked_energy_kjmol = original_maximum_energy_kjmol;
    }
    return result;
}
