#include "path_graph.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace {

std::vector<std::array<int, 3>> make_offsets(NeighborConnectivity connectivity) {
    std::vector<std::array<int, 3>> offsets;
    for (int dz = -1; dz <= 1; ++dz) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dx = -1; dx <= 1; ++dx) {
                const int nonzero = (dx != 0) + (dy != 0) + (dz != 0);
                if (nonzero == 0) {
                    continue;
                }
                if (connectivity == NeighborConnectivity::Six && nonzero != 1) {
                    continue;
                }
                if (connectivity == NeighborConnectivity::Eighteen && nonzero == 3) {
                    continue;
                }
                offsets.push_back({dx, dy, dz});
            }
        }
    }
    return offsets;
}

double norm(const Vector3d& vector) {
    return std::sqrt(vector.x * vector.x + vector.y * vector.y + vector.z * vector.z);
}

}  // namespace

PathGraph::PathGraph(const PotentialGrid& grid, PathGraphOptions options)
    : grid_(grid), options_(options), neighbor_offsets_(make_offsets(options.connectivity)) {
    if (!std::isfinite(options_.hard_mask_energy_kjmol)) {
        throw std::invalid_argument("hard-mask energy must be finite");
    }
    if (options_.edge_sampling_spacing_angstrom < 0.0
        || !std::isfinite(options_.edge_sampling_spacing_angstrom)) {
        throw std::invalid_argument("edge sampling spacing must be finite and nonnegative");
    }
}

PathNodeIndex PathGraph::node_count() const {
    const auto& dimensions = grid_.geometry().dimensions;
    return static_cast<PathNodeIndex>(dimensions[0])
         * static_cast<PathNodeIndex>(dimensions[1])
         * static_cast<PathNodeIndex>(dimensions[2]);
}

PathNodeIndex PathGraph::encode(int x, int y, int z) const {
    const auto& dimensions = grid_.geometry().dimensions;
    auto wrap = [](int value, int dimension) {
        const int remainder = value % dimension;
        return remainder < 0 ? remainder + dimension : remainder;
    };
    const int wrapped_x = wrap(x, dimensions[0]);
    const int wrapped_y = wrap(y, dimensions[1]);
    const int wrapped_z = wrap(z, dimensions[2]);
    return static_cast<PathNodeIndex>(wrapped_x)
         + static_cast<PathNodeIndex>(dimensions[0])
         * (static_cast<PathNodeIndex>(wrapped_y)
         + static_cast<PathNodeIndex>(dimensions[1]) * static_cast<PathNodeIndex>(wrapped_z));
}

std::array<int, 3> PathGraph::decode(PathNodeIndex node) const {
    if (node >= node_count()) {
        throw std::out_of_range("path node index is outside the grid");
    }
    const auto& dimensions = grid_.geometry().dimensions;
    const int x = static_cast<int>(node % static_cast<PathNodeIndex>(dimensions[0]));
    node /= static_cast<PathNodeIndex>(dimensions[0]);
    const int y = static_cast<int>(node % static_cast<PathNodeIndex>(dimensions[1]));
    const int z = static_cast<int>(node / static_cast<PathNodeIndex>(dimensions[1]));
    return {x, y, z};
}

bool PathGraph::node_accessible(PathNodeIndex node) const {
    const auto coordinate = decode(node);
    return grid_.node_accessible(coordinate[0], coordinate[1], coordinate[2],
                                 options_.hard_mask_energy_kjmol);
}

PathEdge PathGraph::validate_edge(const std::array<int, 3>& source,
                                  const std::array<int, 3>& offset,
                                  bool& valid) const {
    valid = false;
    const auto& geometry = grid_.geometry();
    const Vector3d displacement = geometry.voxel_vectors_angstrom[0] * offset[0]
                                + geometry.voxel_vectors_angstrom[1] * offset[1]
                                + geometry.voxel_vectors_angstrom[2] * offset[2];
    const double length = norm(displacement);
    const double maximum_spacing = geometry.shortest_voxel_length() * 0.5;
    const double requested_spacing = options_.edge_sampling_spacing_angstrom > 0.0
                                   ? options_.edge_sampling_spacing_angstrom
                                   : maximum_spacing;
    const double spacing = std::min(requested_spacing, maximum_spacing);
    const int segments = std::max(1, static_cast<int>(std::ceil(length / spacing)));

    double maximum_energy = -std::numeric_limits<double>::infinity();
    double integral = 0.0;
    double previous_energy = 0.0;
    for (int sample_index = 0; sample_index <= segments; ++sample_index) {
        const double progress = static_cast<double>(sample_index) / segments;
        const std::array<double, 3> coordinate = {
            source[0] + progress * offset[0],
            source[1] + progress * offset[1],
            source[2] + progress * offset[2],
        };
        const EnergySample sample = grid_.interpolate(
            coordinate, options_.hard_mask_energy_kjmol);
        if (!sample.accessible) {
            return {};
        }
        maximum_energy = std::max(maximum_energy, sample.energy_kjmol);
        if (sample_index > 0) {
            integral += 0.5 * (previous_energy + sample.energy_kjmol)
                      * (length / segments);
        }
        previous_energy = sample.energy_kjmol;
    }

    const auto& dimensions = geometry.dimensions;
    const std::array<int, 3> raw_target = {
        source[0] + offset[0], source[1] + offset[1], source[2] + offset[2]};
    PeriodicImage image;
    image.a = raw_target[0] < 0 ? -1 : raw_target[0] >= dimensions[0] ? 1 : 0;
    image.b = raw_target[1] < 0 ? -1 : raw_target[1] >= dimensions[1] ? 1 : 0;
    image.c = raw_target[2] < 0 ? -1 : raw_target[2] >= dimensions[2] ? 1 : 0;

    valid = true;
    return {encode(raw_target[0], raw_target[1], raw_target[2]), offset, image,
            length, maximum_energy, integral};
}

std::vector<PathEdge> PathGraph::neighbors(PathNodeIndex node) const {
    std::vector<PathEdge> result;
    if (!node_accessible(node)) {
        return result;
    }
    const auto source = decode(node);
    result.reserve(neighbor_offsets_.size());
    for (const auto& offset : neighbor_offsets_) {
        bool valid = false;
        PathEdge edge = validate_edge(source, offset, valid);
        if (valid) {
            result.push_back(edge);
        }
    }
    return result;
}
