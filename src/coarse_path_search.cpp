#include "coarse_path_search.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

std::size_t linear_index(int x, int y, int z,
                         const std::array<int, 3>& dimensions) {
    return static_cast<std::size_t>(x)
         + static_cast<std::size_t>(dimensions[0])
         * (static_cast<std::size_t>(y)
         + static_cast<std::size_t>(dimensions[1]) * static_cast<std::size_t>(z));
}

std::array<int, 3> coarse_dimensions(const std::array<int, 3>& fine, int factor) {
    return {(fine[0] + factor - 1) / factor,
            (fine[1] + factor - 1) / factor,
            (fine[2] + factor - 1) / factor};
}

std::array<int, 3> map_to_coarse(const std::array<int, 3>& point,
                                 const std::array<int, 3>& fine,
                                 const std::array<int, 3>& coarse) {
    std::array<int, 3> mapped = {};
    for (int axis = 0; axis < 3; ++axis) {
        mapped[axis] = std::min(
            coarse[axis] - 1,
            static_cast<int>((static_cast<long long>(point[axis] + 1)
                              * coarse[axis] - 1) / fine[axis]));
    }
    return mapped;
}

std::pair<int, int> fine_block(int coarse_index, int fine_dimension,
                               int coarse_dimension) {
    const int first = static_cast<int>(
        static_cast<long long>(coarse_index) * fine_dimension / coarse_dimension);
    const int past_last = static_cast<int>(
        static_cast<long long>(coarse_index + 1) * fine_dimension / coarse_dimension);
    return {first, std::max(first + 1, past_last)};
}

PotentialGrid downsample_grid(const PathGraph& graph,
                              const std::array<int, 3>& dimensions) {
    const GridGeometry& fine = graph.grid().geometry();
    std::array<Vector3d, 3> voxels = {};
    for (int axis = 0; axis < 3; ++axis) {
        voxels[axis] = fine.voxel_vectors_angstrom[axis]
                     * (static_cast<double>(fine.dimensions[axis])
                        / static_cast<double>(dimensions[axis]));
    }
    const GridGeometry geometry = GridGeometry::create(
        dimensions, fine.origin_angstrom, voxels, fine.declared_energy_unit);
    std::vector<double> energies(
        static_cast<std::size_t>(dimensions[0]) * dimensions[1] * dimensions[2],
        std::numeric_limits<double>::infinity());
    for (int z = 0; z < dimensions[2]; ++z) {
        const auto z_block = fine_block(z, fine.dimensions[2], dimensions[2]);
        for (int y = 0; y < dimensions[1]; ++y) {
            const auto y_block = fine_block(y, fine.dimensions[1], dimensions[1]);
            for (int x = 0; x < dimensions[0]; ++x) {
                const auto x_block = fine_block(x, fine.dimensions[0], dimensions[0]);
                double minimum = std::numeric_limits<double>::infinity();
                for (int fz = z_block.first; fz < z_block.second; ++fz) {
                    for (int fy = y_block.first; fy < y_block.second; ++fy) {
                        for (int fx = x_block.first; fx < x_block.second; ++fx) {
                            if (graph.grid().node_accessible(
                                    fx, fy, fz,
                                    graph.options().hard_mask_energy_kjmol)) {
                                minimum = std::min(
                                    minimum, graph.grid().energy_at(fx, fy, fz));
                            }
                        }
                    }
                }
                energies[linear_index(x, y, z, dimensions)] = minimum;
            }
        }
    }
    return PotentialGrid(geometry, std::move(energies));
}

double squared_distance(const Vector3d& left, const Vector3d& right) {
    const Vector3d delta = left - right;
    return delta.x * delta.x + delta.y * delta.y + delta.z * delta.z;
}

double point_segment_distance(const Vector3d& point,
                              const Vector3d& start,
                              const Vector3d& end) {
    const Vector3d segment = end - start;
    const Vector3d relative = point - start;
    const double length_squared = squared_distance(start, end);
    if (length_squared == 0.0) return std::sqrt(squared_distance(point, start));
    const double projection = std::clamp(
        (relative.x * segment.x + relative.y * segment.y + relative.z * segment.z)
        / length_squared, 0.0, 1.0);
    return std::sqrt(squared_distance(point, start + segment * projection));
}

std::vector<Vector3d> coarse_cartesian(const PathGraph& graph,
                                       const DiscretePath& path) {
    std::vector<Vector3d> result;
    result.reserve(path.nodes.size());
    const auto dimensions = graph.grid().geometry().dimensions;
    for (std::size_t index = 0; index < path.nodes.size(); ++index) {
        const auto point = graph.decode(path.nodes[index]);
        const PeriodicImage image = path.images[index];
        result.push_back(graph.grid().geometry().grid_to_cartesian({
            static_cast<double>(point[0] + image.a * dimensions[0]),
            static_cast<double>(point[1] + image.b * dimensions[1]),
            static_cast<double>(point[2] + image.c * dimensions[2])}));
    }
    return result;
}

std::vector<std::uint8_t> corridor_mask(const PathGraph& fine_graph,
                                        const DiscretePath& coarse_path,
                                        const PathGraph& coarse_graph,
                                        double radius) {
    const std::vector<Vector3d> centerline = coarse_cartesian(
        coarse_graph, coarse_path);
    const GridGeometry& geometry = fine_graph.grid().geometry();
    const auto dimensions = geometry.dimensions;
    std::vector<std::uint8_t> inside(
        static_cast<std::size_t>(fine_graph.node_count()), 0);
    std::array<int, 3> padding = {};
    for (int axis = 0; axis < 3; ++axis) {
        const double row_norm = std::sqrt(
            geometry.inverse_cell_per_angstrom[axis][0]
                * geometry.inverse_cell_per_angstrom[axis][0]
          + geometry.inverse_cell_per_angstrom[axis][1]
                * geometry.inverse_cell_per_angstrom[axis][1]
          + geometry.inverse_cell_per_angstrom[axis][2]
                * geometry.inverse_cell_per_angstrom[axis][2]);
        padding[axis] = static_cast<int>(
            std::ceil(radius * dimensions[axis] * row_norm)) + 1;
    }
    auto wrap = [](int value, int dimension) {
        const int remainder = value % dimension;
        return remainder < 0 ? remainder + dimension : remainder;
    };
    for (std::size_t segment = 1; segment < centerline.size(); ++segment) {
        const Vector3d start_fractional = geometry.cartesian_to_fractional(
            centerline[segment - 1]);
        const Vector3d end_fractional = geometry.cartesian_to_fractional(
            centerline[segment]);
        const std::array<double, 3> start_grid = {
            start_fractional.x * dimensions[0],
            start_fractional.y * dimensions[1],
            start_fractional.z * dimensions[2]};
        const std::array<double, 3> end_grid = {
            end_fractional.x * dimensions[0],
            end_fractional.y * dimensions[1],
            end_fractional.z * dimensions[2]};
        std::array<int, 3> lower = {};
        std::array<int, 3> upper = {};
        for (int axis = 0; axis < 3; ++axis) {
            lower[axis] = static_cast<int>(std::floor(
                std::min(start_grid[axis], end_grid[axis]))) - padding[axis];
            upper[axis] = static_cast<int>(std::ceil(
                std::max(start_grid[axis], end_grid[axis]))) + padding[axis];
        }
        for (int z = lower[2]; z <= upper[2]; ++z) {
            for (int y = lower[1]; y <= upper[1]; ++y) {
                for (int x = lower[0]; x <= upper[0]; ++x) {
                    const Vector3d point = geometry.grid_to_cartesian({
                        static_cast<double>(x), static_cast<double>(y),
                        static_cast<double>(z)});
                    if (point_segment_distance(
                            point, centerline[segment - 1], centerline[segment])
                        <= radius) {
                        const PathNodeIndex node = fine_graph.encode(
                            wrap(x, dimensions[0]), wrap(y, dimensions[1]),
                            wrap(z, dimensions[2]));
                        inside[static_cast<std::size_t>(node)] = 1;
                    }
                }
            }
        }
    }
    return inside;
}

}  // namespace

CoarseFinePathResult search_coarse_then_refine(
    const PathGraph& fine_graph,
    PathNodeIndex start,
    PathNodeIndex target,
    const PeriodicSearchConstraint& fine_constraint,
    PathMetric metric,
    int coarse_factor,
    double refine_radius_angstrom) {
    if (coarse_factor <= 1 || !std::isfinite(refine_radius_angstrom)
        || refine_radius_angstrom <= 0.0) {
        throw std::invalid_argument(
            "coarse/fine search requires factor > 1 and positive refine radius");
    }
    CoarseFinePathResult result;
    const auto fine_dimensions = fine_graph.grid().geometry().dimensions;
    result.coarse_dimensions = coarse_dimensions(fine_dimensions, coarse_factor);
    PotentialGrid coarse_grid = downsample_grid(fine_graph, result.coarse_dimensions);
    PathGraph coarse_graph(coarse_grid, fine_graph.options());
    const auto fine_start = fine_graph.decode(start);
    const auto fine_target = fine_graph.decode(target);
    const auto coarse_start = map_to_coarse(
        fine_start, fine_dimensions, result.coarse_dimensions);
    const auto coarse_target = map_to_coarse(
        fine_target, fine_dimensions, result.coarse_dimensions);
    PeriodicSearchConstraint coarse_constraint;
    coarse_constraint.required_target_image = fine_constraint.required_target_image;
    coarse_constraint.image_extent = fine_constraint.image_extent;
    coarse_constraint.require_region_passage = fine_constraint.require_region_passage;
    coarse_constraint.required_region.assign(
        static_cast<std::size_t>(coarse_graph.node_count()), 0);
    for (PathNodeIndex node = 0; node < fine_graph.node_count(); ++node) {
        if (!fine_constraint.required_region.empty()
            && fine_constraint.required_region[static_cast<std::size_t>(node)] != 0) {
            const auto mapped = map_to_coarse(
                fine_graph.decode(node), fine_dimensions, result.coarse_dimensions);
            coarse_constraint.required_region[static_cast<std::size_t>(coarse_graph.encode(
                mapped[0], mapped[1], mapped[2]))] = 1;
        }
    }
    const DiscretePath coarse_path = minimax_search_periodic(
        coarse_graph,
        coarse_graph.encode(coarse_start[0], coarse_start[1], coarse_start[2]),
        coarse_graph.encode(coarse_target[0], coarse_target[1], coarse_target[2]),
        coarse_constraint, PathMetric::Lexicographic);
    if (!coarse_path.found) {
        result.path = minimax_search_periodic(
            fine_graph, start, target, fine_constraint, metric);
        result.status = "fallback_full_coarse_failed";
        result.fallback_full_grid = true;
        return result;
    }
    result.coarse_path_points = coarse_path.nodes.size();
    result.coarse_guidance_barrier_kjmol = coarse_path.cost.maximum_energy_kjmol;
    result.coarse_guidance_barrier_available = true;
    const std::vector<std::uint8_t> inside = corridor_mask(
        fine_graph, coarse_path, coarse_graph, refine_radius_angstrom);
    PeriodicSearchConstraint corridor = fine_constraint;
    if (corridor.forbidden_nodes.empty()) {
        corridor.forbidden_nodes.assign(
            static_cast<std::size_t>(fine_graph.node_count()), 0);
    }
    for (PathNodeIndex node = 0; node < fine_graph.node_count(); ++node) {
        if (inside[static_cast<std::size_t>(node)] != 0) {
            ++result.corridor_nodes;
        } else {
            corridor.forbidden_nodes[static_cast<std::size_t>(node)] = 1;
        }
    }
    corridor.forbidden_nodes[static_cast<std::size_t>(start)] = 0;
    corridor.forbidden_nodes[static_cast<std::size_t>(target)] = 0;
    result.path = minimax_search_periodic(
        fine_graph, start, target, corridor, metric);
    if (result.path.found) {
        result.status = "corridor_used";
        result.corridor_used = true;
        return result;
    }
    result.path = minimax_search_periodic(
        fine_graph, start, target, fine_constraint, metric);
    result.status = "fallback_full_corridor_failed";
    result.fallback_full_grid = true;
    return result;
}
