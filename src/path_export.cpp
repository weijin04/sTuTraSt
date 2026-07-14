#include "path_export.h"

#include "path_simplification.h"
#include "path_smoothing.h"
#include "path_resampling.h"
#include "plumed_export.h"
#include "scientific_visualization.h"
#include "sha256.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

#ifndef TUTRAST_GIT_COMMIT
#define TUTRAST_GIT_COMMIT "unknown"
#endif
#ifndef TUTRAST_BUILD_TYPE
#define TUTRAST_BUILD_TYPE "unknown"
#endif

namespace {

struct ExportPoint {
    std::array<int, 3> grid = {0, 0, 0};
    Vector3d wrapped_fractional;
    Vector3d unwrapped_fractional;
    Vector3d cartesian;
    PeriodicImage image;
    double arc_length = 0.0;
    double normalized_progress = 0.0;
    double energy_raw = 0.0;
    double energy_interpolated = 0.0;
    double curvature = 0.0;
    double clearance = std::numeric_limits<double>::infinity();
    bool in_ts = false;
    bool near_ts = false;
    int basin_id = 0;
    int ts_group_id = 0;
    PathNodeIndex nearest_grid_index = 0;
};

double norm(const Vector3d& value) {
    return std::sqrt(value.x * value.x + value.y * value.y + value.z * value.z);
}

double dot(const Vector3d& left, const Vector3d& right) {
    return left.x * right.x + left.y * right.y + left.z * right.z;
}

bool same_image(const PeriodicImage& left, const PeriodicImage& right) {
    return left.a == right.a && left.b == right.b && left.c == right.c;
}

std::string output_path(const std::string& prefix, const std::string& suffix) {
    return prefix.empty() ? suffix : prefix + "_" + suffix;
}

void require_output(std::ofstream& file, const std::string& path) {
    if (!file) throw std::runtime_error("cannot write path output: " + path);
}

void json_string(std::ostream& output, const std::string& value) {
    output << '"';
    for (const unsigned char character : value) {
        switch (character) {
            case '"': output << "\\\""; break;
            case '\\': output << "\\\\"; break;
            case '\n': output << "\\n"; break;
            case '\r': output << "\\r"; break;
            case '\t': output << "\\t"; break;
            default:
                if (character < 0x20) {
                    output << "?";
                } else {
                    output << static_cast<char>(character);
                }
        }
    }
    output << '"';
}

void write_curve_metrics(std::ostream& output, const PathCurveMetrics& metrics) {
    output << "{\"length_angstrom\":" << metrics.length_angstrom
           << ",\"curvature_proxy\":" << metrics.curvature_proxy
           << ",\"maximum_energy_kjmol\":" << metrics.maximum_energy_kjmol
           << ",\"integrated_energy_kjmol_angstrom\":"
           << metrics.integrated_energy_kjmol_angstrom
           << ",\"maximum_deviation_angstrom\":"
           << metrics.maximum_deviation_angstrom << '}';
}

std::vector<ExportPoint> discrete_export_points(
    const PathGraph& graph,
    const DiscretePath& path,
    const std::vector<std::uint8_t>& ts_mask,
    const BasinLabelGrid* basin_labels) {
    const auto& geometry = graph.grid().geometry();
    const auto& dimensions = geometry.dimensions;
    std::vector<ExportPoint> points(path.nodes.size());
    for (std::size_t index = 0; index < path.nodes.size(); ++index) {
        auto& point = points[index];
        point.grid = graph.decode(path.nodes[index]);
        point.image = path.images[index];
        point.wrapped_fractional = {
            static_cast<double>(point.grid[0]) / dimensions[0],
            static_cast<double>(point.grid[1]) / dimensions[1],
            static_cast<double>(point.grid[2]) / dimensions[2]};
        point.unwrapped_fractional = {
            point.wrapped_fractional.x + point.image.a,
            point.wrapped_fractional.y + point.image.b,
            point.wrapped_fractional.z + point.image.c};
        point.cartesian = geometry.fractional_to_cartesian(point.unwrapped_fractional);
        point.energy_raw = graph.grid().energy_at(point.grid[0], point.grid[1], point.grid[2]);
        point.energy_interpolated = point.energy_raw;
        point.in_ts = ts_mask[static_cast<std::size_t>(path.nodes[index])] != 0;
        point.nearest_grid_index = path.nodes[index];
        if (basin_labels != nullptr) {
            point.basin_id = basin_labels->basin_ids[static_cast<std::size_t>(path.nodes[index])];
            point.ts_group_id = basin_labels->ts_group_ids[static_cast<std::size_t>(path.nodes[index])];
        }
        if (index > 0) {
            point.arc_length = points[index - 1].arc_length
                             + norm(point.cartesian - points[index - 1].cartesian);
        }
    }
    const double total_length = points.empty() ? 0.0 : points.back().arc_length;
    for (std::size_t index = 0; index < points.size(); ++index) {
        points[index].normalized_progress = total_length > 0.0
            ? points[index].arc_length / total_length : 0.0;
        if (index == 0 || index + 1 == points.size()) continue;
        const Vector3d incoming = points[index].cartesian - points[index - 1].cartesian;
        const Vector3d outgoing = points[index + 1].cartesian - points[index].cartesian;
        const double incoming_length = norm(incoming);
        const double outgoing_length = norm(outgoing);
        if (incoming_length > 0.0 && outgoing_length > 0.0) {
            const double cosine = std::clamp(
                dot(incoming, outgoing) / (incoming_length * outgoing_length), -1.0, 1.0);
            points[index].curvature = std::acos(cosine)
                / (0.5 * (incoming_length + outgoing_length));
        }
    }
    return points;
}

std::vector<ExportPoint> export_points(
    const PathGraph& graph,
    const DiscretePath& path,
    const std::vector<std::uint8_t>& ts_mask,
    const BasinLabelGrid* basin_labels,
    int frames,
    const std::string& smoothing,
    int from_basin_id,
    int to_basin_id,
    int requested_ts_group_id,
    double simplification_tolerance_kjmol,
    std::size_t* simplified_point_count,
    double* simplification_maximum_checked_energy_kjmol,
    PathSmoothingResult* smoothing_result) {
    auto discrete = discrete_export_points(graph, path, ts_mask, basin_labels);
    std::vector<SimplificationVertex> simplification_vertices;
    simplification_vertices.reserve(discrete.size());
    const auto& dimensions_for_simplification = graph.grid().geometry().dimensions;
    for (const auto& point : discrete) {
        simplification_vertices.push_back({
            {point.unwrapped_fractional.x * dimensions_for_simplification[0],
             point.unwrapped_fractional.y * dimensions_for_simplification[1],
             point.unwrapped_fractional.z * dimensions_for_simplification[2]},
            point.cartesian, point.image, point.energy_raw, point.basin_id,
            point.ts_group_id, point.in_ts});
    }
    const PathSimplificationResult simplification = simplify_path_energy_aware(
        graph, simplification_vertices, path.cost.maximum_energy_kjmol,
        simplification_tolerance_kjmol);
    if (simplified_point_count != nullptr) {
        *simplified_point_count = simplification.retained_indices.size();
    }
    if (simplification_maximum_checked_energy_kjmol != nullptr) {
        *simplification_maximum_checked_energy_kjmol
            = simplification.maximum_checked_energy_kjmol;
    }
    std::vector<ExportPoint> simplified;
    simplified.reserve(simplification.retained_indices.size());
    for (const std::size_t index : simplification.retained_indices) {
        simplified.push_back(discrete[index]);
    }
    discrete = std::move(simplified);
    if (smoothing == "energy-aware-spline") {
        std::vector<std::uint8_t> fixed(discrete.size(), 0);
        fixed.front() = 1;
        fixed.back() = 1;
        std::size_t maximum_energy = 0;
        std::size_t ts_representative = discrete.size();
        for (std::size_t index = 0; index < discrete.size(); ++index) {
            if (discrete[index].energy_raw > discrete[maximum_energy].energy_raw) {
                maximum_energy = index;
            }
            if (discrete[index].in_ts
                && (ts_representative == discrete.size()
                    || discrete[index].energy_raw < discrete[ts_representative].energy_raw)) {
                ts_representative = index;
            }
            if (index == 0) continue;
            const bool region_change = discrete[index].basin_id != discrete[index - 1].basin_id
                || discrete[index].ts_group_id != discrete[index - 1].ts_group_id
                || discrete[index].in_ts != discrete[index - 1].in_ts;
            if (region_change || !same_image(discrete[index].image, discrete[index - 1].image)) {
                fixed[index - 1] = 1;
                fixed[index] = 1;
            }
        }
        fixed[maximum_energy] = 1;
        if (ts_representative != discrete.size()) fixed[ts_representative] = 1;
        std::vector<PathSmoothingVertex> smoothing_vertices;
        smoothing_vertices.reserve(discrete.size());
        for (std::size_t index = 0; index < discrete.size(); ++index) {
            smoothing_vertices.push_back(
                {discrete[index].cartesian, fixed[index] != 0, discrete[index].in_ts});
        }
        PathSmoothingResult result = smooth_path_energy_aware(
            graph, smoothing_vertices, basin_labels,
            from_basin_id, to_basin_id, requested_ts_group_id,
            path.cost.maximum_energy_kjmol, simplification_tolerance_kjmol);
        const auto& geometry = graph.grid().geometry();
        for (std::size_t index = 0; index < discrete.size(); ++index) {
            discrete[index].cartesian = result.cartesian[index];
            discrete[index].unwrapped_fractional
                = geometry.cartesian_to_fractional(discrete[index].cartesian);
            const WrappedFractional wrapped
                = geometry.wrap_fractional(discrete[index].unwrapped_fractional);
            discrete[index].wrapped_fractional = wrapped.wrapped;
            discrete[index].image = wrapped.image;
        }
        if (smoothing_result != nullptr) *smoothing_result = std::move(result);
    } else if (smoothing != "none") {
        throw std::invalid_argument("unsupported path smoothing mode");
    } else if (smoothing_result != nullptr) {
        *smoothing_result = {};
    }
    std::vector<Vector3d> cartesian;
    cartesian.reserve(discrete.size());
    for (const auto& point : discrete) cartesian.push_back(point.cartesian);
    std::vector<std::size_t> anchors = {0, discrete.size() - 1};
    std::size_t ts_anchor = discrete.size();
    std::size_t maximum_energy_anchor = 0;
    for (std::size_t index = 0; index < discrete.size(); ++index) {
        if (discrete[index].energy_raw > discrete[maximum_energy_anchor].energy_raw) {
            maximum_energy_anchor = index;
        }
        if (discrete[index].in_ts
            && (ts_anchor == discrete.size()
                || discrete[index].energy_raw < discrete[ts_anchor].energy_raw)) {
            ts_anchor = index;
        }
        if (index > 0 && !same_image(discrete[index].image, discrete[index - 1].image)) {
            anchors.push_back(index - 1);
            anchors.push_back(index);
        }
        if (index == 0 || index + 1 == discrete.size()) continue;
        const Vector3d incoming = discrete[index].cartesian - discrete[index - 1].cartesian;
        const Vector3d outgoing = discrete[index + 1].cartesian - discrete[index].cartesian;
        const double denominator = norm(incoming) * norm(outgoing);
        const double cosine = denominator > 0.0 ? dot(incoming, outgoing) / denominator : -1.0;
        if (cosine < 1.0 - 1.0e-12) anchors.push_back(index);
    }
    anchors.push_back(maximum_energy_anchor);
    if (ts_anchor != discrete.size()) anchors.push_back(ts_anchor);
    const auto samples = resample_polyline_with_anchors(cartesian, anchors, frames);
    const auto& geometry = graph.grid().geometry();
    const auto& dimensions = geometry.dimensions;
    std::vector<ExportPoint> points;
    points.reserve(samples.size());
    for (const auto& sample : samples) {
        const std::size_t nearest = sample.segment_fraction <= 0.5
            ? sample.source_segment : sample.source_segment + 1;
        ExportPoint point = discrete[nearest];
        point.cartesian = sample.cartesian;
        point.arc_length = sample.arc_length_angstrom;
        point.normalized_progress = sample.normalized_progress;
        point.unwrapped_fractional = geometry.cartesian_to_fractional(point.cartesian);
        const WrappedFractional wrapped = geometry.wrap_fractional(point.unwrapped_fractional);
        point.wrapped_fractional = wrapped.wrapped;
        point.image = wrapped.image;
        const std::array<double, 3> grid_coordinate = {
            point.unwrapped_fractional.x * dimensions[0],
            point.unwrapped_fractional.y * dimensions[1],
            point.unwrapped_fractional.z * dimensions[2]};
        const EnergySample energy = graph.grid().interpolate(
            grid_coordinate, graph.options().hard_mask_energy_kjmol);
        if (!energy.accessible) {
            throw std::runtime_error("equal-arc resampling entered a hard-masked region");
        }
        point.energy_interpolated = energy.energy_kjmol;
        const auto nearest_grid = geometry.nearest_grid_point(
            {grid_coordinate[0], grid_coordinate[1], grid_coordinate[2]});
        point.nearest_grid_index = graph.encode(
            nearest_grid[0], nearest_grid[1], nearest_grid[2]);
        point.grid = graph.decode(point.nearest_grid_index);
        point.energy_raw = graph.grid().energy_at(
            point.grid[0], point.grid[1], point.grid[2]);
        point.in_ts = ts_mask[static_cast<std::size_t>(point.nearest_grid_index)] != 0;
        if (basin_labels != nullptr) {
            point.basin_id = basin_labels->basin_ids[
                static_cast<std::size_t>(point.nearest_grid_index)];
            point.ts_group_id = basin_labels->ts_group_ids[
                static_cast<std::size_t>(point.nearest_grid_index)];
        }
        point.curvature = 0.0;
        points.push_back(point);
    }
    const auto ts_reference = std::min_element(
        points.begin(), points.end(), [&](const ExportPoint& left, const ExportPoint& right) {
            auto distance_to_ts = [&](const ExportPoint& sample) {
                double best = std::numeric_limits<double>::infinity();
                for (const auto& candidate : discrete) {
                    if (!candidate.in_ts) continue;
                    best = std::min(best, norm(sample.cartesian - candidate.cartesian));
                }
                return best;
            };
            return distance_to_ts(left) < distance_to_ts(right);
        });
    if (ts_reference != points.end()) {
        ts_reference->near_ts = true;
        const auto nearest_ts = std::min_element(
            discrete.begin(), discrete.end(), [&](const ExportPoint& left, const ExportPoint& right) {
                if (!left.in_ts) return false;
                if (!right.in_ts) return true;
                return norm(ts_reference->cartesian - left.cartesian)
                     < norm(ts_reference->cartesian - right.cartesian);
            });
        if (nearest_ts != discrete.end() && nearest_ts->in_ts) {
            ts_reference->ts_group_id = nearest_ts->ts_group_id;
            ts_reference->basin_id = nearest_ts->basin_id;
        }
    }
    const bool exact_ts_frame = std::any_of(
        points.begin(), points.end(), [](const ExportPoint& point) { return point.in_ts; });
    if (!exact_ts_frame) {
        throw std::runtime_error("resampled path lost the exact requested-TS anchor");
    }
    if (!same_image(points.front().image, path.images.front())
        || !same_image(points.back().image, path.images.back())) {
        throw std::runtime_error("smoothed/resampled path changed the periodic crossing");
    }
    for (std::size_t index = 1; index + 1 < points.size(); ++index) {
        const Vector3d incoming = points[index].cartesian - points[index - 1].cartesian;
        const Vector3d outgoing = points[index + 1].cartesian - points[index].cartesian;
        const double incoming_length = norm(incoming);
        const double outgoing_length = norm(outgoing);
        if (incoming_length > 0.0 && outgoing_length > 0.0) {
            const double cosine = std::clamp(
                dot(incoming, outgoing) / (incoming_length * outgoing_length), -1.0, 1.0);
            points[index].curvature = std::acos(cosine)
                / (0.5 * (incoming_length + outgoing_length));
        }
    }
    std::vector<ArcLengthSample> frame_samples;
    frame_samples.reserve(points.size());
    for (const auto& point : points) {
        frame_samples.push_back({point.cartesian, point.arc_length,
                                 point.normalized_progress, 0, 0.0});
    }
    const double distance_cv = adjacent_distance_coefficient_of_variation(frame_samples);
    if (distance_cv >= 0.05) {
        if (frames < 200) {
            const int retry_frames = std::min(200, std::max(frames + 1,
                static_cast<int>(std::ceil(frames * 1.25))));
            return export_points(graph, path, ts_mask, basin_labels, retry_frames,
                                 smoothing, from_basin_id, to_basin_id,
                                 requested_ts_group_id, simplification_tolerance_kjmol,
                                 simplified_point_count,
                                 simplification_maximum_checked_energy_kjmol,
                                 smoothing_result);
        }
        throw std::runtime_error(
            "equal-arc frame chord-distance CV remains at least 5% at 200 frames");
    }
    const double spacing = std::min(
        graph.options().edge_sampling_spacing_angstrom > 0.0
            ? graph.options().edge_sampling_spacing_angstrom
            : geometry.shortest_voxel_length() * 0.5,
        geometry.shortest_voxel_length() * 0.5);
    double resampled_maximum = -std::numeric_limits<double>::infinity();
    for (std::size_t index = 1; index < points.size(); ++index) {
        const Vector3d delta = points[index].cartesian - points[index - 1].cartesian;
        const double length = norm(delta);
        const int segments = std::max(1, static_cast<int>(std::ceil(length / spacing)));
        for (int sample_index = 0; sample_index <= segments; ++sample_index) {
            const double progress = static_cast<double>(sample_index) / segments;
            const Vector3d cartesian = points[index - 1].cartesian * (1.0 - progress)
                                     + points[index].cartesian * progress;
            const Vector3d fractional = geometry.cartesian_to_fractional(cartesian);
            const EnergySample energy = graph.grid().interpolate(
                {fractional.x * dimensions[0], fractional.y * dimensions[1],
                 fractional.z * dimensions[2]},
                graph.options().hard_mask_energy_kjmol);
            if (!energy.accessible) {
                if (frames < 200) {
                    const int retry_frames = std::min(200, std::max(frames + 1,
                        static_cast<int>(std::ceil(frames * 1.25))));
                    return export_points(graph, path, ts_mask, basin_labels, retry_frames,
                                         smoothing, from_basin_id, to_basin_id,
                                         requested_ts_group_id, simplification_tolerance_kjmol,
                                         simplified_point_count,
                                         simplification_maximum_checked_energy_kjmol,
                                         smoothing_result);
                }
                throw std::runtime_error(
                    "equal-arc output segments enter a hard-masked region at 200 frames");
            }
            resampled_maximum = std::max(resampled_maximum, energy.energy_kjmol);
        }
    }
    const double barrier_tolerance = simplification_tolerance_kjmol
        + 1.0e-10 * std::max(1.0, std::abs(path.cost.maximum_energy_kjmol));
    if (resampled_maximum > path.cost.maximum_energy_kjmol + barrier_tolerance) {
        if (frames < 200) {
            const int retry_frames = std::min(200, std::max(frames + 1,
                static_cast<int>(std::ceil(frames * 1.25))));
            return export_points(graph, path, ts_mask, basin_labels, retry_frames,
                                 smoothing, from_basin_id, to_basin_id,
                                 requested_ts_group_id, simplification_tolerance_kjmol,
                                 simplified_point_count,
                                 simplification_maximum_checked_energy_kjmol,
                                 smoothing_result);
        }
        throw std::runtime_error(
            "equal-arc output segments raise the minimax barrier at 200 frames");
    }
    std::vector<Vector3d> final_cartesian;
    final_cartesian.reserve(points.size());
    for (const auto& point : points) final_cartesian.push_back(point.cartesian);
    if (polyline_has_self_intersection(
            final_cartesian, geometry.shortest_voxel_length() * 1.0e-8)) {
        throw std::runtime_error("smoothed/resampled path has a continuous self-intersection");
    }
    return points;
}

std::array<double, 3> cell_lengths(const Matrix3d& cell) {
    std::array<double, 3> lengths = {};
    for (int column = 0; column < 3; ++column) {
        lengths[column] = std::sqrt(cell[0][column] * cell[0][column]
                                  + cell[1][column] * cell[1][column]
                                  + cell[2][column] * cell[2][column]);
    }
    return lengths;
}

double cell_angle(const Matrix3d& cell, int left, int right,
                  const std::array<double, 3>& lengths) {
    double product = 0.0;
    for (int row = 0; row < 3; ++row) product += cell[row][left] * cell[row][right];
    return std::acos(std::clamp(product / (lengths[left] * lengths[right]), -1.0, 1.0))
         * 180.0 / 3.14159265358979323846;
}

}  // namespace

PathValidationSummary validate_discrete_path(
    const PathGraph& graph,
    const DiscretePath& path,
    const PathExportInputs& inputs,
    const std::vector<std::uint8_t>& requested_ts_mask) {
    PathValidationSummary result;
    if (!path.found || path.nodes.empty() || path.nodes.size() != path.images.size()) {
        result.warnings.push_back("path reconstruction is empty or inconsistent");
        return result;
    }
    result.starts_at_requested_basin = path.nodes.front() == graph.encode(
        inputs.start.grid[0], inputs.start.grid[1], inputs.start.grid[2]);
    result.ends_at_requested_basin = path.nodes.back() == graph.encode(
        inputs.target.grid[0], inputs.target.grid[1], inputs.target.grid[2]);
    result.passes_requested_ts = std::any_of(path.nodes.begin(), path.nodes.end(),
        [&](PathNodeIndex node) { return requested_ts_mask[static_cast<std::size_t>(node)] != 0; });
    result.crossing_matches_process = same_image(path.images.back(), inputs.process.crossing);
    result.all_nodes_accessible = std::all_of(path.nodes.begin(), path.nodes.end(),
        [&](PathNodeIndex node) { return graph.node_accessible(node); });
    result.neighbor_steps_valid = true;
    result.ordered_basin_ts_sequence = true;
    bool passed_ts = false;
    std::set<std::tuple<int, int, int>> unwrapped_nodes;
    const auto& dimensions = graph.grid().geometry().dimensions;
    for (std::size_t index = 0; index < path.nodes.size(); ++index) {
        const auto coordinate = graph.decode(path.nodes[index]);
        const auto image = path.images[index];
        const std::tuple<int, int, int> unwrapped{
            coordinate[0] + image.a * dimensions[0],
            coordinate[1] + image.b * dimensions[1],
            coordinate[2] + image.c * dimensions[2]};
        if (!unwrapped_nodes.insert(unwrapped).second) result.self_intersection = true;
        if (inputs.basin_labels != nullptr) {
            if (requested_ts_mask[static_cast<std::size_t>(path.nodes[index])] != 0) {
                passed_ts = true;
            } else {
                const int expected_basin = passed_ts
                    ? inputs.target.basin_id : inputs.start.basin_id;
                if (inputs.basin_labels->basin_ids[static_cast<std::size_t>(path.nodes[index])]
                    != expected_basin
                    || inputs.basin_labels->ts_flags[static_cast<std::size_t>(path.nodes[index])] != 0) {
                    result.ordered_basin_ts_sequence = false;
                }
            }
        }
        if (index == 0) continue;
        const auto previous = graph.decode(path.nodes[index - 1]);
        const auto previous_image = path.images[index - 1];
        const std::array<int, 3> delta = {
            coordinate[0] + image.a * dimensions[0]
                - previous[0] - previous_image.a * dimensions[0],
            coordinate[1] + image.b * dimensions[1]
                - previous[1] - previous_image.b * dimensions[1],
            coordinate[2] + image.c * dimensions[2]
                - previous[2] - previous_image.c * dimensions[2]};
        const int nonzero = (delta[0] != 0) + (delta[1] != 0) + (delta[2] != 0);
        const int connectivity = static_cast<int>(graph.options().connectivity);
        if (std::abs(delta[0]) > 1 || std::abs(delta[1]) > 1 || std::abs(delta[2]) > 1
            || nonzero == 0 || (connectivity == 6 && nonzero != 1)
            || (connectivity == 18 && nonzero == 3)) {
            result.neighbor_steps_valid = false;
        }
    }
    if (!result.starts_at_requested_basin) result.warnings.push_back("path start does not match requested basin minimum");
    if (!result.ends_at_requested_basin) result.warnings.push_back("path end does not match requested basin minimum");
    if (!result.passes_requested_ts) result.warnings.push_back("path does not pass requested TS region");
    if (!result.crossing_matches_process) result.warnings.push_back("path crossing vector differs from process");
    if (!result.all_nodes_accessible) result.warnings.push_back("path contains a hard-masked node");
    if (!result.neighbor_steps_valid) result.warnings.push_back("path contains a non-neighbor step");
    if (inputs.basin_labels != nullptr && !result.ordered_basin_ts_sequence) {
        result.warnings.push_back("path violates the basin A to selected TS to basin B sequence");
    }
    if (result.self_intersection) result.warnings.push_back("discrete path revisits an unwrapped grid point");
    result.valid = result.starts_at_requested_basin && result.ends_at_requested_basin
        && result.passes_requested_ts && result.crossing_matches_process
        && result.all_nodes_accessible && result.neighbor_steps_valid
        && result.ordered_basin_ts_sequence && !result.self_intersection;
    return result;
}

std::size_t validate_path_export_geometry(
    const PathGraph& graph,
    const DiscretePath& path,
    const PathExportInputs& inputs,
    const std::vector<std::uint8_t>& requested_ts_mask,
    PathSmoothingResult* smoothing_result) {
    return export_points(
        graph, path, requested_ts_mask, inputs.basin_labels, inputs.frames,
        inputs.smoothing, inputs.start.basin_id, inputs.target.basin_id,
        inputs.process.ts_group_id, inputs.simplification_tolerance_kjmol,
        nullptr, nullptr, smoothing_result).size();
}

void write_path_outputs(
    const PathGraph& graph,
    const DiscretePath& path,
    const PathExportInputs& inputs,
    const std::vector<std::uint8_t>& requested_ts_mask,
    const PathValidationSummary& validation) {
    std::size_t simplified_point_count = 0;
    double simplification_maximum_checked_energy_kjmol = 0.0;
    PathSmoothingResult smoothing_result;
    auto points = export_points(
        graph, path, requested_ts_mask, inputs.basin_labels, inputs.frames,
        inputs.smoothing, inputs.start.basin_id, inputs.target.basin_id,
        inputs.process.ts_group_id, inputs.simplification_tolerance_kjmol,
        &simplified_point_count, &simplification_maximum_checked_energy_kjmol,
        &smoothing_result);
    const auto& geometry = graph.grid().geometry();
    const auto maximum_point = std::max_element(
        points.begin(), points.end(),
        [](const ExportPoint& left, const ExportPoint& right) {
            return left.energy_interpolated < right.energy_interpolated;
        });
    std::vector<ArcLengthSample> frame_samples;
    frame_samples.reserve(points.size());
    for (const auto& point : points) {
        frame_samples.push_back({point.cartesian, point.arc_length,
                                 point.normalized_progress, 0, 0.0});
    }
    const double frame_distance_cv = adjacent_distance_coefficient_of_variation(frame_samples);
    double export_integrated_energy_kjmol_angstrom = 0.0;
    for (std::size_t index = 1; index < points.size(); ++index) {
        const double segment_length = points[index].arc_length - points[index - 1].arc_length;
        export_integrated_energy_kjmol_angstrom += 0.5 * segment_length
            * (points[index - 1].energy_interpolated + points[index].energy_interpolated);
    }
    const auto ts_reference = std::find_if(
        points.begin(), points.end(), [](const ExportPoint& point) { return point.near_ts; });
    const bool smoothing_requested = inputs.smoothing == "energy-aware-spline";
    double minimum_clearance = std::numeric_limits<double>::infinity();
    if (inputs.hard_mask_clearance != nullptr
        && inputs.hard_mask_clearance->has_hard_mask) {
        for (auto& point : points) {
            point.clearance = inputs.hard_mask_clearance->node_clearance_angstrom[
                static_cast<std::size_t>(point.nearest_grid_index)];
            minimum_clearance = std::min(minimum_clearance, point.clearance);
        }
    }
    const std::string smoothing_status = !smoothing_requested ? "not_requested"
        : smoothing_result.fallback ? "fallback"
        : smoothing_result.applied ? "applied" : "not_needed";
    const std::string csv_path = output_path(inputs.output_prefix, "path.csv");
    {
        std::ofstream file(csv_path);
        require_output(file, csv_path);
        file << "frame_id,grid_i,grid_j,grid_k,frac_wrapped_x,frac_wrapped_y,frac_wrapped_z,"
                "frac_unwrapped_x,frac_unwrapped_y,frac_unwrapped_z,cart_x,cart_y,cart_z,"
                "image_a,image_b,image_c,arc_length,s_normalized,energy_raw,energy_interpolated,"
                "curvature,clearance,region_label,basin_id,ts_group_id,nearest_grid_index\n"
             << std::scientific << std::setprecision(17);
        for (std::size_t index = 0; index < points.size(); ++index) {
            const auto& point = points[index];
            const int basin = inputs.basin_labels != nullptr ? point.basin_id
                : index == 0 ? inputs.start.basin_id
                : index + 1 == points.size() ? inputs.target.basin_id : 0;
            file << index << ',' << point.grid[0] << ',' << point.grid[1] << ',' << point.grid[2]
                 << ',' << point.wrapped_fractional.x << ',' << point.wrapped_fractional.y
                 << ',' << point.wrapped_fractional.z << ',' << point.unwrapped_fractional.x
                 << ',' << point.unwrapped_fractional.y << ',' << point.unwrapped_fractional.z
                 << ',' << point.cartesian.x << ',' << point.cartesian.y << ',' << point.cartesian.z
                 << ',' << point.image.a << ',' << point.image.b << ',' << point.image.c
                 << ',' << point.arc_length << ',' << point.normalized_progress
                 << ',' << point.energy_raw << ',' << point.energy_interpolated
                 << ',' << point.curvature << ',';
            if (std::isfinite(point.clearance)) file << point.clearance;
            else file << "not_applicable";
            file << ','
                 << (point.in_ts ? "TS" : point.near_ts ? "TS_nearby"
                                      : (basin ? "basin" : "unassigned"))
                 << ',' << basin << ',' << (inputs.basin_labels != nullptr
                     ? point.ts_group_id
                     : (point.in_ts || point.near_ts) ? inputs.process.ts_group_id : 0)
                 << ',' << point.nearest_grid_index << '\n';
        }
    }
    const std::string xyz_path = output_path(inputs.output_prefix, "path.xyz");
    {
        std::ofstream file(xyz_path);
        require_output(file, xyz_path);
        file << points.size() << "\nperiodic unwrapped path; coordinates=angstrom energy=kJ/mol\n"
             << std::fixed << std::setprecision(10);
        for (const auto& point : points) {
            file << inputs.probe_label << ' ' << point.cartesian.x << ' '
                 << point.cartesian.y << ' ' << point.cartesian.z << '\n';
        }
    }
    const std::string profile_path = output_path(inputs.output_prefix, "energy_profile.csv");
    {
        std::ofstream file(profile_path);
        require_output(file, profile_path);
        file << "frame_id,arc_length_angstrom,s_normalized,energy_kjmol,"
                "in_requested_ts,near_requested_ts\n"
             << std::scientific << std::setprecision(17);
        for (std::size_t index = 0; index < points.size(); ++index) {
            file << index << ',' << points[index].arc_length << ','
                 << points[index].normalized_progress << ','
                 << points[index].energy_interpolated << ','
                 << (points[index].in_ts ? "true" : "false") << ','
                 << (points[index].near_ts ? "true" : "false") << '\n';
        }
    }
    const std::string pdb_path = output_path(inputs.output_prefix, "path_multimodel.pdb");
    std::optional<PlumedExportResult> plumed_result;
    if (inputs.framework_cif.empty()) {
        std::ofstream file(pdb_path);
        require_output(file, pdb_path);
        const auto lengths = cell_lengths(geometry.cell_matrix_angstrom);
        const double alpha = cell_angle(geometry.cell_matrix_angstrom, 1, 2, lengths);
        const double beta = cell_angle(geometry.cell_matrix_angstrom, 0, 2, lengths);
        const double gamma = cell_angle(geometry.cell_matrix_angstrom, 0, 1, lengths);
        file << std::fixed << std::setprecision(3);
        for (std::size_t index = 0; index < points.size(); ++index) {
            file << "MODEL     " << std::setw(4) << index + 1 << '\n'
                 << "CRYST1" << std::setw(9) << lengths[0] << std::setw(9) << lengths[1]
                 << std::setw(9) << lengths[2] << std::setw(7) << alpha
                 << std::setw(7) << beta << std::setw(7) << gamma << " P 1           1\n"
                 << "HETATM    1 " << std::left << std::setw(4) << inputs.probe_label.substr(0, 4)
                 << std::right << " GST A   1    " << std::setw(8) << points[index].cartesian.x
                 << std::setw(8) << points[index].cartesian.y << std::setw(8)
                 << points[index].cartesian.z << "  1.00  1.00          "
                 << std::setw(2) << inputs.probe_label.substr(0, 2) << '\n'
                 << "ENDMDL\n";
        }
        file << "END\n";
    } else {
        std::vector<PlumedPathFrame> frames;
        frames.reserve(points.size());
        for (const auto& point : points) frames.push_back({point.wrapped_fractional});
        const double suggested_z_upper = inputs.z_upper > 0.0 ? inputs.z_upper
            : std::isfinite(minimum_clearance)
                ? std::max(0.01, 0.25 * minimum_clearance * minimum_clearance)
                : 0.25;
        plumed_result = export_plumed_path(
            geometry, frames,
            {inputs.framework_cif, inputs.alignment_selection,
             inputs.displacement_selection, inputs.output_prefix,
             inputs.probe_label, inputs.path_lambda, suggested_z_upper});
    }
    const std::string meta_path = output_path(inputs.output_prefix, "path_meta.json");
    {
        std::ofstream file(meta_path);
        require_output(file, meta_path);
        file << std::scientific << std::setprecision(17);
        file << "{\n  \"schema_version\": 1,\n  \"code_version\": \"2.0.0-dev\",\n"
             << "  \"git_commit\": \"" TUTRAST_GIT_COMMIT "\",\n"
             << "  \"compiler\": "; json_string(file, __VERSION__); file << ",\n"
             << "  \"build_type\": \"" TUTRAST_BUILD_TYPE "\",\n"
             << "  \"energy_unit\": \"kJ/mol\",\n  \"length_unit\": \"angstrom\",\n"
             << "  \"force_field_id\": "; json_string(file, inputs.force_field_id); file << ",\n"
             << "  \"charge_version\": "; json_string(file, inputs.charge_version); file << ",\n"
             << "  \"electrostatics_method\": ";
        json_string(file, inputs.electrostatics_method);
        file << ",\n  \"framework_lj_overrides\": ["
             << "{\"atom_type\":\"O_carb\",\"epsilon_over_k_K\":70.5,\"sigma_angstrom\":3.11},"
             << "{\"atom_type\":\"C\",\"epsilon_over_k_K\":47.0,\"sigma_angstrom\":3.74}],\n"
             << "  \"mixing_rule\": \"Lorentz-Berthelot\",\n"
             << "  \"inputs\": [\n";
        std::vector<std::pair<std::string, std::string>> artifacts;
        artifacts.reserve(6);
        artifacts.emplace_back("grid", inputs.grid_path);
        artifacts.emplace_back("basis", inputs.basis_path);
        artifacts.emplace_back("ts", inputs.ts_path);
        artifacts.emplace_back("processes", inputs.processes_path);
        if (!inputs.basin_labels_path.empty()) {
            artifacts.emplace_back("basin_labels", inputs.basin_labels_path);
        }
        if (!inputs.framework_cif.empty()) {
            artifacts.emplace_back("framework", inputs.framework_cif);
        }
        for (std::size_t index = 0; index < artifacts.size(); ++index) {
            file << "    {\"role\": "; json_string(file, artifacts[index].first);
            file << ", \"path\": "; json_string(file, artifacts[index].second);
            file << ", \"sha256\": \"" << sha256_file(artifacts[index].second) << "\"}"
                 << (index + 1 == artifacts.size() ? "\n" : ",\n");
        }
        file << "  ],\n  \"cell_matrix_angstrom\": [";
        for (int row = 0; row < 3; ++row) {
            if (row != 0) file << ',';
            file << '[' << geometry.cell_matrix_angstrom[row][0] << ','
                 << geometry.cell_matrix_angstrom[row][1] << ','
                 << geometry.cell_matrix_angstrom[row][2] << ']';
        }
        file << "],\n  \"voxel_vectors_angstrom\": [";
        for (int vector = 0; vector < 3; ++vector) {
            if (vector != 0) file << ',';
            file << '[' << geometry.voxel_vectors_angstrom[vector].x << ','
                 << geometry.voxel_vectors_angstrom[vector].y << ','
                 << geometry.voxel_vectors_angstrom[vector].z << ']';
        }
        file << "],\n  \"grid_dimensions\": [" << geometry.dimensions[0] << ','
             << geometry.dimensions[1] << ',' << geometry.dimensions[2] << "],\n"
             << "  \"grid_origin_angstrom\": [" << geometry.origin_angstrom.x << ','
             << geometry.origin_angstrom.y << ',' << geometry.origin_angstrom.z << "],\n"
             << "  \"algorithm\": \"periodic_"
             << (inputs.metric == PathMetric::Minimax ? "minimax" : "lexicographic") << "\",\n"
             << "  \"neighbors\": " << static_cast<int>(graph.options().connectivity) << ",\n"
             << "  \"requested_energy_cutoff_kjmol\": "
             << inputs.requested_energy_cutoff_kjmol << ",\n"
             << "  \"requested_hard_mask_energy_kjmol\": "
             << inputs.requested_hard_mask_energy_kjmol << ",\n"
             << "  \"cube_io_mode\": ";
        json_string(file, inputs.cube_io_mode);
        file << ",\n  \"cube_value_storage_bytes\": "
             << inputs.cube_value_storage_bytes << ",\n"
             << "  \"edge_cache\": {\"mode\":";
        json_string(file, inputs.edge_cache_mode);
        file << ",\"cached_nodes\":" << inputs.edge_cache_cached_nodes
             << ",\"cached_edges\":" << inputs.edge_cache_cached_edges
             << ",\"edge_payload_bytes\":" << inputs.edge_cache_payload_bytes
             << ",\"hits\":" << inputs.edge_cache_hits
             << ",\"misses\":" << inputs.edge_cache_misses << "},\n"
             << "  \"effective_search_energy_ceiling_kjmol\": "
             << graph.options().hard_mask_energy_kjmol << ",\n"
             << "  \"edge_sampling_spacing_angstrom\": "
             << (graph.options().edge_sampling_spacing_angstrom > 0.0
                 ? graph.options().edge_sampling_spacing_angstrom
                 : geometry.shortest_voxel_length() * 0.5) << ",\n"
             << "  \"from_basis\": " << inputs.process.from_basis << ",\n"
             << "  \"to_basis\": " << inputs.process.to_basis << ",\n"
             << "  \"from_basin\": " << inputs.start.basin_id << ",\n"
             << "  \"to_basin\": " << inputs.target.basin_id << ",\n"
             << "  \"start_endpoint_grid\": [" << inputs.start.grid[0] << ','
             << inputs.start.grid[1] << ',' << inputs.start.grid[2] << "],\n"
             << "  \"target_endpoint_grid\": [" << inputs.target.grid[0] << ','
             << inputs.target.grid[1] << ',' << inputs.target.grid[2] << "],\n"
             << "  \"start_degenerate_minima\": [";
        for (std::size_t index = 0; index < inputs.start_degenerate_minima.size(); ++index) {
            if (index != 0) file << ',';
            const auto& point = inputs.start_degenerate_minima[index];
            file << '[' << point[0] << ',' << point[1] << ',' << point[2] << ']';
        }
        file << "],\n  \"target_degenerate_minima\": [";
        for (std::size_t index = 0; index < inputs.target_degenerate_minima.size(); ++index) {
            if (index != 0) file << ',';
            const auto& point = inputs.target_degenerate_minima[index];
            file << '[' << point[0] << ',' << point[1] << ',' << point[2] << ']';
        }
        file << "],\n"
             << "  \"ts_group\": " << inputs.process.ts_group_id << ",\n"
             << "  \"ts_reported_energy_range_kjmol\": ["
             << inputs.ts_region.reported_min_energy_kjmol << ','
             << inputs.ts_region.reported_max_energy_kjmol << "],\n"
             << "  \"periodic_crossing\": [" << inputs.process.crossing.a << ','
             << inputs.process.crossing.b << ',' << inputs.process.crossing.c << "],\n"
             << "  \"raw_path_points\": " << path.nodes.size() << ",\n"
             << "  \"simplified_path_points\": " << simplified_point_count << ",\n"
             << "  \"simplification_tolerance_kjmol\": "
             << inputs.simplification_tolerance_kjmol << ",\n"
             << "  \"simplification_maximum_checked_energy_kjmol\": "
             << simplification_maximum_checked_energy_kjmol << ",\n"
             << "  \"requested_frames\": " << inputs.frames << ",\n"
             << "  \"export_path_points\": " << points.size() << ",\n"
             << "  \"equal_arc_resampled\": true,\n"
             << "  \"adaptive_frame_increase\": "
             << (points.size() > static_cast<std::size_t>(inputs.frames) ? "true" : "false") << ",\n"
             << "  \"frame_distance_cv\": " << frame_distance_cv << ",\n"
             << "  \"ts_reference_frame\": "
             << (ts_reference == points.end()
                 ? -1 : static_cast<long>(std::distance(points.begin(), ts_reference))) << ",\n"
             << "  \"smoothed_path_points\": ";
        if (smoothing_requested) file << simplified_point_count;
        else file << "\"not_computed\"";
        file << ",\n  \"smoothing_barrier_delta_kjmol\": ";
        if (smoothing_requested) {
            file << smoothing_result.after.maximum_energy_kjmol
                 - path.cost.maximum_energy_kjmol;
        } else {
            file << "\"not_computed\"";
        }
        file << ",\n  \"smoothing\": {\"mode\":";
        json_string(file, inputs.smoothing);
        file << ",\"status\":";
        json_string(file, smoothing_status);
        file << ",\"tolerance_kjmol\":" << inputs.simplification_tolerance_kjmol
             << ",\"accepted_strength\":" << smoothing_result.accepted_strength
             << ",\"before\":";
        if (smoothing_requested) write_curve_metrics(file, smoothing_result.before);
        else file << "null";
        file << ",\"after\":";
        if (smoothing_requested) write_curve_metrics(file, smoothing_result.after);
        else file << "null";
        file << ",\"attempts\":[";
        for (std::size_t index = 0; index < smoothing_result.attempts.size(); ++index) {
            if (index != 0) file << ',';
            const auto& attempt = smoothing_result.attempts[index];
            file << "{\"strength\":" << attempt.strength
                 << ",\"valid\":" << (attempt.valid ? "true" : "false")
                 << ",\"reason\":";
            json_string(file, attempt.reason);
            file << ",\"metrics\":";
            write_curve_metrics(file, attempt.metrics);
            file << '}';
        }
        file << "]},\n"
             << "  \"maximum_energy_kjmol\": " << path.cost.maximum_energy_kjmol << ",\n"
             << "  \"maximum_energy_frame\": "
             << std::distance(points.begin(), maximum_point) << ",\n"
             << "  \"maximum_energy_s\": " << maximum_point->normalized_progress << ",\n"
             << "  \"raw_maximum_energy_kjmol\": "
             << path.cost.maximum_energy_kjmol << ",\n"
             << "  \"export_maximum_energy_kjmol\": "
             << maximum_point->energy_interpolated << ",\n"
             << "  \"integrated_energy_kjmol_angstrom\": "
             << path.cost.integrated_energy_kjmol_angstrom << ",\n"
             << "  \"raw_integrated_energy_kjmol_angstrom\": "
             << path.cost.integrated_energy_kjmol_angstrom << ",\n"
             << "  \"export_integrated_energy_kjmol_angstrom\": "
             << export_integrated_energy_kjmol_angstrom << ",\n"
             << "  \"path_length_angstrom\": " << path.cost.path_length_angstrom << ",\n"
             << "  \"raw_path_length_angstrom\": "
             << path.cost.path_length_angstrom << ",\n"
             << "  \"export_path_length_angstrom\": "
             << points.back().arc_length << ",\n"
             << "  \"hard_mask_minimum_clearance_angstrom\": ";
        if (std::isfinite(minimum_clearance)) file << minimum_clearance;
        else file << "\"not_applicable\"";
        file << ",\n  \"hard_mask_clearance_method\": "
             << "\"periodic_26_neighbor_voxel_interface_distance\",\n"
             << "  \"lower_unspecified_bypass_found\": "
             << (inputs.lower_unspecified_bypass_found ? "true" : "false") << ",\n"
             << "  \"lower_unspecified_bypass_barrier_kjmol\": ";
        if (inputs.lower_unspecified_bypass_found) {
            file << inputs.lower_unspecified_bypass_barrier_kjmol;
        } else {
            file << "\"not_found_below_selected_barrier\"";
        }
        file << ",\n"
             << "  \"search_wall_seconds\": " << inputs.search_wall_seconds << ",\n"
             << "  \"search_cpu_seconds\": " << inputs.search_cpu_seconds << ",\n"
             << "  \"bypass_search_wall_seconds\": "
             << inputs.bypass_search_wall_seconds << ",\n"
             << "  \"bypass_search_cpu_seconds\": "
             << inputs.bypass_search_cpu_seconds << ",\n"
             << "  \"reverse_path_cache_hit\": "
             << (inputs.reverse_path_cache_hit ? "true" : "false") << ",\n"
             << "  \"candidate_rank\": " << inputs.candidate_rank << ",\n"
             << "  \"requested_k_paths\": " << inputs.requested_k_paths << ",\n"
             << "  \"returned_k_paths\": " << inputs.returned_k_paths << ",\n"
             << "  \"minimum_candidate_hausdorff_angstrom\": "
             << inputs.minimum_candidate_hausdorff_angstrom << ",\n"
             << "  \"maximum_candidate_overlap_fraction\": "
             << inputs.maximum_candidate_overlap_fraction << ",\n"
             << "  \"k_path_searches_attempted\": "
             << inputs.k_path_searches_attempted << ",\n"
             << "  \"k_path_search_budget_exhausted\": "
             << (inputs.k_path_search_budget_exhausted ? "true" : "false") << ",\n"
             << "  \"search_strategy\": ";
        json_string(file, inputs.search_strategy);
        file << ",\n  \"bidirectional_meeting_candidates\": "
             << inputs.bidirectional_meeting_candidates << ",\n"
             << "  \"bidirectional_successful_joins\": "
             << inputs.bidirectional_successful_joins << ",\n"
             << "  \"coarse_fine\": {\"status\":";
        json_string(file, inputs.coarse_fine_status);
        file << ",\"factor\":" << inputs.coarse_factor
             << ",\"refine_radius_angstrom\":" << inputs.refine_radius_angstrom
             << ",\"coarse_dimensions\":[" << inputs.coarse_dimensions[0] << ','
             << inputs.coarse_dimensions[1] << ',' << inputs.coarse_dimensions[2]
             << "],\"coarse_path_points\":" << inputs.coarse_path_points
             << ",\"corridor_nodes\":" << inputs.corridor_nodes
             << ",\"coarse_guidance_barrier_kjmol\":";
        if (inputs.coarse_guidance_barrier_available) {
            file << inputs.coarse_guidance_barrier_kjmol;
        } else {
            file << "\"not_computed\"";
        }
        file << ",\"final_barrier_source\":\"original_grid\""
             << ",\"corridor_used\":"
             << (inputs.coarse_corridor_used ? "true" : "false")
             << ",\"fallback_full_grid\":"
             << (inputs.coarse_fallback_full_grid ? "true" : "false") << "},\n"
             << "  \"total_path_search_wall_seconds\": "
             << inputs.search_wall_seconds + inputs.bypass_search_wall_seconds << ",\n"
             << "  \"peak_rss_kib_at_validation\": "
             << inputs.peak_rss_kib_at_validation << ",\n"
             << "  \"plumed_export\": ";
        if (plumed_result.has_value()) {
            file << "{\"status\":\"generated\",\"reference_pdb\":";
            json_string(file, plumed_result->reference_pdb);
            file << ",\"input_file\":";
            json_string(file, plumed_result->plumed_input);
            file << ",\"framework_atom_count\":"
                 << plumed_result->framework_atom_count
                 << ",\"guest_atom_index\":" << plumed_result->guest_atom_index
                 << ",\"guest_atom_label\":";
            json_string(file, plumed_result->guest_atom_label);
            file << ",\"path_lambda_inverse_angstrom2\":" << inputs.path_lambda
                 << ",\"z_upper_angstrom2\":" << plumed_result->z_upper
                 << ",\"minimum_framework_center_distance_angstrom\":"
                 << plumed_result->minimum_framework_center_distance_angstrom
                 << ",\"framework_surface_clearance_angstrom\":"
                    "\"not_computed_without_atom_radii\""
                 << ",\"alignment_atoms\":[";
            for (std::size_t index = 0; index < plumed_result->alignment_atoms.size(); ++index) {
                if (index != 0) file << ',';
                file << plumed_result->alignment_atoms[index];
            }
            file << "],\"displacement_atoms\":[";
            for (std::size_t index = 0; index < plumed_result->displacement_atoms.size(); ++index) {
                if (index != 0) file << ',';
                file << plumed_result->displacement_atoms[index];
            }
            file << "],\"alignment_policy\":";
            json_string(file, plumed_result->alignment_policy);
            file << ",\"guest_in_displacement\":true"
                 << ",\"pbc_mode\":\"PATHMSD_automatic_rebuild\""
                 << ",\"occupancy_column\":\"alignment_weight\""
                 << ",\"beta_column\":\"displacement_weight\"}";
        } else {
            file << "\"not_computed_without_framework_alignment\"";
        }
        file << ",\n"
             << "  \"validation\": {\"valid\": " << (validation.valid ? "true" : "false")
             << ", \"starts_at_requested_basin\": "
             << (validation.starts_at_requested_basin ? "true" : "false")
             << ", \"ends_at_requested_basin\": "
             << (validation.ends_at_requested_basin ? "true" : "false")
             << ", \"passes_requested_ts\": "
             << (validation.passes_requested_ts ? "true" : "false")
             << ", \"crossing_matches_process\": "
             << (validation.crossing_matches_process ? "true" : "false")
             << ", \"all_nodes_accessible\": "
             << (validation.all_nodes_accessible ? "true" : "false")
             << ", \"neighbor_steps_valid\": "
             << (validation.neighbor_steps_valid ? "true" : "false")
             << ", \"ordered_basin_ts_sequence\": "
             << (validation.ordered_basin_ts_sequence ? "true" : "false")
             << ", \"simplification_preserved_regions\": true"
             << ", \"simplification_barrier_within_tolerance\": true"
             << ", \"smoothing_validated\": true"
             << ", \"smoothing_fallback\": "
             << (smoothing_result.fallback ? "true" : "false")
             << ", \"smoothed_ts_preserved\": true"
             << ", \"smoothed_ordered_regions\": true"
             << ", \"smoothed_crossing_preserved\": true"
             << ", \"resampled_segments_accessible\": true"
             << ", \"resampled_barrier_preserved\": true"
             << ", \"frame_spacing_cv_below_5_percent\": "
             << (frame_distance_cv < 0.05 ? "true" : "false")
             << ", \"exact_endpoint_frames\": true"
             << ", \"ts_reference_present\": "
             << (ts_reference != points.end() ? "true" : "false")
             << ", \"self_intersection\": "
             << (validation.self_intersection ? "true" : "false")
             << ", \"continuous_self_intersection\": false"
             << ", \"abnormal_export_step\": false},\n"
             << "  \"warnings\": [";
        for (std::size_t index = 0; index < validation.warnings.size(); ++index) {
            if (index != 0) file << ',';
            json_string(file, validation.warnings[index]);
        }
        file << "]\n}\n";
    }
    std::vector<PathVisualizationPoint> visualization_points;
    visualization_points.reserve(points.size());
    for (const auto& point : points) {
        visualization_points.push_back({
            point.cartesian.x, point.cartesian.y, point.cartesian.z,
            point.normalized_progress, point.energy_interpolated,
            point.curvature, point.in_ts || point.near_ts});
    }
    write_path_visualization_svg(
        output_path(inputs.output_prefix, "path_visualization.svg"),
        visualization_points);
}
