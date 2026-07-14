#include "path_export.h"

#include "sha256.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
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
    double energy = 0.0;
    double curvature = 0.0;
    bool in_ts = false;
    int basin_id = 0;
    int ts_group_id = 0;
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

std::vector<ExportPoint> export_points(const PathGraph& graph,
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
        point.energy = graph.grid().energy_at(point.grid[0], point.grid[1], point.grid[2]);
        point.in_ts = ts_mask[static_cast<std::size_t>(path.nodes[index])] != 0;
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
        && result.ordered_basin_ts_sequence;
    return result;
}

void write_discrete_path_outputs(
    const PathGraph& graph,
    const DiscretePath& path,
    const PathExportInputs& inputs,
    const std::vector<std::uint8_t>& requested_ts_mask,
    const PathValidationSummary& validation) {
    const auto points = export_points(graph, path, requested_ts_mask, inputs.basin_labels);
    const auto& geometry = graph.grid().geometry();
    const auto maximum_point = std::max_element(
        points.begin(), points.end(),
        [](const ExportPoint& left, const ExportPoint& right) {
            return left.energy < right.energy;
        });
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
                 << ',' << point.energy << ',' << point.energy << ',' << point.curvature
                 << ",not_computed," << (point.in_ts ? "TS" : (basin ? "basin" : "unassigned"))
                 << ',' << basin << ',' << (inputs.basin_labels != nullptr
                     ? point.ts_group_id : point.in_ts ? inputs.process.ts_group_id : 0)
                 << ',' << path.nodes[index] << '\n';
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
        file << "frame_id,arc_length_angstrom,s_normalized,energy_kjmol,in_requested_ts\n"
             << std::scientific << std::setprecision(17);
        for (std::size_t index = 0; index < points.size(); ++index) {
            file << index << ',' << points[index].arc_length << ','
                 << points[index].normalized_progress << ',' << points[index].energy
                 << ',' << (points[index].in_ts ? "true" : "false") << '\n';
        }
    }
    const std::string pdb_path = output_path(inputs.output_prefix, "path_multimodel.pdb");
    {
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
             << "  \"mixing_rule\": \"Lorentz-Berthelot\",\n"
             << "  \"inputs\": [\n";
        std::vector<std::pair<std::string, std::string>> artifacts;
        artifacts.reserve(5);
        artifacts.emplace_back("grid", inputs.grid_path);
        artifacts.emplace_back("basis", inputs.basis_path);
        artifacts.emplace_back("ts", inputs.ts_path);
        artifacts.emplace_back("processes", inputs.processes_path);
        if (!inputs.basin_labels_path.empty()) {
            artifacts.emplace_back("basin_labels", inputs.basin_labels_path);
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
             << "  \"raw_path_points\": " << points.size() << ",\n"
             << "  \"smoothed_path_points\": \"not_computed\",\n"
             << "  \"maximum_energy_kjmol\": " << path.cost.maximum_energy_kjmol << ",\n"
             << "  \"maximum_energy_frame\": "
             << std::distance(points.begin(), maximum_point) << ",\n"
             << "  \"maximum_energy_s\": " << maximum_point->normalized_progress << ",\n"
             << "  \"integrated_energy_kjmol_angstrom\": "
             << path.cost.integrated_energy_kjmol_angstrom << ",\n"
             << "  \"path_length_angstrom\": " << path.cost.path_length_angstrom << ",\n"
             << "  \"search_wall_seconds\": " << inputs.search_wall_seconds << ",\n"
             << "  \"search_cpu_seconds\": " << inputs.search_cpu_seconds << ",\n"
             << "  \"peak_rss_kib_at_validation\": "
             << inputs.peak_rss_kib_at_validation << ",\n"
             << "  \"plumed_export\": \"not_computed_without_framework_alignment\",\n"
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
             << ", \"self_intersection\": "
             << (validation.self_intersection ? "true" : "false") << "},\n"
             << "  \"warnings\": [";
        for (std::size_t index = 0; index < validation.warnings.size(); ++index) {
            if (index != 0) file << ',';
            json_string(file, validation.warnings[index]);
        }
        file << "]\n}\n";
    }
}
