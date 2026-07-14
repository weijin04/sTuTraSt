#include "legacy_network_export.h"

#include "markov_diffusion.h"
#include "sha256.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace {

std::string temperature_tag(double temperature_K) {
    std::ostringstream output;
    if (std::abs(temperature_K - std::round(temperature_K)) < 1.0e-9) {
        output << static_cast<long long>(std::llround(temperature_K));
    } else {
        output << std::fixed << std::setprecision(6) << temperature_K;
        std::string result = output.str();
        while (!result.empty() && result.back() == '0') result.pop_back();
        if (!result.empty() && result.back() == '.') result.pop_back();
        std::replace(result.begin(), result.end(), '.', 'p');
        return result;
    }
    return output.str();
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
                    output << "\\u00" << std::hex << std::setw(2)
                           << std::setfill('0') << static_cast<int>(character)
                           << std::dec << std::setfill(' ');
                } else {
                    output << static_cast<char>(character);
                }
        }
    }
    output << '"';
}

const ClusterPoint& minimum_point(const Cluster& cluster, const Grid& grid) {
    if (cluster.points.empty()) {
        throw std::runtime_error("cannot export an empty legacy basin");
    }
    return *std::min_element(
        cluster.points.begin(), cluster.points.end(),
        [&](const ClusterPoint& left, const ClusterPoint& right) {
            return grid.energy_at(left.x, left.y, left.z)
                 < grid.energy_at(right.x, right.y, right.z);
        });
}

}  // namespace

LegacyNetworkArtifacts write_legacy_network_export(
    const std::string& output_prefix,
    double temperature_K,
    double legacy_kappa,
    const std::vector<Process>& processes,
    const ClusterManager& clusters,
    const GridGeometry& geometry,
    const std::string& input_path,
    const std::string& grid_path) {
    if (output_prefix.empty() || !(temperature_K > 0.0)
        || !std::isfinite(temperature_K) || !(legacy_kappa > 0.0)
        || !std::isfinite(legacy_kappa) || processes.empty()) {
        throw std::invalid_argument(
            "legacy network export requires a prefix, temperature, kappa and processes");
    }

    std::set<int> cluster_ids;
    for (const auto& process : processes) {
        cluster_ids.insert(process.from_cluster_orig);
        cluster_ids.insert(process.to_cluster_orig);
    }
    std::map<int, std::size_t> state_index;
    std::vector<int> ordered_cluster_ids(cluster_ids.begin(), cluster_ids.end());
    std::vector<NetworkState> states;
    states.reserve(ordered_cluster_ids.size());
    for (const int cluster_id : ordered_cluster_ids) {
        const Cluster& cluster = clusters.get_cluster(cluster_id);
        const ClusterPoint& point = minimum_point(cluster, *clusters.grid());
        NetworkState state;
        state.id = "basin_" + std::to_string(cluster_id);
        state.fractional_position = {
            static_cast<double>(point.x) / geometry.dimensions[0],
            static_cast<double>(point.y) / geometry.dimensions[1],
            static_cast<double>(point.z) / geometry.dimensions[2]};
        state_index.emplace(cluster_id, states.size());
        states.push_back(std::move(state));
    }

    std::vector<NetworkEdge> used_edges;
    used_edges.reserve(processes.size());
    for (std::size_t index = 0; index < processes.size(); ++index) {
        const auto& process = processes[index];
        if (!std::isfinite(process.rate) || process.rate < 0.0) {
            throw std::runtime_error("legacy process has an invalid rate");
        }
        NetworkEdge edge;
        edge.id = "process_" + std::to_string(index + 1);
        edge.from = state_index.at(process.from_cluster_orig);
        edge.to = state_index.at(process.to_cluster_orig);
        edge.rate_per_s = process.rate;
        edge.crossing = {process.cross.i, process.cross.j, process.cross.k};
        edge.transmission_coefficient = legacy_kappa;
        used_edges.push_back(std::move(edge));
    }
    const std::vector<double> equilibrium = infer_stationary_distribution(
        states.size(), used_edges);
    const double maximum_probability = *std::max_element(
        equilibrium.begin(), equilibrium.end());
    constexpr double gas_constant_kjmolK = 0.0083144621;
    for (std::size_t index = 0; index < states.size(); ++index) {
        states[index].equilibrium_probability = equilibrium[index];
        states[index].free_energy_kjmol = -gas_constant_kjmolK * temperature_K
            * std::log(equilibrium[index] / maximum_probability);
    }

    const std::string root = output_prefix + "_T" + temperature_tag(temperature_K);
    LegacyNetworkArtifacts artifacts{
        root + "_network_states.csv",
        root + "_network_edges.csv",
        root + "_cell.dat",
        root + "_network_meta.json"};
    {
        std::ofstream output(artifacts.states_path);
        if (!output) throw std::runtime_error("cannot write " + artifacts.states_path);
        output << "state_id,frac_x,frac_y,frac_z,free_energy_kjmol,equilibrium_probability,cluster_id,tunnel_id\n"
               << std::scientific << std::setprecision(17);
        for (std::size_t index = 0; index < states.size(); ++index) {
            const Cluster& cluster = clusters.get_cluster(ordered_cluster_ids[index]);
            const auto& state = states[index];
            output << state.id << ',' << state.fractional_position.x << ','
                   << state.fractional_position.y << ',' << state.fractional_position.z << ','
                   << state.free_energy_kjmol << ',' << state.equilibrium_probability << ','
                   << ordered_cluster_ids[index] << ',' << cluster.tunnel_id << '\n';
        }
    }
    {
        std::ofstream output(artifacts.edges_path);
        if (!output) throw std::runtime_error("cannot write " + artifacts.edges_path);
        output << "edge_id,from_state,to_state,rate_per_s,image_a,image_b,image_c,kappa,ts_group_id,tunnel_id\n"
               << std::scientific << std::setprecision(17);
        for (std::size_t index = 0; index < processes.size(); ++index) {
            const auto& process = processes[index];
            const auto& edge = used_edges[index];
            // The legacy rate already contains kappa=0.5. Export the pre-kappa
            // rate plus kappa so the modern diffusion command reproduces it
            // exactly while retaining auditable transmission metadata.
            output << edge.id << ',' << states[edge.from].id << ',' << states[edge.to].id
                   << ',' << process.rate / legacy_kappa << ',' << edge.crossing.a << ','
                   << edge.crossing.b << ',' << edge.crossing.c << ',' << legacy_kappa << ','
                   << (process.tsgroup_id + 1) << ',' << process.tunnel_id << '\n';
        }
    }
    {
        std::ofstream output(artifacts.cell_path);
        if (!output) throw std::runtime_error("cannot write " + artifacts.cell_path);
        output << std::scientific << std::setprecision(17);
        for (const auto& row : geometry.cell_matrix_angstrom) {
            output << row[0] << ' ' << row[1] << ' ' << row[2] << '\n';
        }
    }
    {
        std::ofstream output(artifacts.metadata_path);
        if (!output) throw std::runtime_error("cannot write " + artifacts.metadata_path);
        output << std::scientific << std::setprecision(17);
        output << "{\n  \"schema_version\": \"2.0\",\n"
               << "  \"physical_quantity\": \"D_self_infinite_input_network\",\n"
               << "  \"temperature_K\": " << temperature_K << ",\n"
               << "  \"energy_unit\": \"kJ/mol\",\n"
               << "  \"length_unit\": \"angstrom\",\n"
               << "  \"rate_unit\": \"s^-1\",\n"
               << "  \"equilibrium_probability_source\": "
                  "\"stationary_distribution_of_legacy_rate_matrix\",\n"
               << "  \"free_energy_source\": \"-RT_ln_stationary_probability_relative_to_maximum\",\n"
               << "  \"legacy_rate_contains_transmission_coefficient\": true,\n"
               << "  \"transmission_coefficient\": " << legacy_kappa << ",\n"
               << "  \"state_count\": " << states.size() << ",\n"
               << "  \"directed_edge_count\": " << used_edges.size() << ",\n"
               << "  \"input_files\": {\n    \"input_param\": {\"path\": ";
        json_string(output, input_path);
        output << ", \"sha256\": "; json_string(output, sha256_file(input_path));
        output << "},\n    \"grid\": {\"path\": "; json_string(output, grid_path);
        output << ", \"sha256\": "; json_string(output, sha256_file(grid_path));
        output << "}\n  },\n  \"artifacts\": {\n    \"states\": ";
        json_string(output, artifacts.states_path);
        output << ",\n    \"edges\": "; json_string(output, artifacts.edges_path);
        output << ",\n    \"cell\": "; json_string(output, artifacts.cell_path);
        output << "\n  }\n}\n";
    }
    return artifacts;
}
