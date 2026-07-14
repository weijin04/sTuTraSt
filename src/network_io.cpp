#include "network_io.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace {

std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ',')) {
        const auto first = field.find_first_not_of(" \t\r");
        const auto last = field.find_last_not_of(" \t\r");
        fields.push_back(first == std::string::npos
            ? std::string{} : field.substr(first, last - first + 1));
    }
    return fields;
}

std::unordered_map<std::string, std::size_t> header_map(const std::string& line) {
    const auto fields = split_csv(line);
    std::unordered_map<std::string, std::size_t> result;
    for (std::size_t index = 0; index < fields.size(); ++index) {
        if (!result.emplace(fields[index], index).second) {
            throw std::runtime_error("duplicate CSV column: " + fields[index]);
        }
    }
    return result;
}

const std::string& field(const std::vector<std::string>& fields,
                         const std::unordered_map<std::string, std::size_t>& header,
                         const std::string& name) {
    const auto iterator = header.find(name);
    if (iterator == header.end() || iterator->second >= fields.size()) {
        throw std::runtime_error("missing CSV field: " + name);
    }
    return fields[iterator->second];
}

double number(const std::string& value, const std::string& context) {
    std::size_t consumed = 0;
    const double parsed = std::stod(value, &consumed);
    if (consumed != value.size()) {
        throw std::runtime_error("invalid numeric " + context + ": " + value);
    }
    return parsed;
}

long integer(const std::string& value, const std::string& context) {
    std::size_t consumed = 0;
    const long parsed = std::stol(value, &consumed);
    if (consumed != value.size()) {
        throw std::runtime_error("invalid integer " + context + ": " + value);
    }
    return parsed;
}

void write_json_number(std::ostream& output, double value) {
    if (std::isfinite(value)) {
        output << value;
    } else {
        output << "null";
    }
}

void write_json_string(std::ostream& output, const std::string& value) {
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

std::string output_path(const std::string& prefix, const std::string& suffix) {
    return prefix.empty() ? suffix : prefix + "_" + suffix;
}

}  // namespace

ParsedMarkovNetwork read_markov_network_csv(const std::string& states_path,
                                             const std::string& edges_path) {
    ParsedMarkovNetwork network;
    std::ifstream states_file(states_path);
    if (!states_file) {
        throw std::runtime_error("cannot open states CSV: " + states_path);
    }
    std::string line;
    if (!std::getline(states_file, line)) {
        throw std::runtime_error("states CSV is empty");
    }
    const auto states_header = header_map(line);
    std::unordered_map<std::string, std::size_t> state_indices;
    std::size_t line_number = 1;
    while (std::getline(states_file, line)) {
        ++line_number;
        if (line.empty()) {
            continue;
        }
        const auto fields = split_csv(line);
        NetworkState state;
        state.id = field(fields, states_header, "state_id");
        state.fractional_position = {
            number(field(fields, states_header, "frac_x"), "frac_x"),
            number(field(fields, states_header, "frac_y"), "frac_y"),
            number(field(fields, states_header, "frac_z"), "frac_z"),
        };
        state.free_energy_kjmol = number(
            field(fields, states_header, "free_energy_kjmol"), "free_energy_kjmol");
        state.equilibrium_probability = number(
            field(fields, states_header, "equilibrium_probability"),
            "equilibrium_probability");
        if (state.id.empty() || !state_indices.emplace(state.id, network.states.size()).second) {
            throw std::runtime_error("empty or duplicate state_id at line "
                                     + std::to_string(line_number));
        }
        network.states.push_back(std::move(state));
    }

    std::ifstream edges_file(edges_path);
    if (!edges_file) {
        throw std::runtime_error("cannot open edges CSV: " + edges_path);
    }
    if (!std::getline(edges_file, line)) {
        throw std::runtime_error("edges CSV is empty");
    }
    const auto edges_header = header_map(line);
    std::unordered_map<std::string, bool> edge_ids;
    line_number = 1;
    while (std::getline(edges_file, line)) {
        ++line_number;
        if (line.empty()) {
            continue;
        }
        const auto fields = split_csv(line);
        NetworkEdge edge;
        edge.id = field(fields, edges_header, "edge_id");
        const auto from = state_indices.find(field(fields, edges_header, "from_state"));
        const auto to = state_indices.find(field(fields, edges_header, "to_state"));
        if (from == state_indices.end() || to == state_indices.end()) {
            throw std::runtime_error("edge references unknown state at line "
                                     + std::to_string(line_number));
        }
        edge.from = from->second;
        edge.to = to->second;
        edge.rate_per_s = number(field(fields, edges_header, "rate_per_s"), "rate_per_s");
        edge.crossing = {
            static_cast<int>(integer(field(fields, edges_header, "image_a"), "image_a")),
            static_cast<int>(integer(field(fields, edges_header, "image_b"), "image_b")),
            static_cast<int>(integer(field(fields, edges_header, "image_c"), "image_c")),
        };
        const auto kappa_column = edges_header.find("kappa");
        edge.transmission_coefficient = kappa_column == edges_header.end()
            ? 1.0 : number(fields.at(kappa_column->second), "kappa");
        if (edge.id.empty() || !edge_ids.emplace(edge.id, true).second) {
            throw std::runtime_error("empty or duplicate edge_id at line "
                                     + std::to_string(line_number));
        }
        network.input_rates_per_s.push_back(edge.rate_per_s);
        network.edges.push_back(std::move(edge));
    }
    return network;
}

Matrix3d read_cell_matrix(const std::string& path) {
    std::ifstream file(path);
    if (!file) {
        throw std::runtime_error("cannot open cell matrix: " + path);
    }
    std::string contents((std::istreambuf_iterator<char>(file)),
                         std::istreambuf_iterator<char>());
    std::replace(contents.begin(), contents.end(), ',', ' ');
    std::stringstream stream(contents);
    Matrix3d cell = {};
    for (auto& row : cell) {
        for (double& value : row) {
            if (!(stream >> value)) {
                throw std::runtime_error("cell matrix must contain nine row-major numbers");
            }
        }
    }
    std::string extra;
    if (stream >> extra) {
        throw std::runtime_error("cell matrix contains extra values");
    }
    return cell;
}

std::map<std::string, double> read_kappa_overrides(const std::string& path) {
    std::ifstream file(path);
    if (!file) {
        throw std::runtime_error("cannot open kappa CSV: " + path);
    }
    std::string line;
    if (!std::getline(file, line)) {
        throw std::runtime_error("kappa CSV is empty");
    }
    const auto header = header_map(line);
    std::map<std::string, double> result;
    while (std::getline(file, line)) {
        if (line.empty()) {
            continue;
        }
        const auto fields = split_csv(line);
        const std::string id = field(fields, header, "edge_id");
        if (!result.emplace(id, number(field(fields, header, "kappa"), "kappa")).second) {
            throw std::runtime_error("duplicate kappa edge_id: " + id);
        }
    }
    return result;
}

void write_diffusion_outputs(const std::string& prefix,
                             const ParsedMarkovNetwork& network,
                             const DiffusionTensorResult& result,
                             double temperature_K) {
    {
        std::ofstream file(output_path(prefix, "diffusion_tensor.json"));
        if (!file) throw std::runtime_error("cannot write diffusion tensor JSON");
        file << std::scientific << std::setprecision(17);
        file << "{\n  \"schema_version\": 1,\n"
             << "  \"physical_quantity\": \"D_self_infinite\",\n"
             << "  \"method\": \"periodic_ctmc_cell_problem\",\n"
             << "  \"units\": \"m^2/s\",\n"
             << "  \"temperature_K\": " << temperature_K << ",\n"
             << "  \"converged\": " << (result.converged ? "true" : "false") << ",\n"
             << "  \"connected\": " << (result.connected ? "true" : "false") << ",\n"
             << "  \"tensor\": [\n";
        for (int row = 0; row < 3; ++row) {
            file << "    [" << result.tensor_m2_per_s[row][0] << ", "
                 << result.tensor_m2_per_s[row][1] << ", "
                 << result.tensor_m2_per_s[row][2] << "]"
                 << (row == 2 ? "\n" : ",\n");
        }
        file << "  ],\n  \"principal_values\": ["
             << result.principal_values_m2_per_s[0] << ", "
             << result.principal_values_m2_per_s[1] << ", "
             << result.principal_values_m2_per_s[2] << "],\n"
             << "  \"isotropic_mean\": " << result.isotropic_mean_m2_per_s << ",\n"
             << "  \"trace\": " << result.trace_m2_per_s << ",\n"
             << "  \"condition_number\": ";
        write_json_number(file, result.condition_number);
        file << ",\n"
             << "  \"effective_dimension\": " << result.effective_dimension << ",\n"
             << "  \"winding_rank\": " << result.winding_rank << ",\n"
             << "  \"independent_windings\": [";
        for (std::size_t index = 0; index < result.independent_windings.size(); ++index) {
            if (index != 0) file << ", ";
            const auto& winding = result.independent_windings[index];
            file << '[' << winding.a << ", " << winding.b << ", " << winding.c << ']';
        }
        file << "],\n"
             << "  \"stationary_residual\": " << result.stationary_residual << ",\n"
             << "  \"generator_row_sum_residual\": "
             << result.generator_row_sum_residual << ",\n"
             << "  \"poisson_residuals\": [" << result.poisson_residuals[0] << ", "
             << result.poisson_residuals[1] << ", "
             << result.poisson_residuals[2] << "],\n"
             << "  \"detailed_balance_tolerance\": "
             << result.detailed_balance.tolerance << ",\n"
             << "  \"detailed_balance_max_residual\": ";
        write_json_number(file, result.detailed_balance.maximum_residual);
        file << ",\n  \"detailed_balance_within_tolerance\": "
             << (result.detailed_balance.within_tolerance ? "true" : "false")
             << ",\n  \"components\": [";
        for (std::size_t index = 0; index < result.components.size(); ++index) {
            const auto& component = result.components[index];
            file << (index == 0 ? "\n" : ",\n")
                 << "    {\"state_ids\": [";
            for (std::size_t state = 0; state < component.state_ids.size(); ++state) {
                if (state != 0) file << ", ";
                write_json_string(file, component.state_ids[state]);
            }
            file << "], \"closed\": " << (component.closed ? "true" : "false")
                 << ", \"equilibrium_weight\": " << component.equilibrium_weight
                 << ", \"converged\": " << (component.converged ? "true" : "false")
                 << ", \"effective_dimension\": " << component.effective_dimension
                 << ", \"tensor\": [";
            for (int row = 0; row < 3; ++row) {
                if (row != 0) file << ", ";
                file << '[' << component.tensor_m2_per_s[row][0] << ", "
                     << component.tensor_m2_per_s[row][1] << ", "
                     << component.tensor_m2_per_s[row][2] << ']';
            }
            file << "], \"warnings\": [";
            for (std::size_t warning = 0; warning < component.warnings.size(); ++warning) {
                if (warning != 0) file << ", ";
                write_json_string(file, component.warnings[warning]);
            }
            file << "]}";
        }
        file << (result.components.empty() ? "]" : "\n  ]")
             << ",\n  \"warnings\": [";
        for (std::size_t index = 0; index < result.warnings.size(); ++index) {
            if (index != 0) file << ", ";
            write_json_string(file, result.warnings[index]);
        }
        file << "]\n}\n";
    }
    {
        std::ofstream file(output_path(prefix, "diffusion_eigenvectors.csv"));
        if (!file) throw std::runtime_error("cannot write diffusion eigenvectors CSV");
        file << "mode,eigenvalue_m2_per_s,x,y,z\n" << std::scientific
             << std::setprecision(17);
        for (int mode = 0; mode < 3; ++mode) {
            file << mode << ',' << result.principal_values_m2_per_s[mode] << ','
                 << result.principal_directions[0][mode] << ','
                 << result.principal_directions[1][mode] << ','
                 << result.principal_directions[2][mode] << '\n';
        }
    }
    {
        std::ofstream file(output_path(prefix, "detailed_balance_report.csv"));
        if (!file) throw std::runtime_error("cannot write detailed-balance CSV");
        file << "forward_edge_id,reverse_edge_id,logarithmic_residual,within_tolerance\n"
             << std::scientific << std::setprecision(17);
        for (const auto& residual : result.detailed_balance.reversible_edges) {
            file << residual.forward_edge_id << ',' << residual.reverse_edge_id << ','
                 << residual.logarithmic_residual << ','
                 << (residual.logarithmic_residual
                     <= result.detailed_balance.tolerance ? "true" : "false") << '\n';
        }
        for (const std::string& id : result.detailed_balance.missing_reverse_edge_ids) {
            file << id << ",,inf,false\n";
        }
    }
    {
        std::ofstream file(output_path(prefix, "network_states.csv"));
        if (!file) throw std::runtime_error("cannot write normalized states CSV");
        file << "state_id,frac_x,frac_y,frac_z,free_energy_kjmol,equilibrium_probability\n"
             << std::scientific << std::setprecision(17);
        for (const auto& state : network.states) {
            file << state.id << ',' << state.fractional_position.x << ','
                 << state.fractional_position.y << ',' << state.fractional_position.z << ','
                 << state.free_energy_kjmol << ',' << state.equilibrium_probability << '\n';
        }
    }
    {
        std::ofstream file(output_path(prefix, "network_edges.csv"));
        if (!file) throw std::runtime_error("cannot write normalized edges CSV");
        file << "edge_id,from_state,to_state,input_rate_per_s,kappa,used_rate_per_s,image_a,image_b,image_c\n"
             << std::scientific << std::setprecision(17);
        for (std::size_t index = 0; index < network.edges.size(); ++index) {
            const auto& edge = network.edges[index];
            file << edge.id << ',' << network.states[edge.from].id << ','
                 << network.states[edge.to].id << ',' << network.input_rates_per_s[index]
                 << ',' << edge.transmission_coefficient << ',' << edge.rate_per_s << ','
                 << edge.crossing.a << ',' << edge.crossing.b << ',' << edge.crossing.c << '\n';
        }
    }
}
