#include "conformer_network.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <unordered_map>

namespace {

struct SwitchingRate {
    std::string edge_id;
    std::string from_conformer;
    std::string to_conformer;
    double temperature_K = 0.0;
    double rate_per_s = 0.0;
};

struct BasinMapping {
    std::string from_conformer;
    std::string to_conformer;
    std::string from_state;
    std::string to_state;
};

std::vector<std::string> split(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ',')) fields.push_back(field);
    return fields;
}

std::unordered_map<std::string, std::size_t> header(const std::string& line) {
    const auto fields = split(line);
    std::unordered_map<std::string, std::size_t> result;
    for (std::size_t index = 0; index < fields.size(); ++index) {
        if (!result.emplace(fields[index], index).second) {
            throw std::runtime_error("duplicate joint-network CSV column");
        }
    }
    return result;
}

const std::string& field(const std::vector<std::string>& fields,
                         const std::unordered_map<std::string, std::size_t>& columns,
                         const std::string& name) {
    const auto found = columns.find(name);
    if (found == columns.end() || found->second >= fields.size()) {
        throw std::runtime_error("joint-network CSV missing field " + name);
    }
    return fields[found->second];
}

double number(const std::string& text, const std::string& name) {
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value)) {
        throw std::runtime_error("invalid joint-network " + name);
    }
    return value;
}

std::vector<SwitchingRate> read_rates(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open conformer switching rates: " + path);
    std::string line;
    if (!std::getline(file, line)) throw std::runtime_error("conformer switching rates are empty");
    const auto columns = header(line);
    std::vector<SwitchingRate> result;
    std::set<std::pair<std::string, double>> identities;
    while (std::getline(file, line)) {
        if (line.empty()) continue;
        const auto fields = split(line);
        SwitchingRate rate;
        rate.edge_id = field(fields, columns, "edge_id");
        rate.from_conformer = field(fields, columns, "from_conformer");
        rate.to_conformer = field(fields, columns, "to_conformer");
        rate.temperature_K = number(field(fields, columns, "temperature"), "temperature");
        rate.rate_per_s = number(field(fields, columns, "rate_per_s"), "rate_per_s");
        if (rate.edge_id.empty() || rate.from_conformer.empty() || rate.to_conformer.empty()
            || rate.from_conformer == rate.to_conformer || rate.temperature_K <= 0.0
            || rate.rate_per_s < 0.0
            || !identities.emplace(rate.edge_id, rate.temperature_K).second) {
            throw std::runtime_error("invalid or duplicate conformer switching rate row");
        }
        result.push_back(std::move(rate));
    }
    if (result.empty()) throw std::runtime_error("conformer switching rates contain no rows");
    return result;
}

std::vector<BasinMapping> read_mappings(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open conformer basin mapping: " + path);
    std::string line;
    if (!std::getline(file, line)) throw std::runtime_error("conformer basin mapping is empty");
    const auto columns = header(line);
    std::vector<BasinMapping> result;
    std::set<std::tuple<std::string, std::string, std::string>> identities;
    while (std::getline(file, line)) {
        if (line.empty()) continue;
        const auto fields = split(line);
        BasinMapping mapping = {
            field(fields, columns, "from_conformer"),
            field(fields, columns, "to_conformer"),
            field(fields, columns, "from_state"),
            field(fields, columns, "to_state"),
        };
        if (mapping.from_conformer.empty() || mapping.to_conformer.empty()
            || mapping.from_state.empty() || mapping.to_state.empty()
            || !identities.emplace(mapping.from_conformer, mapping.to_conformer,
                                    mapping.from_state).second) {
            throw std::runtime_error("missing or ambiguous conformer basin mapping");
        }
        result.push_back(std::move(mapping));
    }
    return result;
}

bool same_cell(const Matrix3d& left, const Matrix3d& right) {
    for (int row = 0; row < 3; ++row) for (int column = 0; column < 3; ++column) {
        if (std::abs(left[row][column] - right[row][column]) > 1.0e-10
            * std::max({1.0, std::abs(left[row][column]), std::abs(right[row][column])})) return false;
    }
    return true;
}

std::string output_path(const std::string& prefix, const std::string& suffix) {
    return prefix.empty() ? suffix : prefix + "_" + suffix;
}

}  // namespace

std::vector<JointConformerDiffusionResult> solve_joint_conformer_networks(
    const EnsembleDiffusionResult& ensemble,
    const std::string& switching_rates_csv,
    const std::string& basin_mapping_csv) {
    const auto rates = read_rates(switching_rates_csv);
    const auto mappings = read_mappings(basin_mapping_csv);
    std::map<double, std::vector<const ConformerDiffusionResult*>> groups;
    for (const auto& conformer : ensemble.conformers) {
        groups[conformer.manifest.temperature_K].push_back(&conformer);
    }
    std::vector<JointConformerDiffusionResult> results;
    for (const auto& [temperature, conformers] : groups) {
        JointConformerDiffusionResult result;
        result.temperature_K = temperature;
        double weight_sum = 0.0;
        for (const auto* conformer : conformers) weight_sum += conformer->manifest.effective_weight;
        if (std::abs(weight_sum - 1.0) > 1.0e-10) {
            result.warnings.push_back("joint_network_requires_unit_conformer_weight_sum");
            results.push_back(std::move(result));
            continue;
        }
        const Matrix3d cell = conformers.front()->cell_angstrom;
        if (std::any_of(conformers.begin(), conformers.end(), [&](const auto* conformer) {
                return !same_cell(cell, conformer->cell_angstrom);
            })) {
            result.warnings.push_back("joint_network_requires_a_common_cell_or_explicit_cell_mapping");
            results.push_back(std::move(result));
            continue;
        }
        std::map<std::string, const ConformerDiffusionResult*> by_id;
        std::map<std::pair<std::string, std::string>, std::size_t> joint_index;
        std::vector<NetworkState> states;
        for (const auto* conformer : conformers) {
            by_id[conformer->manifest.conformer_id] = conformer;
            for (const auto& state : conformer->states) {
                joint_index[{conformer->manifest.conformer_id, state.id}] = states.size();
                NetworkState joint = state;
                joint.id = conformer->manifest.conformer_id + "::" + state.id;
                joint.equilibrium_probability *= conformer->manifest.effective_weight;
                states.push_back(std::move(joint));
            }
        }
        std::vector<NetworkEdge> edges;
        for (const auto* conformer : conformers) {
            for (const auto& edge : conformer->edges) {
                NetworkEdge joint = edge;
                joint.id = conformer->manifest.conformer_id + "::guest::" + edge.id;
                joint.from = joint_index.at({conformer->manifest.conformer_id,
                                             conformer->states[edge.from].id});
                joint.to = joint_index.at({conformer->manifest.conformer_id,
                                           conformer->states[edge.to].id});
                edges.push_back(std::move(joint));
            }
        }
        for (const auto& rate : rates) {
            if (rate.temperature_K != temperature) continue;
            if (by_id.count(rate.from_conformer) == 0 || by_id.count(rate.to_conformer) == 0) {
                throw std::runtime_error("switching rate references a conformer absent at its temperature");
            }
            std::size_t mapped = 0;
            for (const auto& mapping : mappings) {
                if (mapping.from_conformer != rate.from_conformer
                    || mapping.to_conformer != rate.to_conformer) continue;
                const auto from = joint_index.find({mapping.from_conformer, mapping.from_state});
                const auto to = joint_index.find({mapping.to_conformer, mapping.to_state});
                if (from == joint_index.end() || to == joint_index.end()) {
                    throw std::runtime_error("basin mapping references an unknown joint state");
                }
                edges.push_back({rate.edge_id + "::" + mapping.from_state,
                                 from->second, to->second, rate.rate_per_s, {}, 1.0});
                ++mapped;
            }
            if (mapped != by_id.at(rate.from_conformer)->states.size()) {
                throw std::runtime_error("switching edge lacks a unique mapping for every source basin");
            }
        }
        result.state_count = states.size();
        result.edge_count = edges.size();
        result.diffusion = solve_periodic_markov_diffusion(states, edges, cell);
        result.states = states;
        result.edges = edges;
        result.computed = result.diffusion.converged;
        result.warnings.insert(result.warnings.end(), result.diffusion.warnings.begin(),
                               result.diffusion.warnings.end());
        results.push_back(std::move(result));
    }
    return results;
}

void write_joint_conformer_outputs(
    const std::string& output_prefix,
    const std::vector<JointConformerDiffusionResult>& results) {
    std::ofstream json(output_path(output_prefix, "joint_conformer_diffusion.json"));
    if (!json) throw std::runtime_error("cannot write joint conformer diffusion JSON");
    json << std::scientific << std::setprecision(17)
         << "{\n  \"schema_version\": 1,\n  \"physical_quantity\": \"D_self_infinite\",\n"
         << "  \"method\": \"joint_conformer_basin_periodic_ctmc\",\n"
         << "  \"units\": \"m^2/s\",\n  \"temperatures\": [\n";
    for (std::size_t index = 0; index < results.size(); ++index) {
        const auto& result = results[index];
        json << "    {\"temperature_K\": " << result.temperature_K
             << ", \"status\": \"" << (result.computed ? "computed" : "failed") << "\""
             << ", \"state_count\": " << result.state_count
             << ", \"edge_count\": " << result.edge_count;
        if (result.computed) {
            const auto& d = result.diffusion.tensor_m2_per_s;
            json << ", \"tensor\": [[" << d[0][0] << ',' << d[0][1] << ',' << d[0][2]
                 << "],[" << d[1][0] << ',' << d[1][1] << ',' << d[1][2]
                 << "],[" << d[2][0] << ',' << d[2][1] << ',' << d[2][2] << "]]"
                 << ", \"detailed_balance_max_residual\": "
                 << result.diffusion.detailed_balance.maximum_residual
                 << ", \"detailed_balance_within_tolerance\": "
                 << (result.diffusion.detailed_balance.within_tolerance ? "true" : "false")
                 << ", \"missing_reverse_edges\": "
                 << result.diffusion.detailed_balance.missing_reverse_edge_ids.size();
        }
        json << ", \"warnings\": [";
        for (std::size_t warning = 0; warning < result.warnings.size(); ++warning) {
            json << (warning ? "," : "") << '"' << result.warnings[warning] << '"';
        }
        json << "]}" << (index + 1 == results.size() ? "\n" : ",\n");
    }
    json << "  ]\n}\n";

    std::ofstream states_file(output_path(output_prefix, "joint_network_states.csv"));
    std::ofstream edges_file(output_path(output_prefix, "joint_network_edges.csv"));
    if (!states_file || !edges_file) throw std::runtime_error("cannot write joint network CSV files");
    states_file << "temperature_K,state_id,frac_x,frac_y,frac_z,free_energy_kjmol,"
                   "equilibrium_probability\n" << std::scientific << std::setprecision(17);
    edges_file << "temperature_K,edge_id,from_state,to_state,rate_per_s,image_a,image_b,image_c,kappa\n"
               << std::scientific << std::setprecision(17);
    for (const auto& result : results) {
        for (const auto& state : result.states) {
            states_file << result.temperature_K << ',' << state.id << ','
                        << state.fractional_position.x << ',' << state.fractional_position.y << ','
                        << state.fractional_position.z << ',' << state.free_energy_kjmol << ','
                        << state.equilibrium_probability << '\n';
        }
        for (const auto& edge : result.edges) {
            edges_file << result.temperature_K << ',' << edge.id << ','
                       << result.states.at(edge.from).id << ',' << result.states.at(edge.to).id << ','
                       << edge.rate_per_s << ',' << edge.crossing.a << ',' << edge.crossing.b << ','
                       << edge.crossing.c << ',' << edge.transmission_coefficient << '\n';
        }
    }
}
