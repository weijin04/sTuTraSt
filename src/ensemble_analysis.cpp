#include "ensemble_analysis.h"

#include "network_io.h"
#include "sha256.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <stdexcept>

namespace {

const std::string& required_file(const ConformerManifestRow& row, const std::string& name) {
    const auto found = row.optional_files.find(name);
    if (found == row.optional_files.end()) {
        throw std::runtime_error("conformer " + row.conformer_id
                                 + " requires manifest column " + name);
    }
    return found->second;
}

bool same_cell(const Matrix3d& left, const Matrix3d& right) {
    for (int row = 0; row < 3; ++row) for (int column = 0; column < 3; ++column) {
        const double scale = std::max({1.0, std::abs(left[row][column]), std::abs(right[row][column])});
        if (std::abs(left[row][column] - right[row][column]) > 1.0e-10 * scale) return false;
    }
    return true;
}

bool compatible_network(const ConformerDiffusionResult& reference,
                        const ConformerDiffusionResult& candidate) {
    if (!same_cell(reference.cell_angstrom, candidate.cell_angstrom)
        || reference.states.size() != candidate.states.size()
        || reference.edges.size() != candidate.edges.size()) return false;
    for (std::size_t index = 0; index < reference.states.size(); ++index) {
        if (reference.states[index].id != candidate.states[index].id) return false;
    }
    for (std::size_t index = 0; index < reference.edges.size(); ++index) {
        const auto& left = reference.edges[index];
        const auto& right = candidate.edges[index];
        if (left.id != right.id || left.from != right.from || left.to != right.to
            || left.crossing.a != right.crossing.a || left.crossing.b != right.crossing.b
            || left.crossing.c != right.crossing.c) return false;
    }
    return true;
}

std::string output_path(const std::string& prefix, const std::string& suffix) {
    return prefix.empty() ? suffix : prefix + "_" + suffix;
}

void make_stationary(std::vector<NetworkState>& states,
                     const std::vector<NetworkEdge>& edges) {
    std::vector<double> probability(states.size());
    double sum = 0.0;
    for (std::size_t state = 0; state < states.size(); ++state) {
        probability[state] = states[state].equilibrium_probability;
        sum += probability[state];
    }
    for (double& value : probability) value /= sum;
    std::vector<double> leaving(states.size(), 0.0);
    for (const auto& edge : edges) {
        if (edge.from != edge.to) leaving[edge.from] += edge.rate_per_s;
    }
    const double maximum_leaving = *std::max_element(leaving.begin(), leaving.end());
    const double uniformization_rate = maximum_leaving * 1.01;
    if (uniformization_rate > 0.0) {
        std::vector<double> next(states.size());
        bool converged = false;
        for (int iteration = 0; iteration < 1000000; ++iteration) {
            next = probability;
            for (const auto& edge : edges) {
                if (edge.from == edge.to || edge.rate_per_s == 0.0) continue;
                const double flux = probability[edge.from] * edge.rate_per_s
                                  / uniformization_rate;
                next[edge.from] -= flux;
                next[edge.to] += flux;
            }
            double residual = 0.0;
            for (std::size_t state = 0; state < states.size(); ++state) {
                residual += std::abs(next[state] - probability[state]);
            }
            probability.swap(next);
            if (residual < 1.0e-14) {
                converged = true;
                break;
            }
        }
        if (!converged) {
            throw std::runtime_error("fast-switching stationary iteration did not converge");
        }
    }
    for (std::size_t state = 0; state < states.size(); ++state) {
        states[state].equilibrium_probability = probability[state];
    }
}

}  // namespace

EnsembleDiffusionResult analyze_ensemble_networks(const EnsembleManifest& manifest,
                                                  const std::string& probe) {
    if (probe != "Kr" && probe != "Xe") throw std::invalid_argument("ensemble probe must be Kr or Xe");
    EnsembleDiffusionResult result;
    result.probe = probe;
    result.warnings = manifest.warnings;
    result.zero_weight_conformer_ids = manifest.zero_weight_conformer_ids;
    std::vector<ConformerManifestRow> ordered = manifest.rows;
    std::stable_sort(ordered.begin(), ordered.end(), [](const auto& left, const auto& right) {
        if (left.temperature_K != right.temperature_K) return left.temperature_K < right.temperature_K;
        return left.conformer_id < right.conformer_id;
    });
    for (const auto& row : ordered) {
        ParsedMarkovNetwork network = read_markov_network_csv(
            required_file(row, "network_states_file"), required_file(row, "network_edges_file"));
        const Matrix3d cell = read_cell_matrix(required_file(row, "cell_file"));
        DiffusionTensorResult diffusion = solve_periodic_markov_diffusion(
            network.states, network.edges, cell);
        if (!diffusion.converged) {
            throw std::runtime_error("independent diffusion did not converge for conformer "
                                     + row.conformer_id);
        }
        result.conformers.push_back({row, std::move(diffusion), std::move(network.states),
                                     std::move(network.edges), cell});
    }

    std::map<double, std::vector<std::size_t>> by_temperature;
    for (std::size_t index = 0; index < result.conformers.size(); ++index) {
        by_temperature[result.conformers[index].manifest.temperature_K].push_back(index);
    }
    for (const auto& [temperature, indices] : by_temperature) {
        TemperatureEnsembleResult aggregate;
        aggregate.temperature_K = temperature;
        for (const std::size_t index : indices) {
            const auto& conformer = result.conformers[index];
            aggregate.weight_sum += conformer.manifest.effective_weight;
            for (int row = 0; row < 3; ++row) for (int column = 0; column < 3; ++column) {
                aggregate.slow_weighted_tensor_m2_per_s[row][column]
                    += conformer.manifest.effective_weight
                     * conformer.diffusion.tensor_m2_per_s[row][column];
            }
        }
        if (std::abs(aggregate.weight_sum - 1.0) > 1.0e-10) {
            aggregate.warnings.push_back("slow_weighted_summary_requires_unit_weight_sum");
            aggregate.warnings.push_back("fast_switching_requires_unit_weight_sum");
            result.temperatures.push_back(std::move(aggregate));
            continue;
        }
        aggregate.slow_weighted_summary_computed = true;
        const auto& reference = result.conformers[indices.front()];
        bool compatible = true;
        for (const std::size_t index : indices) {
            compatible = compatible && compatible_network(reference, result.conformers[index]);
        }
        if (!compatible) {
            aggregate.warnings.push_back("fast_switching_requires_explicit_state_edge_and_cell_mapping");
            result.temperatures.push_back(std::move(aggregate));
            continue;
        }
        std::vector<NetworkState> states = reference.states;
        std::vector<NetworkEdge> edges = reference.edges;
        for (auto& state : states) state.equilibrium_probability = 0.0;
        for (auto& edge : edges) edge.rate_per_s = 0.0;
        for (const std::size_t index : indices) {
            const auto& conformer = result.conformers[index];
            const double weight = conformer.manifest.effective_weight;
            for (std::size_t state = 0; state < states.size(); ++state) {
                states[state].equilibrium_probability += weight
                    * conformer.states[state].equilibrium_probability;
            }
            for (std::size_t edge = 0; edge < edges.size(); ++edge) {
                edges[edge].rate_per_s += weight * conformer.edges[edge].rate_per_s;
            }
        }
        make_stationary(states, edges);
        aggregate.fast_switching = solve_periodic_markov_diffusion(
            states, edges, reference.cell_angstrom);
        aggregate.fast_switching_computed = aggregate.fast_switching.converged;
        if (!aggregate.fast_switching_computed) {
            aggregate.warnings.push_back("weighted_fast_switching_network_failed_validation");
        }
        result.temperatures.push_back(std::move(aggregate));
    }
    return result;
}

void write_ensemble_diffusion_outputs(const std::string& output_prefix,
                                      const EnsembleDiffusionResult& result) {
    std::ofstream csv(output_path(output_prefix, "conformer_diffusion.csv"));
    if (!csv) throw std::runtime_error("cannot write conformer diffusion CSV");
    csv << "conformer_id,probe,temperature_K,original_weight,effective_weight,"
           "D_xx,D_xy,D_xz,D_yy,D_yz,D_zz,effective_dimension,method,units\n";
    csv << std::scientific << std::setprecision(17);
    for (const auto& conformer : result.conformers) {
        const auto& d = conformer.diffusion.tensor_m2_per_s;
        csv << conformer.manifest.conformer_id << ',' << result.probe << ','
            << conformer.manifest.temperature_K << ',' << conformer.manifest.original_weight << ','
            << conformer.manifest.effective_weight << ',' << d[0][0] << ',' << d[0][1] << ','
            << d[0][2] << ',' << d[1][1] << ',' << d[1][2] << ',' << d[2][2] << ','
            << conformer.diffusion.effective_dimension
            << ",periodic_ctmc_cell_problem,m^2/s\n";
    }

    std::ofstream provenance(output_path(output_prefix, "conformer_provenance.csv"));
    if (!provenance) throw std::runtime_error("cannot write conformer provenance CSV");
    provenance << "conformer_id,structure_sha256,grid_sha256,network_states_sha256,"
                  "network_edges_sha256,cell_sha256,force_field_id,mixing_rule,"
                  "charge_version,electrostatics_method\n";
    for (const auto& conformer : result.conformers) {
        provenance << conformer.manifest.conformer_id << ','
                   << sha256_file(conformer.manifest.structure_file) << ','
                   << sha256_file(conformer.manifest.grid_file) << ','
                   << sha256_file(conformer.manifest.optional_files.at("network_states_file")) << ','
                   << sha256_file(conformer.manifest.optional_files.at("network_edges_file")) << ','
                   << sha256_file(conformer.manifest.optional_files.at("cell_file")) << ','
                   << "UFF+Greathouse/uff-greathouse-v1,Lorentz-Berthelot,"
                      "not_applicable-neutral-noble-gas-probe,"
                      "not_included-lennard-jones-grid-only\n";
    }

    std::ofstream json(output_path(output_prefix, "ensemble_diffusion.json"));
    if (!json) throw std::runtime_error("cannot write ensemble diffusion JSON");
    json << std::scientific << std::setprecision(17)
         << "{\n  \"schema_version\": 1,\n  \"physical_quantity\": \"D_self_infinite\",\n"
         << "  \"probe\": \"" << result.probe << "\",\n"
         << "  \"slow_switching_semantics\": \"distribution_with_weighted_summary\",\n"
         << "  \"fast_switching_semantics\": \"conformer_weighted_edge_rates\",\n"
         << "  \"temperatures\": [\n";
    for (std::size_t index = 0; index < result.temperatures.size(); ++index) {
        const auto& item = result.temperatures[index];
        auto write_tensor = [&](const auto& tensor) {
            json << "[[" << tensor[0][0] << ',' << tensor[0][1] << ',' << tensor[0][2]
                 << "],[" << tensor[1][0] << ',' << tensor[1][1] << ',' << tensor[1][2]
                 << "],[" << tensor[2][0] << ',' << tensor[2][1] << ',' << tensor[2][2] << "]]";
        };
        json << "    {\"temperature_K\": " << item.temperature_K
             << ", \"weight_sum\": " << item.weight_sum
             << ", \"slow_weighted_summary_status\": \""
             << (item.slow_weighted_summary_computed ? "computed" : "not_computed") << "\"";
        if (item.slow_weighted_summary_computed) {
            json << ", \"slow_weighted_tensor\": ";
            write_tensor(item.slow_weighted_tensor_m2_per_s);
        }
        json << ", \"fast_switching_status\": \""
             << (item.fast_switching_computed ? "computed" : "not_computed") << "\"";
        if (item.fast_switching_computed) {
            json << ", \"fast_switching_tensor\": ";
            write_tensor(item.fast_switching.tensor_m2_per_s);
        }
        json << ", \"warnings\": [";
        for (std::size_t warning = 0; warning < item.warnings.size(); ++warning) {
            json << (warning ? "," : "") << '"' << item.warnings[warning] << '"';
        }
        json << "]}" << (index + 1 == result.temperatures.size() ? "\n" : ",\n");
    }
    json << "  ],\n  \"zero_weight_conformers_filtered\": [";
    for (std::size_t item = 0; item < result.zero_weight_conformer_ids.size(); ++item) {
        json << (item ? "," : "") << '"' << result.zero_weight_conformer_ids[item] << '"';
    }
    json << "],\n  \"warnings\": [";
    for (std::size_t warning = 0; warning < result.warnings.size(); ++warning) {
        json << (warning ? "," : "") << '"' << result.warnings[warning] << '"';
    }
    json << "]\n}\n";
}
