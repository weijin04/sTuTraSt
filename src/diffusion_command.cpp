#include "diffusion_command.h"

#include "markov_diffusion.h"
#include "network_io.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <ostream>
#include <stdexcept>
#include <string>

namespace {

struct Options {
    std::string states;
    std::string edges;
    std::string cell;
    std::string output_prefix = "diffusion";
    std::string kappa_file;
    double temperature_K = 298.0;
    double detailed_balance_tolerance = 1.0e-8;
    double global_kappa = 1.0;
    bool global_kappa_set = false;
};

double parse_number(const std::string& value, const std::string& option) {
    std::size_t consumed = 0;
    const double parsed = std::stod(value, &consumed);
    if (consumed != value.size() || !std::isfinite(parsed)) {
        throw std::invalid_argument(option + " requires a finite number");
    }
    return parsed;
}

Options parse_options(int argc, char** argv) {
    Options options;
    for (int index = 2; index < argc; ++index) {
        const std::string option = argv[index];
        auto value = [&]() -> std::string {
            if (++index >= argc) {
                throw std::invalid_argument(option + " requires a value");
            }
            return argv[index];
        };
        if (option == "--states") options.states = value();
        else if (option == "--edges") options.edges = value();
        else if (option == "--cell") options.cell = value();
        else if (option == "--output-prefix") options.output_prefix = value();
        else if (option == "--temperature") options.temperature_K = parse_number(value(), option);
        else if (option == "--detailed-balance-tol") {
            options.detailed_balance_tolerance = parse_number(value(), option);
        } else if (option == "--kappa-global") {
            options.global_kappa = parse_number(value(), option);
            options.global_kappa_set = true;
        } else if (option == "--kappa-file") options.kappa_file = value();
        else if (option == "--validate-with-kmc") {
            throw std::invalid_argument("--validate-with-kmc is not available until the matched KMC gate is complete");
        } else {
            throw std::invalid_argument("unknown diffusion option: " + option);
        }
    }
    if (options.states.empty() || options.edges.empty() || options.cell.empty()) {
        throw std::invalid_argument("diffusion requires --states, --edges and --cell");
    }
    if (options.temperature_K <= 0.0 || options.detailed_balance_tolerance < 0.0
        || options.global_kappa < 0.0) {
        throw std::invalid_argument("temperature must be positive and tolerances/kappa nonnegative");
    }
    return options;
}

}  // namespace

int run_diffusion_command(int argc, char** argv, std::ostream& out, std::ostream& err) {
    try {
        const Options options = parse_options(argc, argv);
        ParsedMarkovNetwork network = read_markov_network_csv(options.states, options.edges);
        const Matrix3d cell = read_cell_matrix(options.cell);
        const std::map<std::string, double> overrides = options.kappa_file.empty()
            ? std::map<std::string, double>{}
            : read_kappa_overrides(options.kappa_file);
        for (std::size_t index = 0; index < network.edges.size(); ++index) {
            auto& edge = network.edges[index];
            double kappa = options.global_kappa_set
                ? options.global_kappa : edge.transmission_coefficient;
            const auto override = overrides.find(edge.id);
            if (override != overrides.end()) {
                kappa = override->second;
            }
            if (!std::isfinite(kappa) || kappa < 0.0) {
                throw std::invalid_argument("invalid kappa for edge " + edge.id);
            }
            edge.transmission_coefficient = kappa;
            edge.rate_per_s = network.input_rates_per_s[index] * kappa;
        }
        for (const auto& [edge_id, unused] : overrides) {
            (void)unused;
            const bool present = std::any_of(
                network.edges.begin(), network.edges.end(),
                [&](const NetworkEdge& edge) { return edge.id == edge_id; });
            if (!present) {
                throw std::invalid_argument("kappa override references unknown edge " + edge_id);
            }
        }
        MarkovDiffusionOptions solver_options;
        solver_options.detailed_balance_tolerance = options.detailed_balance_tolerance;
        const DiffusionTensorResult result = solve_periodic_markov_diffusion(
            network.states, network.edges, cell, solver_options);
        write_diffusion_outputs(options.output_prefix, network, result, options.temperature_K);
        out << "D_self_infinite tensor written with prefix '" << options.output_prefix
            << "'; converged=" << (result.converged ? "true" : "false")
            << ", effective_dimension=" << result.effective_dimension << "\n";
        return result.converged ? 0 : 3;
    } catch (const std::exception& error) {
        err << "Error: " << error.what() << "\n";
        return 2;
    }
}
