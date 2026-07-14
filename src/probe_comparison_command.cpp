#include "probe_comparison_command.h"

#include "ensemble_topology.h"
#include "path_io.h"
#include "sha256.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct Options {
    std::string kr_path;
    std::string kr_processes;
    std::string xe_path;
    std::string xe_processes;
    std::string output_prefix = "probe_comparison";
    int process_row = 0;
    double temperature_K = 0.0;
};

int integer(const std::string& value, const std::string& option) {
    std::size_t consumed = 0;
    const long parsed = std::stol(value, &consumed);
    if (consumed != value.size() || parsed <= 0
        || parsed > std::numeric_limits<int>::max()) {
        throw std::invalid_argument(option + " requires a positive integer");
    }
    return static_cast<int>(parsed);
}

double positive_number(const std::string& value, const std::string& option) {
    std::size_t consumed = 0;
    const double parsed = std::stod(value, &consumed);
    if (consumed != value.size() || !std::isfinite(parsed) || parsed <= 0.0) {
        throw std::invalid_argument(option + " requires a positive finite number");
    }
    return parsed;
}

Options parse_options(int argc, char** argv) {
    Options options;
    for (int index = 2; index < argc; ++index) {
        const std::string option = argv[index];
        auto value = [&]() -> std::string {
            if (++index >= argc) throw std::invalid_argument(option + " requires a value");
            return argv[index];
        };
        if (option == "--kr-path") options.kr_path = value();
        else if (option == "--kr-processes") options.kr_processes = value();
        else if (option == "--xe-path") options.xe_path = value();
        else if (option == "--xe-processes") options.xe_processes = value();
        else if (option == "--process-row") options.process_row = integer(value(), option);
        else if (option == "--temperature") {
            options.temperature_K = positive_number(value(), option);
        } else if (option == "--output-prefix") options.output_prefix = value();
        else throw std::invalid_argument("unknown compare-probes option: " + option);
    }
    if (options.kr_path.empty() || options.kr_processes.empty()
        || options.xe_path.empty() || options.xe_processes.empty()
        || options.process_row == 0 || options.temperature_K == 0.0) {
        throw std::invalid_argument(
            "compare-probes requires Kr/Xe paths, process files, --process-row, and --temperature");
    }
    return options;
}

LegacyPathProcess find_process(const std::string& path, int row) {
    for (const auto& process : read_legacy_processes(path)) {
        if (process.row_id == row) return process;
    }
    throw std::invalid_argument("process row " + std::to_string(row)
                                + " is absent from " + path);
}

void write_json_string(std::ostream& output, const std::string& value) {
    output << '"';
    for (char character : value) {
        if (character == '"' || character == '\\') output << '\\';
        output << character;
    }
    output << '"';
}

std::string output_path(const std::string& prefix, const std::string& suffix) {
    return prefix.empty() ? suffix : prefix + "_" + suffix;
}

}  // namespace

int run_probe_comparison_command(int argc, char** argv,
                                 std::ostream& out, std::ostream& err) {
    try {
        const Options options = parse_options(argc, argv);
        const LegacyPathProcess kr_process
            = find_process(options.kr_processes, options.process_row);
        const LegacyPathProcess xe_process
            = find_process(options.xe_processes, options.process_row);
        const EnsemblePathTopology kr = read_ensemble_path_topology(
            options.kr_path, "paired", "Kr", options.temperature_K, 1.0,
            kr_process);
        const EnsemblePathTopology xe = read_ensemble_path_topology(
            options.xe_path, "paired", "Xe", options.temperature_K, 1.0,
            xe_process);
        const PathTopologySimilarity topology = compare_path_topologies(kr, xe);

        const std::filesystem::path parent
            = std::filesystem::path(options.output_prefix).parent_path();
        if (!parent.empty()) std::filesystem::create_directories(parent);
        const std::string json_path = output_path(
            options.output_prefix, "probe_comparison.json");
        std::ofstream json(json_path);
        if (!json) throw std::runtime_error("cannot write " + json_path);
        json << std::scientific << std::setprecision(17)
             << "{\n  \"schema_version\": 1,\n"
             << "  \"comparison_scope\": \"single_process_single_resolution\",\n"
             << "  \"temperature_K\": " << options.temperature_K << ",\n"
             << "  \"process_row\": " << options.process_row << ",\n"
             << "  \"force_field_id\": \"UFF+Greathouse/uff-greathouse-v1\",\n"
             << "  \"mixing_rule\": \"Lorentz-Berthelot\",\n"
             << "  \"inputs\": [";
        const std::vector<std::pair<std::string, std::string>> inputs = {
            {"kr_path", options.kr_path}, {"kr_processes", options.kr_processes},
            {"xe_path", options.xe_path}, {"xe_processes", options.xe_processes}};
        for (std::size_t index = 0; index < inputs.size(); ++index) {
            if (index != 0) json << ',';
            json << "{\"role\":";
            write_json_string(json, inputs[index].first);
            json << ",\"path\":";
            write_json_string(json, inputs[index].second);
            json << ",\"sha256\":\"" << sha256_file(inputs[index].second) << "\"}";
        }
        json << "],\n  \"Kr\": {\"barrier_kjmol\":" << kr.barrier_kjmol
             << ",\"barrier_s\":" << kr.barrier_s
             << ",\"length_angstrom\":" << kr.length_angstrom << "},\n"
             << "  \"Xe\": {\"barrier_kjmol\":" << xe.barrier_kjmol
             << ",\"barrier_s\":" << xe.barrier_s
             << ",\"length_angstrom\":" << xe.length_angstrom << "},\n"
             << "  \"barrier_difference_Kr_minus_Xe_kjmol\": "
             << kr.barrier_kjmol - xe.barrier_kjmol << ",\n"
             << "  \"same_path_topology\": "
             << (topology.same_topology ? "true" : "false") << ",\n"
             << "  \"compatible_connection\": "
             << (topology.compatible_connection ? "true" : "false") << ",\n"
             << "  \"hausdorff_angstrom\": " << topology.hausdorff_angstrom << ",\n"
             << "  \"overlap_fraction\": " << topology.overlap_fraction << ",\n"
             << "  \"ts_distance_angstrom\": " << topology.ts_distance_angstrom << ",\n"
             << "  \"relative_length_difference\": "
             << topology.relative_length_difference << ",\n"
             << "  \"barrier_position_difference\": "
             << topology.barrier_position_difference << ",\n"
             << "  \"shape_threshold_angstrom\": "
             << topology.shape_threshold_angstrom << ",\n"
             << "  \"grid_sensitivity\": \"not_computed_requires_multiple_resolutions\",\n"
             << "  \"interpretation\": \"workflow_comparison_not_selectivity_or_flux\"\n}\n";
        out << "Kr/Xe path comparison: same_topology="
            << (topology.same_topology ? "yes" : "no")
            << ", barrier_difference_Kr_minus_Xe_kjmol="
            << kr.barrier_kjmol - xe.barrier_kjmol
            << ", report='" << json_path << "'\n";
        return 0;
    } catch (const std::exception& error) {
        err << "Error: " << error.what() << '\n';
        return 2;
    }
}
