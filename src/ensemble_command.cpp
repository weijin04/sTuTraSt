#include "ensemble_command.h"

#include "ensemble_analysis.h"
#include "ensemble_manifest.h"
#include "ensemble_topology.h"
#include "conformer_network.h"
#include "path_command.h"
#include "path_io.h"

#include <limits>
#include <filesystem>
#include <map>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct Options {
    std::string manifest;
    std::string probe;
    std::string output_prefix = "ensemble";
    std::string switching_rates;
    std::string basin_mapping;
    int k_paths = 1;
    int threads = 1;
    bool all_processes = false;
    bool normalize_weights = false;
    bool topology_cluster = false;
};

int positive_integer(const std::string& text, const std::string& option) {
    if (text.empty() || text.front() == '-') {
        throw std::invalid_argument(option + " requires a positive integer");
    }
    std::size_t consumed = 0;
    const long value = std::stol(text, &consumed);
    if (consumed != text.size() || value <= 0 || value > std::numeric_limits<int>::max()) {
        throw std::invalid_argument(option + " requires a positive integer");
    }
    return static_cast<int>(value);
}

Options parse_options(int argc, char** argv) {
    Options options;
    for (int index = 2; index < argc; ++index) {
        const std::string option = argv[index];
        auto value = [&]() -> std::string {
            if (++index >= argc) throw std::invalid_argument(option + " requires a value");
            return argv[index];
        };
        if (option == "--manifest") options.manifest = value();
        else if (option == "--probe") options.probe = value();
        else if (option == "--output-prefix") options.output_prefix = value();
        else if (option == "--switching-rates") options.switching_rates = value();
        else if (option == "--basin-mapping") options.basin_mapping = value();
        else if (option == "--k-paths") options.k_paths = positive_integer(value(), option);
        else if (option == "--threads") options.threads = positive_integer(value(), option);
        else if (option == "--all-processes") options.all_processes = true;
        else if (option == "--normalize-weights") options.normalize_weights = true;
        else if (option == "--topology-cluster") options.topology_cluster = true;
        else throw std::invalid_argument("unknown ensemble option: " + option);
    }
    if (options.manifest.empty() || (options.probe != "Kr" && options.probe != "Xe")) {
        throw std::invalid_argument("ensemble requires --manifest and --probe <Kr|Xe>");
    }
    if (options.k_paths > 64) {
        throw std::invalid_argument("ensemble --k-paths must be between 1 and 64");
    }
#ifndef _OPENMP
    if (options.threads > 1) {
        throw std::invalid_argument(
            "ensemble --threads above 1 requires an OpenMP-enabled build");
    }
#endif
    if (options.topology_cluster && !options.all_processes) {
        throw std::invalid_argument("--topology-cluster requires --all-processes");
    }
    if (options.switching_rates.empty() != options.basin_mapping.empty()) {
        throw std::invalid_argument("--switching-rates and --basin-mapping must be supplied together");
    }
    return options;
}

const std::string& required_path_file(const ConformerManifestRow& row, const std::string& name) {
    const auto found = row.optional_files.find(name);
    if (found == row.optional_files.end()) {
        throw std::invalid_argument("--all-processes requires " + name
                                    + " for conformer " + row.conformer_id);
    }
    return found->second;
}

int run_conformer_paths(const ConformerManifestRow& row,
                        const Options& options,
                        std::size_t task_index,
                        std::ostream& out,
                        std::ostream& err) {
    std::vector<std::string> arguments = {
        "tutrast", "path", "--grid", row.grid_file,
        "--basis", required_path_file(row, "basis_file"),
        "--ts", required_path_file(row, "ts_file"),
        "--processes", required_path_file(row, "processes_file"),
        "--basin-labels", required_path_file(row, "basin_labels_file"),
        "--all-processes", "--k-paths", std::to_string(options.k_paths),
        "--framework", row.structure_file, "--probe", options.probe,
        "--output-prefix", options.output_prefix + "_task_" + std::to_string(task_index)
            + "_" + row.conformer_id,
    };
    std::vector<char*> argv;
    argv.reserve(arguments.size());
    for (std::string& argument : arguments) argv.push_back(argument.data());
    return run_path_command(static_cast<int>(argv.size()), argv.data(), out, err);
}

}  // namespace

int run_ensemble_command(int argc, char** argv, std::ostream& out, std::ostream& err) {
    try {
        const Options options = parse_options(argc, argv);
        const EnsembleManifest manifest = read_ensemble_manifest(
            options.manifest, options.normalize_weights);
        for (const auto& row : manifest.rows) {
            for (const std::string field : {"network_states_file", "network_edges_file", "cell_file"}) {
                if (row.optional_files.count(field) == 0) {
                    throw std::invalid_argument("ensemble requires " + field
                                                + " for conformer " + row.conformer_id);
                }
            }
            if (options.all_processes) {
                for (const std::string field : {
                         "basis_file", "ts_file", "processes_file", "basin_labels_file"}) {
                    (void)required_path_file(row, field);
                }
            }
        }
        const EnsembleDiffusionResult result = analyze_ensemble_networks(manifest, options.probe);
        const std::vector<JointConformerDiffusionResult> joint = options.switching_rates.empty()
            ? std::vector<JointConformerDiffusionResult>{}
            : solve_joint_conformer_networks(
                result, options.switching_rates, options.basin_mapping);
        const std::filesystem::path output_parent =
            std::filesystem::path(options.output_prefix).parent_path();
        if (!output_parent.empty()) std::filesystem::create_directories(output_parent);
        if (options.all_processes) {
            struct TaskResult {
                int status = 2;
                std::string output;
                std::string error;
            };
            std::vector<TaskResult> tasks(result.conformers.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(options.threads)
#endif
            for (long long task = 0;
                 task < static_cast<long long>(result.conformers.size()); ++task) {
                std::ostringstream task_out;
                std::ostringstream task_err;
                const std::size_t index = static_cast<std::size_t>(task);
                tasks[index].status = run_conformer_paths(
                    result.conformers[index].manifest, options, index,
                    task_out, task_err);
                tasks[index].output = task_out.str();
                tasks[index].error = task_err.str();
            }
            std::vector<std::string> failed;
            for (std::size_t index = 0; index < tasks.size(); ++index) {
                out << tasks[index].output;
                err << tasks[index].error;
                if (tasks[index].status != 0) {
                    failed.push_back(result.conformers[index].manifest.conformer_id);
                }
            }
            if (!failed.empty()) {
                std::ostringstream message;
                message << "path analysis failed for conformers";
                for (const std::string& id : failed) message << ' ' << id;
                throw std::runtime_error(message.str());
            }
        }
        if (options.topology_cluster) {
            std::vector<EnsemblePathTopology> paths;
            std::map<double, std::size_t> conformer_counts;
            std::map<double, double> weight_sums;
            for (std::size_t index = 0; index < result.conformers.size(); ++index) {
                const auto& conformer = result.conformers[index];
                ++conformer_counts[conformer.manifest.temperature_K];
                weight_sums[conformer.manifest.temperature_K]
                    += conformer.manifest.effective_weight;
                const std::vector<LegacyPathProcess> processes = read_legacy_processes(
                    conformer.manifest.optional_files.at("processes_file"));
                const std::string prefix = options.output_prefix + "_task_"
                    + std::to_string(index) + "_" + conformer.manifest.conformer_id;
                for (const auto& process : processes) {
                    paths.push_back(read_ensemble_path_topology(
                        prefix + "_process_" + std::to_string(process.row_id) + "_path.csv",
                        conformer.manifest.conformer_id, options.probe,
                        conformer.manifest.temperature_K,
                        conformer.manifest.effective_weight, process));
                    for (int rank = 2; rank <= options.k_paths; ++rank) {
                        const std::string candidate_file = prefix + "_process_"
                            + std::to_string(process.row_id) + "_candidate_"
                            + std::to_string(rank) + "_path.csv";
                        if (!std::filesystem::exists(candidate_file)) break;
                        paths.push_back(read_ensemble_path_topology(
                            candidate_file, conformer.manifest.conformer_id,
                            options.probe, conformer.manifest.temperature_K,
                            conformer.manifest.effective_weight, process, rank));
                    }
                }
            }
            const EnsembleTopologyResult topology = cluster_ensemble_path_topologies(
                std::move(paths), conformer_counts, weight_sums);
            write_ensemble_topology_outputs(options.output_prefix, topology);
            out << "Topology clusters=" << topology.clusters.size()
                << ", paths=" << topology.paths.size() << "\n";
        }
        write_ensemble_diffusion_outputs(options.output_prefix, result);
        if (!joint.empty()) write_joint_conformer_outputs(options.output_prefix, joint);
        out << "Ensemble analyzed independently: conformers=" << result.conformers.size()
            << ", temperatures=" << result.temperatures.size()
            << ", probe=" << result.probe << "\n";
        if (options.all_processes) {
            out << "Conformer path task threads=" << options.threads << "\n";
        }
        for (const std::string& warning : manifest.warnings) out << "Warning: " << warning << "\n";
        return 0;
    } catch (const std::exception& error) {
        err << "Error: " << error.what() << "\n";
        return 2;
    }
}
