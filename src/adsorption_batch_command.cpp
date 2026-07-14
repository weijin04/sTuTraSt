#include "adsorption_batch_command.h"

#include "adsorption_command.h"
#include "sha256.h"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <optional>
#include <ostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifndef TUTRAST_GIT_COMMIT
#define TUTRAST_GIT_COMMIT "unknown"
#endif

namespace {

struct BatchOptions {
    std::string manifest;
    std::string output_prefix = "adsorption_batch";
};

struct BatchJob {
    std::string job_id;
    AdsorptionJobOptions options;
};

struct BatchOutcome {
    std::string job_id;
    std::string status;
    std::string message;
    std::string output_prefix;
    double wall_seconds = 0.0;
    std::optional<AdsorptionAnalysisResult> result;
};

std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ',')) fields.push_back(field);
    if (!line.empty() && line.back() == ',') fields.emplace_back();
    return fields;
}

double number(const std::string& text, const std::string& field, int line) {
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value) || value < 0.0) {
        throw std::runtime_error("adsorption manifest line " + std::to_string(line)
                                 + " has invalid " + field);
    }
    return value;
}

std::optional<double> optional_number(const std::string& text,
                                      const std::string& field,
                                      int line) {
    if (text.empty() || text == "not_computed" || text == "not_applicable") {
        return std::nullopt;
    }
    return number(text, field, line);
}

BatchOptions parse_options(int argc, char** argv) {
    BatchOptions options;
    for (int index = 2; index < argc; ++index) {
        const std::string option = argv[index];
        if (++index >= argc) throw std::invalid_argument(option + " requires a value");
        const std::string value = argv[index];
        if (option == "--manifest") options.manifest = value;
        else if (option == "--output-prefix") options.output_prefix = value;
        else throw std::invalid_argument("unknown adsorption-batch option: " + option);
    }
    if (options.manifest.empty() || options.output_prefix.empty()) {
        throw std::invalid_argument(
            "adsorption-batch requires --manifest and nonempty --output-prefix");
    }
    return options;
}

std::vector<BatchJob> read_manifest(const BatchOptions& batch) {
    std::ifstream input(batch.manifest);
    if (!input) throw std::runtime_error("cannot open adsorption manifest: " + batch.manifest);
    std::string line;
    if (!std::getline(input, line)) throw std::runtime_error("adsorption manifest is empty");
    const std::vector<std::string> names = split_csv(line);
    std::map<std::string, std::size_t> columns;
    for (std::size_t index = 0; index < names.size(); ++index) {
        if (!columns.emplace(names[index], index).second) {
            throw std::runtime_error("duplicate adsorption manifest column: " + names[index]);
        }
    }
    const std::vector<std::string> required = {
        "job_id", "isotherm", "structure_id", "gas_model_id", "temperature_K",
        "source_program", "source_version", "source_kind", "charge_version", "electrostatics_method",
        "loading_basis", "loading_model", "D_self_infinite_m2_per_s", "D_self_infinite_standard_error",
        "D_collective_m2_per_s", "D_collective_standard_error",
        "barrier_coefficient_kJ_per_mol"};
    for (const std::string& name : required) {
        if (columns.count(name) == 0) {
            throw std::runtime_error("adsorption manifest missing column: " + name);
        }
    }
    const std::filesystem::path manifest_dir
        = std::filesystem::absolute(batch.manifest).parent_path();
    std::set<std::string> job_ids;
    std::vector<BatchJob> jobs;
    int line_number = 1;
    while (std::getline(input, line)) {
        ++line_number;
        if (line.empty()) continue;
        const std::vector<std::string> fields = split_csv(line);
        if (fields.size() != names.size()) {
            throw std::runtime_error("adsorption manifest field-count mismatch at line "
                                     + std::to_string(line_number));
        }
        auto field = [&](const std::string& name) -> const std::string& {
            return fields[columns.at(name)];
        };
        BatchJob job;
        job.job_id = field("job_id");
        if (job.job_id.empty() || job.job_id == "." || job.job_id == ".."
            || job.job_id.find('/') != std::string::npos
            || job.job_id.find('\\') != std::string::npos) {
            throw std::runtime_error("invalid adsorption job_id at line "
                                     + std::to_string(line_number));
        }
        if (!job_ids.insert(job.job_id).second) {
            throw std::runtime_error("duplicate adsorption job_id: " + job.job_id);
        }
        std::filesystem::path isotherm = field("isotherm");
        if (isotherm.is_relative()) isotherm = manifest_dir / isotherm;
        job.options.isotherm = isotherm.lexically_normal().string();
        job.options.structure_id = field("structure_id");
        job.options.gas = field("gas_model_id");
        job.options.temperature_K = number(field("temperature_K"), "temperature_K", line_number);
        job.options.source_program = field("source_program");
        job.options.source_version = field("source_version");
        job.options.source_kind = field("source_kind");
        job.options.charge_version = field("charge_version");
        job.options.electrostatics_method = field("electrostatics_method");
        job.options.loading_basis = parse_adsorption_loading_basis(field("loading_basis"));
        job.options.correction.model = parse_loading_correction_model(field("loading_model"));
        job.options.correction.D_self_infinite_m2_per_s = optional_number(
            field("D_self_infinite_m2_per_s"), "D_self_infinite_m2_per_s", line_number);
        job.options.correction.D_self_infinite_standard_error = optional_number(
            field("D_self_infinite_standard_error"),
            "D_self_infinite_standard_error", line_number);
        job.options.correction.D_collective_m2_per_s = optional_number(
            field("D_collective_m2_per_s"), "D_collective_m2_per_s", line_number);
        job.options.correction.D_collective_standard_error = optional_number(
            field("D_collective_standard_error"), "D_collective_standard_error", line_number);
        job.options.correction.barrier_coefficient_kJ_per_mol = number(
            field("barrier_coefficient_kJ_per_mol"),
            "barrier_coefficient_kJ_per_mol", line_number);
        job.options.output_prefix = batch.output_prefix + "/" + job.job_id;
        jobs.push_back(std::move(job));
    }
    if (jobs.empty()) throw std::runtime_error("adsorption manifest has no jobs");
    return jobs;
}

void json_string(std::ostream& output, const std::string& value) {
    output << '"';
    for (char character : value) {
        if (character == '"' || character == '\\') output << '\\';
        if (character == '\n') output << "\\n";
        else output << character;
    }
    output << '"';
}

void csv_optional(std::ostream& output, const std::optional<double>& value) {
    if (value.has_value()) output << *value;
    else output << "not_computed";
}

void write_summary(const BatchOptions& batch,
                   const std::vector<BatchOutcome>& outcomes) {
    const std::filesystem::path parent
        = std::filesystem::path(batch.output_prefix).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    std::ofstream json(batch.output_prefix + "_batch_summary.json");
    std::ofstream csv(batch.output_prefix + "_batch_summary.csv");
    std::ofstream scan(batch.output_prefix + "_combined_scan.csv");
    if (!json || !csv || !scan) throw std::runtime_error("cannot write adsorption batch summary");
    json << std::setprecision(17);
    csv << std::setprecision(17);
    scan << std::setprecision(17);
    std::size_t completed = 0;
    for (const auto& outcome : outcomes) completed += outcome.status == "computed";
    json << "{\n  \"schema_version\":1,\n  \"result_type\":\"single_component_adsorption_batch\",\n"
         << "  \"manifest\":{\"path\":";
    json_string(json, batch.manifest);
    json << ",\"sha256\":";
    json_string(json, sha256_file(batch.manifest));
    json << "},\n  \"git_commit\":";
    json_string(json, TUTRAST_GIT_COMMIT);
    json << ",\n  \"job_count\":" << outcomes.size()
         << ",\n  \"completed_count\":" << completed
         << ",\n  \"failed_count\":" << outcomes.size() - completed
         << ",\n  \"jobs\":[\n";
    csv << "job_id,status,wall_seconds,output_prefix,message\n";
    scan << "job_id,temperature_K,loading_basis,pressure_Pa,fugacity_Pa,loading_mol_per_kg,"
            "loading_standard_error,occupancy_fraction,thermodynamic_factor,"
            "thermodynamic_factor_standard_error,D_self_loading_m2_per_s,"
            "D_self_loading_standard_error,D_collective_m2_per_s,"
            "D_collective_standard_error,D_transport_m2_per_s,D_transport_standard_error\n";
    for (std::size_t index = 0; index < outcomes.size(); ++index) {
        const auto& outcome = outcomes[index];
        json << "    {\"job_id\":"; json_string(json, outcome.job_id);
        json << ",\"status\":"; json_string(json, outcome.status);
        json << ",\"wall_seconds\":" << outcome.wall_seconds << ",\"output_prefix\":";
        json_string(json, outcome.output_prefix);
        json << ",\"message\":"; json_string(json, outcome.message);
        json << '}' << (index + 1 == outcomes.size() ? '\n' : ',') << '\n';
        csv << outcome.job_id << ',' << outcome.status << ',' << outcome.wall_seconds
            << ',' << outcome.output_prefix << ',' << outcome.message << '\n';
        if (!outcome.result.has_value()) continue;
        for (const auto& point : outcome.result->points) {
            scan << outcome.job_id << ',' << outcome.result->temperature_K << ','
                 << adsorption_loading_basis_name(outcome.result->loading_basis) << ','
                 << point.input.pressure_Pa << ',' << point.input.fugacity_Pa << ','
                 << point.input.loading_mol_per_kg << ',';
            csv_optional(scan, point.input.loading_standard_error); scan << ',';
            csv_optional(scan, point.input.occupancy_fraction); scan << ',';
            csv_optional(scan, point.thermodynamic_factor); scan << ',';
            csv_optional(scan, point.thermodynamic_factor_standard_error); scan << ',';
            csv_optional(scan, point.D_self_loading_m2_per_s); scan << ',';
            csv_optional(scan, point.D_self_loading_standard_error); scan << ',';
            csv_optional(scan, point.D_collective_m2_per_s); scan << ',';
            csv_optional(scan, point.D_collective_standard_error); scan << ',';
            csv_optional(scan, point.D_transport_m2_per_s); scan << ',';
            csv_optional(scan, point.D_transport_standard_error); scan << '\n';
        }
    }
    json << "  ]\n}\n";
}

}  // namespace

int run_adsorption_batch_command(int argc, char** argv,
                                 std::ostream& out, std::ostream& err) {
    try {
        const BatchOptions options = parse_options(argc, argv);
        const std::vector<BatchJob> jobs = read_manifest(options);
        std::vector<BatchOutcome> outcomes;
        outcomes.reserve(jobs.size());
        for (const auto& job : jobs) {
            BatchOutcome outcome;
            outcome.job_id = job.job_id;
            outcome.output_prefix = job.options.output_prefix;
            const auto started = std::chrono::steady_clock::now();
            try {
                std::filesystem::remove(job.options.output_prefix
                                        + "_adsorption_result.json");
                std::filesystem::remove(job.options.output_prefix
                                        + "_loading_scan.csv");
                outcome.result = execute_adsorption_job(job.options);
                outcome.status = "computed";
                outcome.message = "completed";
            } catch (const std::exception& error) {
                outcome.status = "failed";
                outcome.message = error.what();
            }
            outcome.wall_seconds = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - started).count();
            outcomes.push_back(std::move(outcome));
        }
        write_summary(options, outcomes);
        std::size_t failed = 0;
        for (const auto& outcome : outcomes) failed += outcome.status == "failed";
        out << "Adsorption batch jobs=" << outcomes.size()
            << ", completed=" << outcomes.size() - failed
            << ", failed=" << failed << '\n';
        return failed == 0 ? 0 : 1;
    } catch (const std::exception& error) {
        err << "Error: " << error.what() << '\n';
        return 2;
    }
}
