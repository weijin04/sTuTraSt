#include "direct_transport_command.h"

#include "direct_transport.h"
#include "scientific_visualization.h"
#include "sha256.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef TUTRAST_GIT_COMMIT
#define TUTRAST_GIT_COMMIT "unknown"
#endif

namespace {

struct Options {
    std::string manifest_file;
    std::string series_file;
    std::vector<std::string> components;
    std::vector<double> feed_fractions;
    std::string numerator;
    std::string denominator;
    std::string direction;
    std::string source_program;
    std::string source_version;
    std::string source_kind;
    std::string charge_version;
    std::string electrostatics_method;
    std::string output_prefix = "direct_transport";
    double temperature_K = 0.0;
    double feed_pressure_Pa = 0.0;
    double permeate_pressure_Pa = 0.0;
    DirectTransportThresholds thresholds;
};

struct CsvTable {
    std::vector<std::string> header;
    std::vector<std::vector<std::string>> rows;
};

std::vector<std::string> split(const std::string& text, char delimiter) {
    std::vector<std::string> result;
    std::stringstream stream(text);
    std::string field;
    while (std::getline(stream, field, delimiter)) result.push_back(field);
    if (!text.empty() && text.back() == delimiter) result.emplace_back();
    return result;
}

double number(const std::string& text, const std::string& name) {
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value)) {
        throw std::invalid_argument("invalid " + name);
    }
    return value;
}

std::size_t positive_integer(const std::string& text, const std::string& name) {
    std::size_t consumed = 0;
    const unsigned long long value = std::stoull(text, &consumed);
    if (consumed != text.size() || value == 0) {
        throw std::invalid_argument(name + " must be a positive integer");
    }
    return static_cast<std::size_t>(value);
}

void parse_components(const std::string& text, Options& options) {
    for (const std::string& entry : split(text, ',')) {
        const std::size_t colon = entry.find(':');
        if (colon == std::string::npos || colon == 0 || colon + 1 == entry.size()) {
            throw std::invalid_argument(
                "--components requires component:fraction comma-separated entries");
        }
        options.components.push_back(entry.substr(0, colon));
        options.feed_fractions.push_back(number(entry.substr(colon + 1), "feed fraction"));
    }
}

Options parse_options(int argc, char** argv) {
    Options options;
    for (int index = 2; index < argc; ++index) {
        const std::string option = argv[index];
        if (++index >= argc) throw std::invalid_argument(option + " requires a value");
        const std::string value = argv[index];
        if (option == "--manifest") options.manifest_file = value;
        else if (option == "--series") options.series_file = value;
        else if (option == "--components") parse_components(value, options);
        else if (option == "--selectivity") {
            const std::size_t slash = value.find('/');
            if (slash == std::string::npos || slash == 0 || slash + 1 == value.size()) {
                throw std::invalid_argument("--selectivity requires numerator/denominator");
            }
            options.numerator = value.substr(0, slash);
            options.denominator = value.substr(slash + 1);
        } else if (option == "--temperature") options.temperature_K = number(value, option);
        else if (option == "--feed-pressure") options.feed_pressure_Pa = number(value, option);
        else if (option == "--permeate-pressure") {
            options.permeate_pressure_Pa = number(value, option);
        } else if (option == "--direction") options.direction = value;
        else if (option == "--source-program") options.source_program = value;
        else if (option == "--source-version") options.source_version = value;
        else if (option == "--source-kind") options.source_kind = value;
        else if (option == "--charge-version") options.charge_version = value;
        else if (option == "--electrostatics-method") options.electrostatics_method = value;
        else if (option == "--steady-tail-fraction") {
            options.thresholds.steady_tail_fraction = number(value, option);
        } else if (option == "--maximum-flux-drift") {
            options.thresholds.maximum_flux_drift_fraction = number(value, option);
        } else if (option == "--maximum-mass-drift") {
            options.thresholds.maximum_mass_drift_fraction = number(value, option);
        } else if (option == "--maximum-conservation-residual") {
            options.thresholds.maximum_conservation_residual = number(value, option);
        } else if (option == "--minimum-linear-r2") {
            options.thresholds.minimum_linear_response_r_squared = number(value, option);
        } else if (option == "--maximum-finite-size-difference") {
            options.thresholds.maximum_finite_size_relative_difference = number(value, option);
        } else if (option == "--minimum-repeats") {
            options.thresholds.minimum_repeats = positive_integer(value, option);
        } else if (option == "--output-prefix") options.output_prefix = value;
        else throw std::invalid_argument("unknown direct-transport option: " + option);
    }
    if (options.manifest_file.empty() || options.series_file.empty()
        || options.components.size() < 2 || options.numerator.empty()
        || options.denominator.empty() || options.temperature_K <= 0.0
        || options.feed_pressure_Pa < 0.0 || options.permeate_pressure_Pa < 0.0
        || options.direction.empty() || options.source_program.empty()
        || options.source_version.empty() || options.charge_version.empty()
        || options.electrostatics_method.empty()
        || (options.source_kind != "simulation" && options.source_kind != "synthetic")
        || options.output_prefix.empty()) {
        throw std::invalid_argument(
            "direct-transport requires adapter inputs, components, boundary conditions, simulation/synthetic provenance, and output prefix");
    }
    return options;
}

CsvTable read_csv(const std::string& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot open CSV: " + path);
    CsvTable table;
    std::string line;
    if (!std::getline(input, line)) throw std::runtime_error("empty CSV: " + path);
    table.header = split(line, ',');
    while (std::getline(input, line)) {
        if (line.empty()) continue;
        table.rows.push_back(split(line, ','));
        if (table.rows.back().size() != table.header.size()) {
            throw std::runtime_error("CSV row width mismatch: " + path);
        }
    }
    return table;
}

std::map<std::string, std::size_t> columns(
    const CsvTable& table, const std::vector<std::string>& required) {
    std::map<std::string, std::size_t> result;
    for (std::size_t index = 0; index < table.header.size(); ++index) {
        result[table.header[index]] = index;
    }
    for (const std::string& name : required) {
        if (result.count(name) == 0) throw std::runtime_error("missing CSV column: " + name);
    }
    return result;
}

std::uint64_t unsigned_integer(const std::string& text, const std::string& name) {
    std::size_t consumed = 0;
    const unsigned long long value = std::stoull(text, &consumed);
    if (consumed != text.size()) throw std::invalid_argument("invalid " + name);
    return static_cast<std::uint64_t>(value);
}

std::vector<NemdRunInput> read_runs(const Options& options) {
    const CsvTable manifest = read_csv(options.manifest_file);
    const auto manifest_columns = columns(manifest, {
        "run_id", "drive_id", "drive_scale", "system_length_angstrom",
        "membrane_thickness_angstrom", "report_condition", "framework_mode", "seed"});
    std::vector<NemdRunInput> runs;
    std::map<std::string, std::size_t> run_index;
    for (const auto& row : manifest.rows) {
        NemdRunInput run;
        auto value = [&](const std::string& name) -> const std::string& {
            return row[manifest_columns.at(name)];
        };
        run.run_id = value("run_id");
        run.drive_id = value("drive_id");
        run.drive_scale = number(value("drive_scale"), "drive_scale");
        run.system_length_angstrom
            = number(value("system_length_angstrom"), "system_length_angstrom");
        run.membrane_thickness_angstrom = number(
            value("membrane_thickness_angstrom"), "membrane_thickness_angstrom");
        if (value("report_condition") != "0" && value("report_condition") != "1") {
            throw std::invalid_argument("report_condition must be 0 or 1");
        }
        run.report_condition = value("report_condition") == "1";
        run.framework_mode = value("framework_mode");
        run.seed = unsigned_integer(value("seed"), "seed");
        if (!run_index.emplace(run.run_id, runs.size()).second) {
            throw std::invalid_argument("duplicate run_id: " + run.run_id);
        }
        runs.push_back(run);
    }
    const CsvTable series = read_csv(options.series_file);
    const auto series_columns = columns(series, {
        "run_id", "time_ps", "component_id", "flux_feed_mol_per_m2_s",
        "flux_permeate_mol_per_m2_s", "concentration_feed_mol_per_m3",
        "concentration_permeate_mol_per_m3", "control_mass_mol"});
    for (const auto& row : series.rows) {
        auto value = [&](const std::string& name) -> const std::string& {
            return row[series_columns.at(name)];
        };
        const auto found = run_index.find(value("run_id"));
        if (found == run_index.end()) {
            throw std::invalid_argument("series references unknown run_id: " + value("run_id"));
        }
        runs[found->second].samples.push_back({
            number(value("time_ps"), "time_ps"), value("component_id"),
            number(value("flux_feed_mol_per_m2_s"), "feed flux"),
            number(value("flux_permeate_mol_per_m2_s"), "permeate flux"),
            number(value("concentration_feed_mol_per_m3"), "feed concentration"),
            number(value("concentration_permeate_mol_per_m3"), "permeate concentration"),
            number(value("control_mass_mol"), "control mass")});
    }
    return runs;
}

void json_string(std::ostream& output, const std::string& value) {
    output << '"';
    for (char character : value) {
        if (character == '"' || character == '\\') output << '\\';
        output << character;
    }
    output << '"';
}

void write_vector(std::ostream& output, const std::vector<double>& values) {
    output << '[';
    for (std::size_t index = 0; index < values.size(); ++index) {
        if (index != 0) output << ',';
        output << values[index];
    }
    output << ']';
}

void write_matrix(std::ostream& output, const DirectMatrix& matrix) {
    output << '[';
    for (std::size_t row = 0; row < matrix.size(); ++row) {
        if (row != 0) output << ',';
        write_vector(output, matrix[row]);
    }
    output << ']';
}

std::string source_application(const std::string& source_kind) {
    return source_kind == "simulation" ? "required_for_simulation_source"
                                        : "not_applicable_synthetic_source";
}

void write_outputs(const Options& options,
                   const std::vector<NemdRunInput>& inputs,
                   const DirectTransportResult& result) {
    const std::filesystem::path parent
        = std::filesystem::path(options.output_prefix).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    std::ofstream json(options.output_prefix + "_direct_transport.json");
    std::ofstream runs(options.output_prefix + "_direct_runs.csv");
    std::ofstream conditions(options.output_prefix + "_direct_conditions.csv");
    std::ofstream matrix(options.output_prefix + "_direct_matrix.csv");
    if (!json || !runs || !conditions || !matrix) {
        throw std::runtime_error("cannot write direct-transport outputs");
    }
    json << std::setprecision(17);
    runs << std::setprecision(17);
    conditions << std::setprecision(17);
    matrix << std::setprecision(17);
    json << "{\n  \"schema_version\":1,\n  \"result_type\":\"direct_transport\",\n"
         << "  \"adapter_id\":"; json_string(json, result.adapter_id);
    json << ",\n  \"condition\":{\"temperature_K\":" << options.temperature_K
         << ",\"feed_pressure_Pa\":" << options.feed_pressure_Pa
         << ",\"permeate_pressure_Pa\":" << options.permeate_pressure_Pa
         << ",\"direction\":"; json_string(json, options.direction);
    json << ",\"feed_mole_fractions\":{";
    for (std::size_t index = 0; index < options.components.size(); ++index) {
        if (index != 0) json << ',';
        json_string(json, options.components[index]);
        json << ':' << options.feed_fractions[index];
    }
    json << "}},\n  \"component_order\":[";
    for (std::size_t index = 0; index < result.component_order.size(); ++index) {
        if (index != 0) json << ',';
        json_string(json, result.component_order[index]);
    }
    json << "],\n  \"runs\":[";
    for (std::size_t index = 0; index < result.runs.size(); ++index) {
        if (index != 0) json << ',';
        const auto& run = result.runs[index];
        const auto& input = inputs[index];
        json << "{\"run_id\":"; json_string(json, run.run_id);
        json << ",\"drive_id\":"; json_string(json, input.drive_id);
        json << ",\"drive_scale\":" << input.drive_scale
             << ",\"system_length_angstrom\":" << input.system_length_angstrom
             << ",\"membrane_thickness_angstrom\":"
             << input.membrane_thickness_angstrom
             << ",\"framework_mode\":"; json_string(json, input.framework_mode);
        json << ",\"seed\":" << input.seed
             << ",\"report_condition\":"
             << (input.report_condition ? "true" : "false")
             << ",\"steady\":" << (run.steady ? "true" : "false")
             << ",\"mass_conserved\":" << (run.mass_conserved ? "true" : "false")
             << ",\"converged\":" << (run.converged ? "true" : "false")
             << ",\"flux_mol_per_m2_s\":"; write_vector(json, run.flux_mol_per_m2_s);
        json << ",\"flux_standard_error\":"; write_vector(json, run.flux_standard_error);
        json << ",\"concentration_gradient_mol_per_m4\":";
        write_vector(json, run.concentration_gradient_mol_per_m4);
        json << ",\"flux_drift_fraction\":"; write_vector(json, run.flux_drift_fraction);
        json << ",\"mass_drift_fraction\":"; write_vector(json, run.mass_drift_fraction);
        json << ",\"conservation_residual\":";
        write_vector(json, run.conservation_residual); json << '}';
    }
    json << "],\n  \"conditions\":[";
    for (std::size_t index = 0; index < result.conditions.size(); ++index) {
        if (index != 0) json << ',';
        const auto& condition = result.conditions[index];
        json << "{\"drive_id\":"; json_string(json, condition.drive_id);
        json << ",\"drive_scale\":" << condition.drive_scale
             << ",\"system_length_angstrom\":" << condition.system_length_angstrom
             << ",\"membrane_thickness_angstrom\":"
             << condition.membrane_thickness_angstrom
             << ",\"framework_mode\":";
        json_string(json, condition.framework_mode);
        json
             << ",\"report_condition\":"
             << (condition.report_condition ? "true" : "false")
             << ",\"repeat_count\":" << condition.repeat_count
             << ",\"repeats_sufficient\":"
             << (condition.repeats_sufficient ? "true" : "false")
             << ",\"converged\":" << (condition.converged ? "true" : "false")
             << ",\"flux_mol_per_m2_s\":";
        write_vector(json, condition.flux_mol_per_m2_s);
        json << ",\"flux_standard_error\":";
        write_vector(json, condition.flux_standard_error);
        json << ",\"flux_ci95_lower\":";
        write_vector(json, condition.flux_ci95_lower);
        json << ",\"flux_ci95_upper\":";
        write_vector(json, condition.flux_ci95_upper);
        json << ",\"concentration_gradient_mol_per_m4\":";
        write_vector(json, condition.concentration_gradient_mol_per_m4); json << '}';
    }
    json << "],\n  \"validation\":{\"linear_response_checked\":"
         << (result.validation.linear_response_checked ? "true" : "false")
         << ",\"linear_response_passed\":"
         << (result.validation.linear_response_passed ? "true" : "false")
         << ",\"minimum_linear_response_r_squared\":"
         << result.validation.minimum_linear_response_r_squared
         << ",\"finite_size_checked\":"
         << (result.validation.finite_size_checked ? "true" : "false")
         << ",\"finite_size_passed\":"
         << (result.validation.finite_size_passed ? "true" : "false")
         << ",\"maximum_finite_size_relative_difference\":"
         << result.validation.maximum_finite_size_relative_difference << "},\n";
    json << "  \"D_transport\":";
    if (result.D_transport_m2_per_s.has_value()) {
        json << "{\"status\":\"computed\",\"value\":";
        write_matrix(json, *result.D_transport_m2_per_s);
        json << ",\"units\":\"m2/s\",\"method\":\"NEMD concentration-gradient response\"}";
    } else {
        json << "{\"status\":\"not_computed\",\"reason\":\"insufficient independent validated drives\"}";
    }
    json << ",\n  \"alpha_flux\":";
    if (result.alpha_flux.has_value()) {
        json << "{\"status\":\"computed\",\"value\":" << *result.alpha_flux
             << ",\"standard_error\":" << *result.alpha_flux_standard_error
             << ",\"ci95_lower\":" << *result.alpha_flux_ci95_lower
             << ",\"ci95_upper\":" << *result.alpha_flux_ci95_upper
             << ",\"units\":\"dimensionless\",\"definition\":\"(J_i/J_j)/(x_i_feed/x_j_feed)\"}";
    } else {
        json << "{\"status\":\"not_computed\",\"reason\":\"report condition or validation unconverged\"}";
    }
    json << ",\n  \"status\":"; json_string(json, result.status);
    json << ",\n  \"warnings\":[";
    for (std::size_t index = 0; index < result.warnings.size(); ++index) {
        if (index != 0) json << ',';
        json_string(json, result.warnings[index]);
    }
    json << "],\n  \"force_field\":{\"id\":\"UFF+Greathouse/uff-greathouse-v1\","
            "\"mixing_rule\":\"Lorentz-Berthelot\","
            "\"O_carb\":{\"epsilon_over_k_K\":70.5,\"sigma_angstrom\":3.11},"
            "\"C\":{\"epsilon_over_k_K\":47.0,\"sigma_angstrom\":3.74},"
            "\"source_application\":";
    json_string(json, source_application(options.source_kind));
    json << ",\"charge_version\":"; json_string(json, options.charge_version);
    json << ",\"electrostatics_method\":";
    json_string(json, options.electrostatics_method);
    json << "},\n  \"provenance\":{\"git_commit\":";
    json_string(json, TUTRAST_GIT_COMMIT);
    json << ",\"source_program\":"; json_string(json, options.source_program);
    json << ",\"source_version\":"; json_string(json, options.source_version);
    json << ",\"source_kind\":"; json_string(json, options.source_kind);
    json << ",\"manifest_sha256\":"; json_string(json, sha256_file(options.manifest_file));
    json << ",\"series_sha256\":"; json_string(json, sha256_file(options.series_file));
    json << ",\"run_count\":" << inputs.size() << "}\n}\n";

    runs << "run_id,component_id,flux_mol_per_m2_s,flux_standard_error,"
            "concentration_gradient_mol_per_m4,flux_drift_fraction,"
            "mass_drift_fraction,conservation_residual,converged\n";
    for (const auto& run : result.runs) {
        for (std::size_t component = 0; component < result.component_order.size(); ++component) {
            runs << run.run_id << ',' << result.component_order[component] << ','
                 << run.flux_mol_per_m2_s[component] << ','
                 << run.flux_standard_error[component] << ','
                 << run.concentration_gradient_mol_per_m4[component] << ','
                 << run.flux_drift_fraction[component] << ','
                 << run.mass_drift_fraction[component] << ','
                 << run.conservation_residual[component] << ','
                 << (run.converged ? "true" : "false") << '\n';
        }
    }
    conditions << "drive_id,drive_scale,system_length_angstrom,"
                  "membrane_thickness_angstrom,framework_mode,component_id,"
                  "repeat_count,flux_mol_per_m2_s,flux_standard_error,"
                  "flux_ci95_lower,flux_ci95_upper,"
                  "concentration_gradient_mol_per_m4,report_condition,converged\n";
    for (const auto& condition : result.conditions) {
        for (std::size_t component = 0; component < result.component_order.size(); ++component) {
            conditions << condition.drive_id << ',' << condition.drive_scale << ','
                       << condition.system_length_angstrom << ','
                       << condition.membrane_thickness_angstrom << ','
                       << condition.framework_mode << ','
                       << result.component_order[component] << ','
                       << condition.repeat_count << ','
                       << condition.flux_mol_per_m2_s[component] << ','
                       << condition.flux_standard_error[component] << ','
                       << condition.flux_ci95_lower[component] << ','
                       << condition.flux_ci95_upper[component] << ','
                       << condition.concentration_gradient_mol_per_m4[component] << ','
                       << (condition.report_condition ? "true" : "false") << ','
                       << (condition.converged ? "true" : "false") << '\n';
        }
    }
    matrix << "row_component,column_component,D_transport_m2_per_s\n";
    if (result.D_transport_m2_per_s.has_value()) {
        for (std::size_t row = 0; row < result.component_order.size(); ++row) {
            for (std::size_t column = 0; column < result.component_order.size(); ++column) {
                matrix << result.component_order[row] << ','
                       << result.component_order[column] << ','
                       << (*result.D_transport_m2_per_s)[row][column] << '\n';
            }
        }
    } else matrix << "not_computed,not_computed,not_computed\n";
    write_direct_transport_visualization_svg(
        options.output_prefix + "_direct_transport_visualization.svg", result);
}

}  // namespace

int run_direct_transport_command(int argc, char** argv,
                                 std::ostream& out, std::ostream& err) {
    try {
        const Options options = parse_options(argc, argv);
        const std::vector<NemdRunInput> runs = read_runs(options);
        const DirectTransportResult result = analyze_nemd_runs(
            runs, options.components, options.feed_fractions,
            options.numerator, options.denominator, options.thresholds);
        write_outputs(options, runs, result);
        out << "Direct transport runs=" << runs.size()
            << ", status=" << result.status
            << ", linear_response="
            << (result.validation.linear_response_passed ? "passed" : "failed")
            << ", finite_size="
            << (result.validation.finite_size_passed ? "passed" : "failed") << '\n';
        for (const std::string& warning : result.warnings) {
            out << "Warning: " << warning << '\n';
        }
        return result.status == "converged" ? 0 : 3;
    } catch (const std::exception& error) {
        err << "Error: " << error.what() << '\n';
        return 2;
    }
}
