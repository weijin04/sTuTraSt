#include "adsorption_command.h"

#include "adsorption_analysis.h"
#include "sha256.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <string>

#ifndef TUTRAST_GIT_COMMIT
#define TUTRAST_GIT_COMMIT "unknown"
#endif

namespace {

struct Options {
    std::string isotherm;
    std::string structure_id;
    std::string gas;
    std::string source_program;
    std::string source_version;
    std::string charge_version;
    std::string electrostatics_method;
    std::string output_prefix = "adsorption";
    double temperature_K = 0.0;
    LoadingCorrectionOptions correction;
};

double nonnegative_number(const std::string& text, const std::string& option) {
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value) || value < 0.0) {
        throw std::invalid_argument(option + " requires a nonnegative finite number");
    }
    return value;
}

Options parse_options(int argc, char** argv) {
    Options options;
    for (int index = 2; index < argc; ++index) {
        const std::string option = argv[index];
        auto value = [&]() -> std::string {
            if (++index >= argc) throw std::invalid_argument(option + " requires a value");
            return argv[index];
        };
        if (option == "--isotherm") options.isotherm = value();
        else if (option == "--structure-id") options.structure_id = value();
        else if (option == "--gas") options.gas = value();
        else if (option == "--source-program") options.source_program = value();
        else if (option == "--source-version") options.source_version = value();
        else if (option == "--charge-version") options.charge_version = value();
        else if (option == "--electrostatics-method") options.electrostatics_method = value();
        else if (option == "--temperature") {
            options.temperature_K = nonnegative_number(value(), option);
        } else if (option == "--output-prefix") options.output_prefix = value();
        else if (option == "--D-self-infinite") {
            options.correction.D_self_infinite_m2_per_s = nonnegative_number(value(), option);
        } else if (option == "--D-self-infinite-se") {
            options.correction.D_self_infinite_standard_error = nonnegative_number(value(), option);
        } else if (option == "--D-collective") {
            options.correction.D_collective_m2_per_s = nonnegative_number(value(), option);
        } else if (option == "--D-collective-se") {
            options.correction.D_collective_standard_error = nonnegative_number(value(), option);
        } else if (option == "--barrier-coefficient") {
            options.correction.barrier_coefficient_kJ_per_mol = nonnegative_number(value(), option);
        } else if (option == "--loading-model") {
            const std::string model = value();
            if (model == "none") options.correction.model = LoadingCorrectionModel::None;
            else if (model == "available-site") {
                options.correction.model = LoadingCorrectionModel::AvailableSite;
            } else if (model == "exponential-barrier") {
                options.correction.model = LoadingCorrectionModel::ExponentialBarrier;
            } else {
                throw std::invalid_argument(
                    "--loading-model requires none, available-site, or exponential-barrier");
            }
        } else {
            throw std::invalid_argument("unknown adsorption option: " + option);
        }
    }
    if (options.isotherm.empty() || options.structure_id.empty() || options.gas.empty()
        || options.source_program.empty() || options.source_version.empty()
        || options.charge_version.empty() || options.electrostatics_method.empty()
        || options.output_prefix.empty() || options.temperature_K <= 0.0) {
        throw std::invalid_argument(
            "adsorption requires input/identity, source program/version, charge/electrostatics provenance, positive temperature, and output prefix");
    }
    return options;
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

void write_optional(std::ostream& output,
                    const std::optional<double>& value,
                    const std::string& units,
                    const std::string& reason,
                    const std::optional<double>& standard_error = std::nullopt) {
    if (!value.has_value()) {
        output << "{\"status\":\"not_computed\",\"reason\":";
        json_string(output, reason);
        output << '}';
        return;
    }
    output << "{\"status\":\"computed\",\"value\":" << *value << ",\"units\":";
    json_string(output, units);
    if (standard_error.has_value()) output << ",\"standard_error\":" << *standard_error;
    output << '}';
}

void write_json(const Options& options,
                const AdsorptionAnalysisResult& result,
                const std::string& input_hash) {
    std::ofstream output(options.output_prefix + "_adsorption_result.json");
    if (!output) throw std::runtime_error("cannot write adsorption JSON output");
    output << std::setprecision(17);
    output << "{\n  \"schema_version\":1,\n  \"result_type\":\"single_component_adsorption_loading\",\n";
    output << "  \"structure_id\":"; json_string(output, options.structure_id);
    output << ",\n  \"gas_model_id\":"; json_string(output, options.gas);
    output << ",\n  \"temperature_K\":" << result.temperature_K << ",\n";
    output << "  \"adapter_id\":"; json_string(output, result.adapter_id);
    output << ",\n  \"source\":{\"path\":"; json_string(output, options.isotherm);
    output << ",\"sha256\":"; json_string(output, input_hash);
    output << ",\"program\":"; json_string(output, options.source_program);
    output << ",\"program_version\":"; json_string(output, options.source_version);
    output << "},\n";
    output << "  \"force_field\":{\"id\":\"UFF+Greathouse/uff-greathouse-v1\","
              "\"mixing_rule\":\"Lorentz-Berthelot\","
              "\"O_carb\":{\"epsilon_over_k_K\":70.5,\"sigma_angstrom\":3.11},"
              "\"C\":{\"epsilon_over_k_K\":47.0,\"sigma_angstrom\":3.74},"
              "\"charge_version\":";
    json_string(output, options.charge_version);
    output << ",\"electrostatics_method\":";
    json_string(output, options.electrostatics_method);
    output << "},\n";
    output << "  \"loading_correction_model\":";
    json_string(output, loading_correction_model_name(options.correction.model));
    output << ",\n  \"Henry_coefficient\":";
    write_optional(output, result.Henry_mol_per_kg_Pa, "mol kg^-1 Pa^-1",
                   "no positive fugacity/loading point", result.Henry_standard_error);
    output << ",\n  \"points\":[\n";
    for (std::size_t index = 0; index < result.points.size(); ++index) {
        const auto& point = result.points[index];
        output << "    {\"pressure_Pa\":" << point.input.pressure_Pa
               << ",\"fugacity_Pa\":" << point.input.fugacity_Pa
               << ",\"loading_mol_per_kg\":" << point.input.loading_mol_per_kg
               << ",\"loading_standard_error\":";
        if (point.input.loading_standard_error.has_value()) {
            output << *point.input.loading_standard_error;
        } else output << "null";
        output << ",\"heat_kJ_per_mol\":";
        if (point.input.heat_kJ_per_mol.has_value()) output << *point.input.heat_kJ_per_mol;
        else output << "null";
        output << ",\"occupancy_fraction\":";
        if (point.input.occupancy_fraction.has_value()) output << *point.input.occupancy_fraction;
        else output << "null";
        output << ",\"thermodynamic_factor\":";
        write_optional(output, point.thermodynamic_factor, "dimensionless",
                       "local positive log secant unavailable",
                       point.thermodynamic_factor_standard_error);
        output << ",\"D_self_loading\":";
        write_optional(output, point.D_self_loading_m2_per_s, "m^2 s^-1",
                       "loading correction not requested or occupancy unavailable",
                       point.D_self_loading_standard_error);
        output << ",\"D_collective\":";
        write_optional(output, point.D_collective_m2_per_s, "m^2 s^-1",
                       "collective diffusion not supplied",
                       point.D_collective_standard_error);
        output << ",\"D_transport\":";
        write_optional(output, point.D_transport_m2_per_s, "m^2 s^-1",
                       "collective diffusion or thermodynamic factor unavailable",
                       point.D_transport_standard_error);
        output << '}' << (index + 1 == result.points.size() ? '\n' : ',') << '\n';
    }
    output << "  ],\n  \"assumptions\":[";
    for (std::size_t index = 0; index < result.assumptions.size(); ++index) {
        if (index != 0) output << ',';
        json_string(output, result.assumptions[index]);
    }
    output << "],\n  \"warnings\":[";
    for (std::size_t index = 0; index < result.warnings.size(); ++index) {
        if (index != 0) output << ',';
        json_string(output, result.warnings[index]);
    }
    output << "],\n  \"provenance\":{\"git_commit\":";
    json_string(output, TUTRAST_GIT_COMMIT);
    output << ",\"method\":\"imported_isotherm_with_explicit_loading_models\"}\n}\n";
}

void csv_optional(std::ostream& output, const std::optional<double>& value) {
    if (value.has_value()) output << *value;
    else output << "not_computed";
}

void write_csv(const Options& options, const AdsorptionAnalysisResult& result) {
    std::ofstream output(options.output_prefix + "_loading_scan.csv");
    if (!output) throw std::runtime_error("cannot write loading scan CSV output");
    output << std::setprecision(17)
           << "pressure_Pa,fugacity_Pa,loading_mol_per_kg,loading_standard_error,"
              "heat_kJ_per_mol,occupancy_fraction,thermodynamic_factor,"
              "thermodynamic_factor_standard_error,D_self_loading_m2_per_s,"
              "D_self_loading_standard_error,D_collective_m2_per_s,"
              "D_collective_standard_error,"
              "D_transport_m2_per_s,D_transport_standard_error\n";
    for (const auto& point : result.points) {
        output << point.input.pressure_Pa << ',' << point.input.fugacity_Pa << ','
               << point.input.loading_mol_per_kg << ',';
        csv_optional(output, point.input.loading_standard_error); output << ',';
        csv_optional(output, point.input.heat_kJ_per_mol); output << ',';
        csv_optional(output, point.input.occupancy_fraction); output << ',';
        csv_optional(output, point.thermodynamic_factor); output << ',';
        csv_optional(output, point.thermodynamic_factor_standard_error); output << ',';
        csv_optional(output, point.D_self_loading_m2_per_s); output << ',';
        csv_optional(output, point.D_self_loading_standard_error); output << ',';
        csv_optional(output, point.D_collective_m2_per_s); output << ',';
        csv_optional(output, point.D_collective_standard_error); output << ',';
        csv_optional(output, point.D_transport_m2_per_s); output << ',';
        csv_optional(output, point.D_transport_standard_error); output << '\n';
    }
}

}  // namespace

int run_adsorption_command(int argc, char** argv,
                           std::ostream& out, std::ostream& err) {
    try {
        const Options options = parse_options(argc, argv);
        const std::filesystem::path parent
            = std::filesystem::path(options.output_prefix).parent_path();
        if (!parent.empty()) std::filesystem::create_directories(parent);
        const AdsorptionAnalysisResult result = analyze_single_component_isotherm(
            read_single_component_isotherm_csv(options.isotherm),
            options.temperature_K, options.correction);
        write_json(options, result, sha256_file(options.isotherm));
        write_csv(options, result);
        out << "Adsorption points=" << result.points.size()
            << ", loading_model=" << loading_correction_model_name(options.correction.model)
            << ", D_transport="
            << (options.correction.D_collective_m2_per_s.has_value()
                    ? "derived_from_collective_and_thermodynamic_factor"
                    : "not_computed") << '\n';
        for (const std::string& warning : result.warnings) {
            out << "Warning: " << warning << '\n';
        }
        return 0;
    } catch (const std::exception& error) {
        err << "Error: " << error.what() << '\n';
        return 2;
    }
}
