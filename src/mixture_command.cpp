#include "mixture_command.h"

#include "mixture_transport.h"
#include "scientific_visualization.h"
#include "sha256.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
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

struct Options {
    std::string state_file;
    std::string thermodynamic_file;
    std::string friction_file;
    std::string driving_file;
    std::string onsager_file;
    std::string source_program;
    std::string source_version;
    std::string source_kind;
    std::string charge_version;
    std::string electrostatics_method;
    std::string numerator;
    std::string denominator;
    std::string output_prefix = "mixture";
    double temperature_K = 0.0;
    double pressure_Pa = 0.0;
    double adsorbent_density_kg_per_m3 = 0.0;
    bool single_file = false;
    MixtureThresholds thresholds;
};

std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ',')) fields.push_back(field);
    if (!line.empty() && line.back() == ',') fields.emplace_back();
    return fields;
}

double number(const std::string& text, const std::string& field, int line = 0) {
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value)) {
        std::string message = "invalid " + field;
        if (line != 0) message += " at line " + std::to_string(line);
        throw std::runtime_error(message);
    }
    return value;
}

double nonnegative(const std::string& text, const std::string& field) {
    const double value = number(text, field);
    if (value < 0.0) throw std::invalid_argument(field + " must be nonnegative");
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

Options parse_options(int argc, char** argv) {
    Options options;
    for (int index = 2; index < argc; ++index) {
        const std::string option = argv[index];
        if (option == "--single-file") {
            options.single_file = true;
            continue;
        }
        if (++index >= argc) throw std::invalid_argument(option + " requires a value");
        const std::string value = argv[index];
        if (option == "--state") options.state_file = value;
        else if (option == "--thermodynamic-factor") options.thermodynamic_file = value;
        else if (option == "--friction") options.friction_file = value;
        else if (option == "--driving") options.driving_file = value;
        else if (option == "--onsager") options.onsager_file = value;
        else if (option == "--source-program") options.source_program = value;
        else if (option == "--source-version") options.source_version = value;
        else if (option == "--source-kind") options.source_kind = value;
        else if (option == "--charge-version") options.charge_version = value;
        else if (option == "--electrostatics-method") options.electrostatics_method = value;
        else if (option == "--temperature") options.temperature_K = nonnegative(value, option);
        else if (option == "--pressure") options.pressure_Pa = nonnegative(value, option);
        else if (option == "--adsorbent-density") {
            options.adsorbent_density_kg_per_m3 = nonnegative(value, option);
        } else if (option == "--selectivity") {
            const std::size_t slash = value.find('/');
            if (slash == std::string::npos || slash == 0 || slash + 1 == value.size()) {
                throw std::invalid_argument("--selectivity requires numerator/denominator");
            }
            options.numerator = value.substr(0, slash);
            options.denominator = value.substr(slash + 1);
        } else if (option == "--strong-competition-threshold") {
            options.thresholds.strong_competition_suppression = nonnegative(value, option);
        } else if (option == "--composition-l1-threshold") {
            options.thresholds.pore_feed_composition_l1 = nonnegative(value, option);
        } else if (option == "--cross-friction-threshold") {
            options.thresholds.cross_friction_flux_fraction = nonnegative(value, option);
        } else if (option == "--selectivity-log-margin") {
            options.thresholds.selectivity_log_margin = nonnegative(value, option);
        } else if (option == "--output-prefix") options.output_prefix = value;
        else throw std::invalid_argument("unknown mixture option: " + option);
    }
    if (options.state_file.empty() || options.thermodynamic_file.empty()
        || options.friction_file.empty() || options.driving_file.empty()
        || options.source_program.empty() || options.source_version.empty()
        || options.charge_version.empty() || options.electrostatics_method.empty()
        || (options.source_kind != "simulation" && options.source_kind != "experiment"
            && options.source_kind != "fitted" && options.source_kind != "synthetic")
        || options.numerator.empty() || options.denominator.empty()
        || options.output_prefix.empty() || options.temperature_K <= 0.0
        || options.adsorbent_density_kg_per_m3 <= 0.0) {
        throw std::invalid_argument(
            "mixture requires state, thermodynamic, friction, driving, source, charge/electrostatics provenance, condition, density, selectivity, and output inputs");
    }
    return options;
}

struct CsvTable {
    std::vector<std::string> names;
    std::map<std::string, std::size_t> columns;
    std::vector<std::vector<std::string>> rows;
};

CsvTable read_table(const std::string& path, const std::vector<std::string>& required) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot open mixture input: " + path);
    std::string line;
    if (!std::getline(input, line)) throw std::runtime_error("mixture input is empty: " + path);
    CsvTable table;
    table.names = split_csv(line);
    for (std::size_t index = 0; index < table.names.size(); ++index) {
        if (!table.columns.emplace(table.names[index], index).second) {
            throw std::runtime_error("duplicate column in " + path + ": " + table.names[index]);
        }
    }
    for (const std::string& name : required) {
        if (table.columns.count(name) == 0) {
            throw std::runtime_error("missing column in " + path + ": " + name);
        }
    }
    while (std::getline(input, line)) {
        if (line.empty()) continue;
        table.rows.push_back(split_csv(line));
        if (table.rows.back().size() != table.names.size()) {
            throw std::runtime_error("field-count mismatch in " + path);
        }
    }
    if (table.rows.empty()) throw std::runtime_error("mixture input has no rows: " + path);
    return table;
}

const std::string& field(const CsvTable& table,
                         const std::vector<std::string>& row,
                         const std::string& name) {
    return row[table.columns.at(name)];
}

MixtureStateInput read_state(const Options& options) {
    const CsvTable table = read_table(options.state_file, {
        "component_id", "feed_mole_fraction", "adsorbed_mole_fraction",
        "loading_mol_per_kg", "loading_standard_error", "pure_loading_mol_per_kg"});
    MixtureStateInput state;
    state.temperature_K = options.temperature_K;
    state.pressure_Pa = options.pressure_Pa;
    state.adsorbent_bulk_density_kg_per_m3 = options.adsorbent_density_kg_per_m3;
    int line = 1;
    for (const auto& row : table.rows) {
        ++line;
        MixtureComponentState component;
        component.component_id = field(table, row, "component_id");
        component.feed_mole_fraction = number(
            field(table, row, "feed_mole_fraction"), "feed_mole_fraction", line);
        component.adsorbed_mole_fraction = number(
            field(table, row, "adsorbed_mole_fraction"), "adsorbed_mole_fraction", line);
        component.loading_mol_per_kg = number(
            field(table, row, "loading_mol_per_kg"), "loading_mol_per_kg", line);
        component.loading_standard_error = optional_number(
            field(table, row, "loading_standard_error"), "loading_standard_error", line);
        component.pure_loading_mol_per_kg = optional_number(
            field(table, row, "pure_loading_mol_per_kg"), "pure_loading_mol_per_kg", line);
        state.components.push_back(std::move(component));
    }
    return state;
}

std::map<std::string, std::size_t> component_indices(const MixtureStateInput& state) {
    std::map<std::string, std::size_t> indices;
    for (std::size_t index = 0; index < state.components.size(); ++index) {
        if (!indices.emplace(state.components[index].component_id, index).second) {
            throw std::runtime_error("duplicate component in mixture state");
        }
    }
    return indices;
}

MatrixWithUncertainty read_matrix(const std::string& path,
                                  const std::map<std::string, std::size_t>& indices,
                                  const std::string& value_column) {
    const CsvTable table = read_table(path, {
        "row_component", "column_component", value_column, "standard_error"});
    const std::size_t size = indices.size();
    const double missing = std::numeric_limits<double>::quiet_NaN();
    MatrixWithUncertainty matrix;
    matrix.values.assign(size, std::vector<double>(size, missing));
    matrix.standard_errors.assign(size, std::vector<double>(size, missing));
    int line = 1;
    for (const auto& row : table.rows) {
        ++line;
        const auto row_it = indices.find(field(table, row, "row_component"));
        const auto column_it = indices.find(field(table, row, "column_component"));
        if (row_it == indices.end() || column_it == indices.end()) {
            throw std::runtime_error("matrix references an unknown component at line "
                                     + std::to_string(line));
        }
        double& target = matrix.values[row_it->second][column_it->second];
        if (std::isfinite(target)) throw std::runtime_error("duplicate matrix entry");
        target = number(field(table, row, value_column), value_column, line);
        matrix.standard_errors[row_it->second][column_it->second] = number(
            field(table, row, "standard_error"), "standard_error", line);
    }
    for (std::size_t row = 0; row < size; ++row) {
        for (std::size_t column = 0; column < size; ++column) {
            if (!std::isfinite(matrix.values[row][column])
                || !std::isfinite(matrix.standard_errors[row][column])
                || matrix.standard_errors[row][column] < 0.0) {
                throw std::runtime_error("matrix is incomplete or has invalid uncertainty: " + path);
            }
        }
    }
    return matrix;
}

MaxwellStefanFrictionInput read_friction(
    const std::string& path,
    const std::map<std::string, std::size_t>& indices) {
    const CsvTable table = read_table(path, {
        "kind", "component_i", "component_j", "D_m2_per_s", "standard_error"});
    const std::size_t size = indices.size();
    MaxwellStefanFrictionInput result;
    result.framework_D_m2_per_s.assign(size, 0.0);
    result.framework_D_standard_errors.assign(size, 0.0);
    result.exchange_D_m2_per_s.assign(size, std::vector<double>(size, 0.0));
    result.exchange_D_standard_errors.assign(size, std::vector<double>(size, 0.0));
    std::vector<bool> framework_seen(size, false);
    std::set<std::pair<std::size_t, std::size_t>> exchange_seen;
    int line = 1;
    for (const auto& row : table.rows) {
        ++line;
        const std::string kind = field(table, row, "kind");
        const auto first = indices.find(field(table, row, "component_i"));
        if (first == indices.end()) throw std::runtime_error("unknown friction component_i");
        const double diffusion = number(field(table, row, "D_m2_per_s"), "D_m2_per_s", line);
        const double error = number(field(table, row, "standard_error"), "standard_error", line);
        if (diffusion <= 0.0 || error < 0.0) {
            throw std::runtime_error("friction diffusion must be positive and error nonnegative");
        }
        if (kind == "framework") {
            if (field(table, row, "component_j") != "framework"
                || framework_seen[first->second]) {
                throw std::runtime_error("invalid or duplicate framework friction entry");
            }
            framework_seen[first->second] = true;
            result.framework_D_m2_per_s[first->second] = diffusion;
            result.framework_D_standard_errors[first->second] = error;
        } else if (kind == "exchange") {
            const auto second = indices.find(field(table, row, "component_j"));
            if (second == indices.end() || first->second == second->second) {
                throw std::runtime_error("invalid exchange friction pair");
            }
            const auto pair = std::minmax(first->second, second->second);
            if (!exchange_seen.insert(pair).second) {
                throw std::runtime_error("duplicate exchange friction pair");
            }
            result.exchange_D_m2_per_s[pair.first][pair.second] = diffusion;
            result.exchange_D_m2_per_s[pair.second][pair.first] = diffusion;
            result.exchange_D_standard_errors[pair.first][pair.second] = error;
            result.exchange_D_standard_errors[pair.second][pair.first] = error;
        } else {
            throw std::runtime_error("friction kind must be framework or exchange");
        }
    }
    if (std::find(framework_seen.begin(), framework_seen.end(), false)
        != framework_seen.end()
        || exchange_seen.size() != size * (size - 1) / 2) {
        throw std::runtime_error("friction input must contain every framework and exchange term");
    }
    return result;
}

MixtureDrivingInput read_driving(
    const std::string& path,
    const std::map<std::string, std::size_t>& indices) {
    const CsvTable table = read_table(path, {
        "component_id", "grad_mu_J_per_mol_m", "grad_ln_loading_per_m"});
    MixtureDrivingInput result;
    result.values.assign(indices.size(), std::numeric_limits<double>::quiet_NaN());
    std::optional<MixtureDrivingMode> mode;
    int line = 1;
    for (const auto& row : table.rows) {
        ++line;
        const auto component = indices.find(field(table, row, "component_id"));
        if (component == indices.end() || std::isfinite(result.values[component->second])) {
            throw std::runtime_error("unknown or duplicate driving component");
        }
        const std::optional<double> chemical = optional_number(
            field(table, row, "grad_mu_J_per_mol_m"), "grad_mu_J_per_mol_m", line);
        const std::optional<double> loading = optional_number(
            field(table, row, "grad_ln_loading_per_m"), "grad_ln_loading_per_m", line);
        if (chemical.has_value() == loading.has_value()) {
            throw std::runtime_error("each driving row requires exactly one gradient type");
        }
        const MixtureDrivingMode row_mode = chemical.has_value()
            ? MixtureDrivingMode::ChemicalPotentialGradient
            : MixtureDrivingMode::LogLoadingGradient;
        if (mode.has_value() && *mode != row_mode) {
            throw std::runtime_error("driving gradient type must be consistent across components");
        }
        mode = row_mode;
        result.values[component->second] = chemical.has_value() ? *chemical : *loading;
    }
    if (!mode.has_value()
        || std::find_if(result.values.begin(), result.values.end(), [](double value) {
               return !std::isfinite(value);
           }) != result.values.end()) {
        throw std::runtime_error("driving input must contain every component");
    }
    result.mode = *mode;
    return result;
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

void write_vector(std::ostream& output, const std::vector<double>& values) {
    output << '[';
    for (std::size_t index = 0; index < values.size(); ++index) {
        if (index != 0) output << ',';
        output << values[index];
    }
    output << ']';
}

void write_matrix(std::ostream& output, const DenseMatrix& values) {
    output << '[';
    for (std::size_t row = 0; row < values.size(); ++row) {
        if (row != 0) output << ',';
        write_vector(output, values[row]);
    }
    output << ']';
}

void write_optional(std::ostream& output, const std::optional<double>& value,
                    const std::string& units, const std::string& reason,
                    const std::optional<double>& standard_error = std::nullopt) {
    if (value.has_value()) {
        output << "{\"status\":\"computed\",\"value\":" << *value
               << ",\"units\":";
        json_string(output, units);
        if (standard_error.has_value()) {
            output << ",\"standard_error\":" << *standard_error;
        }
        output << '}';
    } else {
        output << "{\"status\":\"not_computed\",\"reason\":";
        json_string(output, reason);
        output << '}';
    }
}

std::string fidelity_name(FidelityLevel level) {
    switch (level) {
        case FidelityLevel::L0Structure: return "L0";
        case FidelityLevel::L1RigidInfiniteDilution: return "L1";
        case FidelityLevel::L2FlexibleEnsemble: return "L2";
        case FidelityLevel::L3SingleComponentLoading: return "L3";
        case FidelityLevel::L4MixtureTransport: return "L4";
        case FidelityLevel::L5EquilibriumMolecularDynamics: return "L5";
        case FidelityLevel::L6DirectNonequilibriumFlux: return "L6";
    }
    throw std::logic_error("unknown fidelity level");
}

std::string force_field_source_application(const std::string& source_kind) {
    if (source_kind == "simulation") return "required_for_simulation_source";
    if (source_kind == "experiment") return "not_applicable_experimental_source";
    if (source_kind == "synthetic") return "not_applicable_synthetic_source";
    return "inherited_from_fitted_source_provenance";
}

void write_outputs(const Options& options,
                   const MixtureStateInput& state,
                   const MatrixWithUncertainty& gamma,
                   const MaxwellStefanFrictionInput& friction,
                   const std::optional<MatrixWithUncertainty>& onsager,
                   const MixtureTransportResult& result) {
    const std::filesystem::path parent
        = std::filesystem::path(options.output_prefix).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    std::ofstream json(options.output_prefix + "_mixture_transport.json");
    std::ofstream components(options.output_prefix + "_mixture_components.csv");
    std::ofstream flux(options.output_prefix + "_mixture_flux.csv");
    std::ofstream matrices(options.output_prefix + "_mixture_matrices.csv");
    std::ofstream upgrade(options.output_prefix + "_upgrade_decision.json");
    if (!json || !components || !flux || !matrices || !upgrade) {
        throw std::runtime_error("cannot write mixture outputs");
    }
    json << std::setprecision(17);
    components << std::setprecision(17);
    flux << std::setprecision(17);
    matrices << std::setprecision(17);
    json << "{\n  \"schema_version\":1,\n  \"result_type\":\"mixture_transport\",\n"
         << "  \"condition\":{\"temperature_K\":" << state.temperature_K
         << ",\"pressure_Pa\":" << state.pressure_Pa
         << ",\"adsorbent_bulk_density_kg_per_m3\":"
         << state.adsorbent_bulk_density_kg_per_m3 << "},\n  \"component_order\":[";
    for (std::size_t index = 0; index < result.component_order.size(); ++index) {
        if (index != 0) json << ',';
        json_string(json, result.component_order[index]);
    }
    json << "],\n  \"thermodynamic_factor\":"; write_matrix(json, result.thermodynamic_factor);
    json << ",\n  \"thermodynamic_factor_standard_error\":";
    write_matrix(json, gamma.standard_errors);
    json << ",\n  \"framework_D_m2_per_s\":";
    write_vector(json, friction.framework_D_m2_per_s);
    json << ",\n  \"framework_D_standard_error\":";
    write_vector(json, friction.framework_D_standard_errors);
    json << ",\n  \"exchange_D_m2_per_s\":";
    write_matrix(json, friction.exchange_D_m2_per_s);
    json << ",\n  \"exchange_D_standard_error\":";
    write_matrix(json, friction.exchange_D_standard_errors);
    json << ",\n  \"maxwell_stefan_friction_s_per_m2\":";
    write_matrix(json, result.maxwell_stefan_friction_s_per_m2);
    json << ",\n  \"chemical_potential_gradient_J_per_mol_m\":";
    write_vector(json, result.chemical_potential_gradient_J_per_mol_m);
    json << ",\n  \"flux_MS_mol_per_m2_s\":"; write_vector(json, result.flux_MS_mol_per_m2_s);
    json << ",\n  \"flux_MS_standard_error\":";
    write_vector(json, result.flux_MS_standard_error);
    json << ",\n  \"flux_framework_only_mol_per_m2_s\":";
    write_vector(json, result.flux_framework_only_mol_per_m2_s);
    json << ",\n  \"flux_Onsager_mol_per_m2_s\":";
    write_vector(json, result.flux_Onsager_mol_per_m2_s);
    json << ",\n  \"flux_Onsager_standard_error\":";
    write_vector(json, result.flux_Onsager_standard_error);
    json << ",\n  \"Onsager_matrix\":";
    if (onsager.has_value()) write_matrix(json, onsager->values);
    else json << "[]";
    json << ",\n  \"Onsager_standard_error\":";
    if (onsager.has_value()) write_matrix(json, onsager->standard_errors);
    else json << "[]";
    json << ",\n  \"onsager_validation\":{\"supplied\":"
         << (result.onsager_validation.supplied ? "true" : "false")
         << ",\"symmetric\":" << (result.onsager_validation.symmetric ? "true" : "false")
         << ",\"positive_semidefinite\":"
         << (result.onsager_validation.positive_semidefinite ? "true" : "false")
         << ",\"maximum_symmetry_residual\":"
         << result.onsager_validation.maximum_symmetry_residual
         << ",\"minimum_eigenvalue\":" << result.onsager_validation.minimum_eigenvalue
         << ",\"maximum_cross_correlation_fraction\":"
         << result.onsager_validation.maximum_cross_correlation_fraction
         << ",\"eigenvalues\":";
    write_vector(json, result.onsager_validation.eigenvalues); json << "},\n";
    json << "  \"diagnostics\":{\"maximum_competition_suppression\":"
         << result.maximum_competition_suppression
         << ",\"pore_feed_composition_l1\":" << result.pore_feed_composition_l1
         << ",\"cross_friction_flux_fraction\":"
         << result.cross_friction_flux_fraction << "},\n  \"selectivity\":{";
    json << "\"numerator\":"; json_string(json, result.selectivity.numerator_component);
    json << ",\"denominator\":"; json_string(json, result.selectivity.denominator_component);
    json << ",\"alpha_adsorption\":";
    write_optional(json, result.selectivity.alpha_adsorption, "dimensionless",
                   "feed or adsorbed fraction unavailable");
    json << ",\"alpha_diffusion_framework\":";
    write_optional(json, result.selectivity.alpha_diffusion_framework, "dimensionless",
                   "framework mobility unavailable");
    json << ",\"alpha_perm_estimated\":";
    write_optional(json, result.selectivity.alpha_perm_estimated, "dimensionless",
                   "adsorption or framework mobility unavailable");
    json << ",\"alpha_flux_MS\":";
    write_optional(json, result.selectivity.alpha_flux_MS, "dimensionless",
                   "zero or opposed component fluxes",
                   result.selectivity.alpha_flux_MS_standard_error);
    json << ",\"alpha_flux_Onsager\":";
    write_optional(json, result.selectivity.alpha_flux_Onsager, "dimensionless",
                   "valid Onsager flux unavailable",
                   result.selectivity.alpha_flux_Onsager_standard_error);
    json << ",\"sign_stability\":"; json_string(json, result.selectivity.sign_stability);
    json << "},\n  \"upgrade\":{\"current_level\":";
    json_string(json, fidelity_name(result.upgrade.current_level));
    json << ",\"recommended_level\":";
    json_string(json, fidelity_name(result.upgrade.recommended_level));
    json << ",\"upgrade_required\":"
         << (result.upgrade.upgrade_required ? "true" : "false")
         << ",\"triggered_rules\":[";
    for (std::size_t index = 0; index < result.upgrade.triggered_rules.size(); ++index) {
        if (index != 0) json << ',';
        json_string(json, result.upgrade.triggered_rules[index]);
    }
    json << "]},\n  \"assumptions\":[";
    for (std::size_t index = 0; index < result.assumptions.size(); ++index) {
        if (index != 0) json << ',';
        json_string(json, result.assumptions[index]);
    }
    json << "],\n  \"warnings\":[";
    for (std::size_t index = 0; index < result.warnings.size(); ++index) {
        if (index != 0) json << ',';
        json_string(json, result.warnings[index]);
    }
    json << "],\n  \"force_field\":{\"id\":\"UFF+Greathouse/uff-greathouse-v1\","
            "\"mixing_rule\":\"Lorentz-Berthelot\","
            "\"O_carb\":{\"epsilon_over_k_K\":70.5,\"sigma_angstrom\":3.11},"
            "\"C\":{\"epsilon_over_k_K\":47.0,\"sigma_angstrom\":3.74},"
            "\"source_application\":";
    json_string(json, force_field_source_application(options.source_kind));
    json << ",\"charge_version\":"; json_string(json, options.charge_version);
    json << ",\"electrostatics_method\":";
    json_string(json, options.electrostatics_method);
    json << "},\n"
            "  \"provenance\":{\"git_commit\":";
    json_string(json, TUTRAST_GIT_COMMIT);
    json << ",\"source_program\":"; json_string(json, options.source_program);
    json << ",\"source_version\":"; json_string(json, options.source_version);
    json << ",\"source_kind\":"; json_string(json, options.source_kind);
    json << ",\"input_sha256\":{\"state\":"; json_string(json, sha256_file(options.state_file));
    json << ",\"thermodynamic_factor\":"; json_string(json, sha256_file(options.thermodynamic_file));
    json << ",\"friction\":"; json_string(json, sha256_file(options.friction_file));
    json << ",\"driving\":"; json_string(json, sha256_file(options.driving_file));
    if (!options.onsager_file.empty()) {
        json << ",\"onsager\":"; json_string(json, sha256_file(options.onsager_file));
    }
    json << "}}\n}\n";

    components << "component_id,feed_mole_fraction,adsorbed_mole_fraction,"
                  "loading_mol_per_kg,loading_standard_error,pure_loading_mol_per_kg,"
                  "D_framework_m2_per_s,D_framework_standard_error\n";
    flux << "component_id,grad_mu_J_per_mol_m,flux_MS_mol_per_m2_s,"
            "flux_MS_standard_error,flux_framework_only_mol_per_m2_s,"
            "flux_Onsager_mol_per_m2_s,flux_Onsager_standard_error\n";
    for (std::size_t index = 0; index < state.components.size(); ++index) {
        const auto& component = state.components[index];
        components << component.component_id << ',' << component.feed_mole_fraction << ','
                   << component.adsorbed_mole_fraction << ',' << component.loading_mol_per_kg << ',';
        if (component.loading_standard_error.has_value()) {
            components << *component.loading_standard_error;
        } else components << "not_computed";
        components << ',';
        if (component.pure_loading_mol_per_kg.has_value()) {
            components << *component.pure_loading_mol_per_kg;
        } else components << "not_computed";
        components << ',' << friction.framework_D_m2_per_s[index] << ','
                   << friction.framework_D_standard_errors[index] << '\n';
        flux << component.component_id << ','
             << result.chemical_potential_gradient_J_per_mol_m[index] << ','
             << result.flux_MS_mol_per_m2_s[index] << ','
             << result.flux_MS_standard_error[index] << ','
             << result.flux_framework_only_mol_per_m2_s[index] << ',';
        if (result.flux_Onsager_mol_per_m2_s.empty()) {
            flux << "not_computed,not_computed";
        } else {
            flux << result.flux_Onsager_mol_per_m2_s[index] << ','
                 << result.flux_Onsager_standard_error[index];
        }
        flux << '\n';
    }
    matrices << "matrix,row_component,column_component,value,standard_error\n";
    auto matrix_rows = [&](const std::string& name,
                           const DenseMatrix& values,
                           const DenseMatrix& errors) {
        for (std::size_t row = 0; row < values.size(); ++row) {
            for (std::size_t column = 0; column < values.size(); ++column) {
                matrices << name << ',' << result.component_order[row] << ','
                         << result.component_order[column] << ',' << values[row][column]
                         << ',' << errors[row][column] << '\n';
            }
        }
    };
    matrix_rows("thermodynamic_factor", gamma.values, gamma.standard_errors);
    matrix_rows("maxwell_stefan_friction_s_per_m2",
                result.maxwell_stefan_friction_s_per_m2,
                DenseMatrix(result.component_order.size(),
                            std::vector<double>(result.component_order.size(), 0.0)));
    if (onsager.has_value()) matrix_rows("Onsager", onsager->values, onsager->standard_errors);

    upgrade << "{\n  \"schema_version\":1,\n  \"current_level\":";
    json_string(upgrade, fidelity_name(result.upgrade.current_level));
    upgrade << ",\n  \"recommended_level\":";
    json_string(upgrade, fidelity_name(result.upgrade.recommended_level));
    upgrade << ",\n  \"upgrade_required\":"
            << (result.upgrade.upgrade_required ? "true" : "false")
            << ",\n  \"incremental_cost_category\":";
    json_string(upgrade, result.upgrade.incremental_cost_category);
    upgrade << ",\n  \"expected_resolution\":";
    json_string(upgrade, result.upgrade.expected_resolution);
    upgrade << ",\n  \"triggered_rules\":[";
    for (std::size_t index = 0; index < result.upgrade.triggered_rules.size(); ++index) {
        if (index != 0) upgrade << ',';
        json_string(upgrade, result.upgrade.triggered_rules[index]);
    }
    upgrade << "]\n}\n";
    write_mixture_separation_visualization_svg(
        options.output_prefix + "_separation_visualization.svg", result);
    write_upgrade_visualization_svg(
        options.output_prefix + "_upgrade_visualization.svg", result.upgrade);
}

}  // namespace

int run_mixture_command(int argc, char** argv,
                        std::ostream& out, std::ostream& err) {
    try {
        const Options options = parse_options(argc, argv);
        const MixtureStateInput state = read_state(options);
        const auto indices = component_indices(state);
        const MatrixWithUncertainty gamma = read_matrix(
            options.thermodynamic_file, indices, "value");
        const MaxwellStefanFrictionInput friction
            = read_friction(options.friction_file, indices);
        const MixtureDrivingInput driving = read_driving(options.driving_file, indices);
        std::optional<MatrixWithUncertainty> onsager;
        if (!options.onsager_file.empty()) {
            onsager = read_matrix(options.onsager_file, indices, "value");
        }
        const MixtureTransportResult result = analyze_mixture_transport(
            state, gamma, friction, driving, onsager,
            options.numerator, options.denominator,
            options.single_file, options.thresholds);
        write_outputs(options, state, gamma, friction, onsager, result);
        out << "Mixture components=" << state.components.size()
            << ", cross_friction_fraction=" << result.cross_friction_flux_fraction
            << ", upgrade=" << fidelity_name(result.upgrade.recommended_level)
            << ", sign_stability=" << result.selectivity.sign_stability << '\n';
        for (const std::string& warning : result.warnings) {
            out << "Warning: " << warning << '\n';
        }
        return 0;
    } catch (const std::exception& error) {
        err << "Error: " << error.what() << '\n';
        return 2;
    }
}
