#include "adsorption_analysis.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>

namespace {

std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ',')) fields.push_back(field);
    if (!line.empty() && line.back() == ',') fields.emplace_back();
    return fields;
}

double required_number(const std::string& text, const std::string& field, int line) {
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value)) {
        throw std::runtime_error("isotherm line " + std::to_string(line)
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
    return required_number(text, field, line);
}

void require_nonnegative(const std::optional<double>& value,
                         const std::string& field,
                         int line) {
    if (value.has_value() && *value < 0.0) {
        throw std::runtime_error("isotherm line " + std::to_string(line)
                                 + " has negative " + field);
    }
}

double relative_product_error(double left, double left_error,
                              double right, double right_error) {
    double relative_squared = 0.0;
    if (left != 0.0) relative_squared += std::pow(left_error / left, 2);
    if (right != 0.0) relative_squared += std::pow(right_error / right, 2);
    return std::abs(left * right) * std::sqrt(relative_squared);
}

}  // namespace

AdsorptionImport read_single_component_isotherm_csv(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open isotherm CSV: " + path);
    std::string line;
    if (!std::getline(file, line)) throw std::runtime_error("isotherm CSV is empty");
    const std::vector<std::string> names = split_csv(line);
    std::map<std::string, std::size_t> columns;
    for (std::size_t index = 0; index < names.size(); ++index) {
        if (!columns.emplace(names[index], index).second) {
            throw std::runtime_error("duplicate isotherm column: " + names[index]);
        }
    }
    const std::vector<std::string> required = {
        "pressure_Pa", "fugacity_Pa", "loading_mol_per_kg",
        "loading_standard_error", "heat_kJ_per_mol", "occupancy_fraction"};
    for (const std::string& name : required) {
        if (columns.count(name) == 0) {
            throw std::runtime_error("isotherm CSV missing column: " + name);
        }
    }

    AdsorptionImport result;
    int line_number = 1;
    while (std::getline(file, line)) {
        ++line_number;
        if (line.empty()) continue;
        const std::vector<std::string> fields = split_csv(line);
        if (fields.size() != names.size()) {
            throw std::runtime_error("isotherm field-count mismatch at line "
                                     + std::to_string(line_number));
        }
        auto field = [&](const std::string& name) -> const std::string& {
            return fields[columns.at(name)];
        };
        AdsorptionPointInput point;
        point.pressure_Pa = required_number(field("pressure_Pa"), "pressure_Pa", line_number);
        point.fugacity_Pa = required_number(field("fugacity_Pa"), "fugacity_Pa", line_number);
        point.loading_mol_per_kg = required_number(
            field("loading_mol_per_kg"), "loading_mol_per_kg", line_number);
        point.loading_standard_error = optional_number(
            field("loading_standard_error"), "loading_standard_error", line_number);
        point.heat_kJ_per_mol = optional_number(
            field("heat_kJ_per_mol"), "heat_kJ_per_mol", line_number);
        point.occupancy_fraction = optional_number(
            field("occupancy_fraction"), "occupancy_fraction", line_number);
        if (point.pressure_Pa < 0.0 || point.fugacity_Pa < 0.0
            || point.loading_mol_per_kg < 0.0) {
            throw std::runtime_error("isotherm line " + std::to_string(line_number)
                                     + " contains a negative physical quantity");
        }
        require_nonnegative(point.loading_standard_error, "loading_standard_error", line_number);
        if (point.occupancy_fraction.has_value()
            && (*point.occupancy_fraction < 0.0 || *point.occupancy_fraction > 1.0)) {
            throw std::runtime_error("isotherm line " + std::to_string(line_number)
                                     + " occupancy_fraction must lie in [0,1]");
        }
        result.points.push_back(std::move(point));
    }
    if (result.points.empty()) throw std::runtime_error("isotherm CSV has no data rows");
    return result;
}

std::string loading_correction_model_name(LoadingCorrectionModel model) {
    switch (model) {
        case LoadingCorrectionModel::None: return "none";
        case LoadingCorrectionModel::AvailableSite: return "available_site";
        case LoadingCorrectionModel::ExponentialBarrier: return "exponential_barrier";
        case LoadingCorrectionModel::LatticeGasMeanField: return "lattice_gas_mean_field";
    }
    throw std::logic_error("unknown loading correction model");
}

LoadingCorrectionModel parse_loading_correction_model(const std::string& name) {
    if (name == "none") return LoadingCorrectionModel::None;
    if (name == "available-site" || name == "available_site") {
        return LoadingCorrectionModel::AvailableSite;
    }
    if (name == "exponential-barrier" || name == "exponential_barrier") {
        return LoadingCorrectionModel::ExponentialBarrier;
    }
    if (name == "lattice-gas-mean-field" || name == "lattice_gas_mean_field") {
        return LoadingCorrectionModel::LatticeGasMeanField;
    }
    throw std::invalid_argument("unknown loading correction model: " + name);
}

std::string adsorption_loading_basis_name(AdsorptionLoadingBasis basis) {
    switch (basis) {
        case AdsorptionLoadingBasis::Absolute: return "absolute";
        case AdsorptionLoadingBasis::SurfaceExcess: return "surface_excess";
        case AdsorptionLoadingBasis::Net: return "net";
        case AdsorptionLoadingBasis::Unknown: return "unknown";
    }
    throw std::logic_error("unknown adsorption loading basis");
}

AdsorptionLoadingBasis parse_adsorption_loading_basis(const std::string& name) {
    if (name == "absolute") return AdsorptionLoadingBasis::Absolute;
    if (name == "surface-excess" || name == "surface_excess") {
        return AdsorptionLoadingBasis::SurfaceExcess;
    }
    if (name == "net") return AdsorptionLoadingBasis::Net;
    if (name == "unknown") return AdsorptionLoadingBasis::Unknown;
    throw std::invalid_argument("unknown adsorption loading basis: " + name);
}

AdsorptionAnalysisResult analyze_single_component_isotherm(
    const AdsorptionImport& imported,
    double temperature_K,
    const LoadingCorrectionOptions& correction) {
    if (!std::isfinite(temperature_K) || temperature_K <= 0.0) {
        throw std::invalid_argument("temperature must be finite and positive");
    }
    if (imported.points.empty()) throw std::invalid_argument("isotherm has no points");
    auto nonnegative_optional = [](const std::optional<double>& value) {
        return !value.has_value() || (std::isfinite(*value) && *value >= 0.0);
    };
    if (!nonnegative_optional(correction.D_self_infinite_m2_per_s)
        || !nonnegative_optional(correction.D_self_infinite_standard_error)
        || !nonnegative_optional(correction.D_collective_m2_per_s)
        || !nonnegative_optional(correction.D_collective_standard_error)
        || !std::isfinite(correction.barrier_coefficient_kJ_per_mol)
        || correction.barrier_coefficient_kJ_per_mol < 0.0) {
        throw std::invalid_argument("diffusion inputs and uncertainties must be nonnegative");
    }
    if (correction.D_self_infinite_standard_error.has_value()
        && !correction.D_self_infinite_m2_per_s.has_value()) {
        throw std::invalid_argument("D_self_infinite uncertainty requires D_self_infinite");
    }
    if (correction.D_collective_standard_error.has_value()
        && !correction.D_collective_m2_per_s.has_value()) {
        throw std::invalid_argument("D_collective uncertainty requires D_collective");
    }
    if (correction.model != LoadingCorrectionModel::None
        && !correction.D_self_infinite_m2_per_s.has_value()) {
        throw std::invalid_argument("loading correction requires D_self_infinite");
    }

    AdsorptionAnalysisResult result;
    result.adapter_id = imported.adapter_id;
    result.loading_basis = imported.loading_basis;
    result.temperature_K = temperature_K;
    result.points.reserve(imported.points.size());
    for (std::size_t index = 0; index < imported.points.size(); ++index) {
        const auto& point = imported.points[index];
        if (index > 0 && point.pressure_Pa <= imported.points[index - 1].pressure_Pa) {
            throw std::invalid_argument("isotherm pressure must be strictly increasing");
        }
        if (index > 0 && point.fugacity_Pa < imported.points[index - 1].fugacity_Pa) {
            throw std::invalid_argument("isotherm fugacity must be nondecreasing");
        }
        if (index > 0 && point.loading_mol_per_kg < imported.points[index - 1].loading_mol_per_kg
            && std::find(result.warnings.begin(), result.warnings.end(),
                         "loading_decreases_with_pressure") == result.warnings.end()) {
            result.warnings.push_back("loading_decreases_with_pressure");
        }
        AdsorptionPointResult output;
        output.input = point;
        result.points.push_back(std::move(output));
    }

    if (imported.loading_basis == AdsorptionLoadingBasis::Absolute) {
        for (const auto& point : imported.points) {
            if (point.fugacity_Pa > 0.0 && point.loading_mol_per_kg > 0.0) {
                result.Henry_mol_per_kg_Pa = point.loading_mol_per_kg / point.fugacity_Pa;
                if (point.loading_standard_error.has_value()) {
                    result.Henry_standard_error
                        = *point.loading_standard_error / point.fugacity_Pa;
                }
                result.assumptions.push_back(
                    "Henry coefficient estimated from lowest positive-fugacity point");
                break;
            }
        }
        if (!result.Henry_mol_per_kg_Pa.has_value()) {
            result.warnings.push_back("Henry_coefficient_not_computable");
        }
    } else {
        result.warnings.push_back(
            "Henry_coefficient_requires_absolute_loading_or_an_explicit_conversion");
    }

    const bool thermodynamic_factor_allowed
        = imported.loading_basis == AdsorptionLoadingBasis::Absolute;
    if (!thermodynamic_factor_allowed) {
        result.warnings.push_back(
            "thermodynamic_factor_requires_absolute_loading_or_an_explicit_conversion");
    }
    for (std::size_t index = 0; index < imported.points.size(); ++index) {
        const std::size_t left = index == 0 ? 0 : index - 1;
        const std::size_t right = index + 1 < imported.points.size() ? index + 1 : index;
        const auto& low = imported.points[left];
        const auto& high = imported.points[right];
        if (thermodynamic_factor_allowed && left != right
            && low.fugacity_Pa > 0.0 && high.fugacity_Pa > 0.0
            && low.loading_mol_per_kg > 0.0 && high.loading_mol_per_kg > 0.0) {
            const double delta_log_loading = std::log(high.loading_mol_per_kg)
                                           - std::log(low.loading_mol_per_kg);
            if (delta_log_loading > 1.0e-14) {
                const double delta_log_fugacity = std::log(high.fugacity_Pa)
                                                - std::log(low.fugacity_Pa);
                result.points[index].thermodynamic_factor =
                    delta_log_fugacity / delta_log_loading;
                if (low.loading_standard_error.has_value()
                    && high.loading_standard_error.has_value()) {
                    const double denominator_error = std::hypot(
                        *low.loading_standard_error / low.loading_mol_per_kg,
                        *high.loading_standard_error / high.loading_mol_per_kg);
                    result.points[index].thermodynamic_factor_standard_error =
                        std::abs(delta_log_fugacity) * denominator_error
                        / (delta_log_loading * delta_log_loading);
                }
            }
        }

        auto& output = result.points[index];
        if (correction.D_collective_m2_per_s.has_value()) {
            output.D_collective_m2_per_s = correction.D_collective_m2_per_s;
            output.D_collective_standard_error = correction.D_collective_standard_error;
            if (output.thermodynamic_factor.has_value()) {
                output.D_transport_m2_per_s = *correction.D_collective_m2_per_s
                                            * *output.thermodynamic_factor;
                if (correction.D_collective_standard_error.has_value()
                    && output.thermodynamic_factor_standard_error.has_value()) {
                    output.D_transport_standard_error = relative_product_error(
                        *correction.D_collective_m2_per_s,
                        *correction.D_collective_standard_error,
                        *output.thermodynamic_factor,
                        *output.thermodynamic_factor_standard_error);
                }
            }
        }
        if (correction.model == LoadingCorrectionModel::None) continue;
        if (!output.input.occupancy_fraction.has_value()) {
            result.warnings.push_back("loading_correction_missing_occupancy_at_row_"
                                      + std::to_string(index));
            continue;
        }
        const double occupancy = *output.input.occupancy_fraction;
        double multiplier = 1.0;
        if (correction.model == LoadingCorrectionModel::AvailableSite) {
            multiplier = 1.0 - occupancy;
        } else {
            constexpr double gas_constant_kJ_per_mol_K = 0.00831446261815324;
            multiplier = std::exp(-correction.barrier_coefficient_kJ_per_mol * occupancy
                                  / (gas_constant_kJ_per_mol_K * temperature_K));
            if (correction.model == LoadingCorrectionModel::LatticeGasMeanField) {
                multiplier *= 1.0 - occupancy;
            }
        }
        output.D_self_loading_m2_per_s = *correction.D_self_infinite_m2_per_s * multiplier;
        if (correction.D_self_infinite_standard_error.has_value()) {
            output.D_self_loading_standard_error =
                *correction.D_self_infinite_standard_error * multiplier;
        }
    }

    if (thermodynamic_factor_allowed) {
        result.assumptions.push_back(
            "thermodynamic factor is d(ln fugacity)/d(ln loading) by local log secants");
    }
    if (correction.model == LoadingCorrectionModel::AvailableSite) {
        result.assumptions.push_back("D_self_loading = D_self_infinite * (1 - occupancy)");
    } else if (correction.model == LoadingCorrectionModel::ExponentialBarrier) {
        result.assumptions.push_back("D_self_loading uses an occupancy-linear barrier increment");
    } else if (correction.model == LoadingCorrectionModel::LatticeGasMeanField) {
        result.assumptions.push_back(
            "mean-field lattice-gas D_self_loading uses vacancy availability and an occupancy-linear interaction barrier");
    }
    if (correction.D_collective_m2_per_s.has_value()) {
        result.assumptions.push_back("D_transport = D_collective * thermodynamic_factor");
    } else {
        result.warnings.push_back("D_transport_not_computed_without_collective_diffusion");
    }
    return result;
}
