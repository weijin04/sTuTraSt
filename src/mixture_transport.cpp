#include "mixture_transport.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {

constexpr double gas_constant_J_per_mol_K = 8.31446261815324;

void require_square(const DenseMatrix& matrix, std::size_t size,
                    const std::string& name) {
    if (matrix.size() != size) {
        throw std::invalid_argument(name + " row count does not match components");
    }
    for (const auto& row : matrix) {
        if (row.size() != size) {
            throw std::invalid_argument(name + " must be square in component order");
        }
        for (double value : row) {
            if (!std::isfinite(value)) {
                throw std::invalid_argument(name + " contains a non-finite value");
            }
        }
    }
}

double vector_norm(const std::vector<double>& values) {
    double squared = 0.0;
    for (double value : values) squared += value * value;
    return std::sqrt(squared);
}

std::vector<double> matrix_vector(const DenseMatrix& matrix,
                                  const std::vector<double>& vector) {
    std::vector<double> result(matrix.size(), 0.0);
    for (std::size_t row = 0; row < matrix.size(); ++row) {
        for (std::size_t column = 0; column < vector.size(); ++column) {
            result[row] += matrix[row][column] * vector[column];
        }
    }
    return result;
}

std::vector<double> solve_linear(DenseMatrix matrix, std::vector<double> rhs) {
    const std::size_t size = matrix.size();
    for (std::size_t pivot = 0; pivot < size; ++pivot) {
        std::size_t best = pivot;
        for (std::size_t row = pivot + 1; row < size; ++row) {
            if (std::abs(matrix[row][pivot]) > std::abs(matrix[best][pivot])) best = row;
        }
        double scale = 0.0;
        for (std::size_t column = pivot; column < size; ++column) {
            scale = std::max(scale, std::abs(matrix[best][column]));
        }
        if (std::abs(matrix[best][pivot])
            <= 1.0e-14 * std::max(scale, 1.0e-300)) {
            throw std::runtime_error("mixture friction matrix is singular");
        }
        if (best != pivot) {
            std::swap(matrix[best], matrix[pivot]);
            std::swap(rhs[best], rhs[pivot]);
        }
        for (std::size_t row = pivot + 1; row < size; ++row) {
            const double factor = matrix[row][pivot] / matrix[pivot][pivot];
            matrix[row][pivot] = 0.0;
            for (std::size_t column = pivot + 1; column < size; ++column) {
                matrix[row][column] -= factor * matrix[pivot][column];
            }
            rhs[row] -= factor * rhs[pivot];
        }
    }
    std::vector<double> solution(size, 0.0);
    for (std::size_t reverse = 0; reverse < size; ++reverse) {
        const std::size_t row = size - 1 - reverse;
        double value = rhs[row];
        for (std::size_t column = row + 1; column < size; ++column) {
            value -= matrix[row][column] * solution[column];
        }
        solution[row] = value / matrix[row][row];
    }
    return solution;
}

std::vector<double> symmetric_eigenvalues(DenseMatrix matrix) {
    const std::size_t size = matrix.size();
    double matrix_scale = 0.0;
    for (const auto& row : matrix) {
        for (double value : row) matrix_scale = std::max(matrix_scale, std::abs(value));
    }
    for (std::size_t iteration = 0; iteration < 50 * size * size; ++iteration) {
        std::size_t row_max = 0;
        std::size_t column_max = size > 1 ? 1 : 0;
        double maximum = 0.0;
        for (std::size_t row = 0; row < size; ++row) {
            for (std::size_t column = row + 1; column < size; ++column) {
                if (std::abs(matrix[row][column]) > maximum) {
                    maximum = std::abs(matrix[row][column]);
                    row_max = row;
                    column_max = column;
                }
            }
        }
        if (maximum <= 1.0e-14 * std::max(matrix_scale, 1.0e-300)) break;
        const double difference = matrix[column_max][column_max]
                                - matrix[row_max][row_max];
        const double angle = 0.5 * std::atan2(2.0 * matrix[row_max][column_max],
                                             difference);
        const double cosine = std::cos(angle);
        const double sine = std::sin(angle);
        for (std::size_t index = 0; index < size; ++index) {
            if (index == row_max || index == column_max) continue;
            const double left = matrix[index][row_max];
            const double right = matrix[index][column_max];
            matrix[index][row_max] = matrix[row_max][index] = cosine * left - sine * right;
            matrix[index][column_max] = matrix[column_max][index]
                = sine * left + cosine * right;
        }
        const double aa = matrix[row_max][row_max];
        const double bb = matrix[column_max][column_max];
        const double ab = matrix[row_max][column_max];
        matrix[row_max][row_max] = cosine * cosine * aa
                                 - 2.0 * sine * cosine * ab + sine * sine * bb;
        matrix[column_max][column_max] = sine * sine * aa
                                      + 2.0 * sine * cosine * ab + cosine * cosine * bb;
        matrix[row_max][column_max] = matrix[column_max][row_max] = 0.0;
    }
    std::vector<double> eigenvalues(size);
    for (std::size_t index = 0; index < size; ++index) {
        eigenvalues[index] = matrix[index][index];
    }
    std::sort(eigenvalues.begin(), eigenvalues.end());
    return eigenvalues;
}

OnsagerValidation validate_onsager(const DenseMatrix& matrix,
                                   double relative_tolerance) {
    OnsagerValidation result;
    result.supplied = true;
    result.symmetric = true;
    const std::size_t size = matrix.size();
    DenseMatrix symmetric = matrix;
    double maximum_scale = 0.0;
    for (std::size_t row = 0; row < size; ++row) {
        maximum_scale = std::max(maximum_scale, std::abs(matrix[row][row]));
        for (std::size_t column = row + 1; column < size; ++column) {
            const double residual = std::abs(matrix[row][column] - matrix[column][row]);
            result.maximum_symmetry_residual
                = std::max(result.maximum_symmetry_residual, residual);
            maximum_scale = std::max({maximum_scale, std::abs(matrix[row][column]),
                                      std::abs(matrix[column][row])});
            symmetric[row][column] = symmetric[column][row]
                = 0.5 * (matrix[row][column] + matrix[column][row]);
        }
    }
    result.symmetric = result.maximum_symmetry_residual
        <= relative_tolerance * std::max(maximum_scale, 1.0e-300);
    result.eigenvalues = symmetric_eigenvalues(symmetric);
    result.minimum_eigenvalue = result.eigenvalues.front();
    const double eigen_scale = std::max(std::abs(result.eigenvalues.back()), 1.0e-300);
    result.positive_semidefinite
        = result.minimum_eigenvalue >= -relative_tolerance * eigen_scale;
    for (std::size_t row = 0; row < size; ++row) {
        for (std::size_t column = row + 1; column < size; ++column) {
            const double denominator = std::sqrt(std::max(
                0.0, symmetric[row][row] * symmetric[column][column]));
            if (denominator > 0.0) {
                result.maximum_cross_correlation_fraction = std::max(
                    result.maximum_cross_correlation_fraction,
                    std::abs(symmetric[row][column]) / denominator);
            }
        }
    }
    return result;
}

std::optional<double> selectivity(const std::vector<double>& flux,
                                  std::size_t numerator,
                                  std::size_t denominator,
                                  double feed_numerator,
                                  double feed_denominator) {
    if (flux.size() <= std::max(numerator, denominator)
        || feed_numerator <= 0.0 || feed_denominator <= 0.0
        || flux[denominator] == 0.0
        || flux[numerator] * flux[denominator] <= 0.0) {
        return std::nullopt;
    }
    return (flux[numerator] / flux[denominator])
         / (feed_numerator / feed_denominator);
}

std::optional<double> selectivity_standard_error(
    const std::optional<double>& alpha,
    const std::vector<double>& flux,
    const std::vector<double>& flux_standard_error,
    std::size_t numerator,
    std::size_t denominator) {
    if (!alpha.has_value() || flux_standard_error.size() != flux.size()
        || flux[numerator] == 0.0 || flux[denominator] == 0.0) {
        return std::nullopt;
    }
    return std::abs(*alpha) * std::hypot(
        flux_standard_error[numerator] / flux[numerator],
        flux_standard_error[denominator] / flux[denominator]);
}

DenseMatrix build_ms_friction(const MixtureStateInput& state,
                              const MaxwellStefanFrictionInput& friction,
                              bool include_exchange,
                              double relative_tolerance) {
    const std::size_t size = state.components.size();
    DenseMatrix matrix(size, std::vector<double>(size, 0.0));
    for (std::size_t row = 0; row < size; ++row) {
        const double x_row = state.components[row].adsorbed_mole_fraction;
        matrix[row][row] = x_row / friction.framework_D_m2_per_s[row];
    }
    if (!include_exchange) return matrix;
    for (std::size_t row = 0; row < size; ++row) {
        const double x_row = state.components[row].adsorbed_mole_fraction;
        for (std::size_t column = row + 1; column < size; ++column) {
            const double forward = friction.exchange_D_m2_per_s[row][column];
            const double reverse = friction.exchange_D_m2_per_s[column][row];
            const double scale = std::max({std::abs(forward), std::abs(reverse), 1.0e-300});
            if (forward <= 0.0 || reverse <= 0.0
                || std::abs(forward - reverse) > relative_tolerance * scale) {
                throw std::invalid_argument(
                    "exchange Maxwell-Stefan coefficients must be positive and symmetric");
            }
            const double exchange = 0.5 * (forward + reverse);
            const double coupling = x_row
                * state.components[column].adsorbed_mole_fraction / exchange;
            matrix[row][row] += coupling;
            matrix[column][column] += coupling;
            matrix[row][column] = matrix[column][row] = -coupling;
        }
    }
    return matrix;
}

std::vector<double> compute_ms_flux(const MixtureStateInput& state,
                                    const DenseMatrix& friction_matrix,
                                    const std::vector<double>& chemical_gradient) {
    const std::size_t size = state.components.size();
    const double RT = gas_constant_J_per_mol_K * state.temperature_K;
    std::vector<double> rhs(size, 0.0);
    double total_loading = 0.0;
    for (const auto& component : state.components) {
        total_loading += component.loading_mol_per_kg;
    }
    for (std::size_t index = 0; index < size; ++index) {
        rhs[index] = -state.components[index].adsorbed_mole_fraction
                   * chemical_gradient[index] / RT;
    }
    const std::vector<double> velocity = solve_linear(friction_matrix, rhs);
    const double concentration = total_loading * state.adsorbent_bulk_density_kg_per_m3;
    std::vector<double> flux(size, 0.0);
    for (std::size_t index = 0; index < size; ++index) {
        flux[index] = concentration * state.components[index].adsorbed_mole_fraction
                    * velocity[index];
    }
    return flux;
}

void accumulate_variance(std::vector<double>& variance,
                         const std::vector<double>& plus,
                         const std::vector<double>& minus,
                         double requested_sigma,
                         double applied_delta) {
    const double scale = requested_sigma / (2.0 * applied_delta);
    for (std::size_t index = 0; index < variance.size(); ++index) {
        const double effect = (plus[index] - minus[index]) * scale;
        variance[index] += effect * effect;
    }
}

}  // namespace

MixtureTransportResult analyze_mixture_transport(
    const MixtureStateInput& state,
    const MatrixWithUncertainty& thermodynamic_factor,
    const MaxwellStefanFrictionInput& friction,
    const MixtureDrivingInput& driving,
    const std::optional<MatrixWithUncertainty>& onsager,
    const std::string& selectivity_numerator,
    const std::string& selectivity_denominator,
    bool single_file_or_shared_bottleneck,
    const MixtureThresholds& thresholds) {
    const std::size_t size = state.components.size();
    if (size < 2) throw std::invalid_argument("mixture requires at least two components");
    if (!std::isfinite(state.temperature_K) || state.temperature_K <= 0.0
        || !std::isfinite(state.pressure_Pa) || state.pressure_Pa < 0.0
        || !std::isfinite(state.adsorbent_bulk_density_kg_per_m3)
        || state.adsorbent_bulk_density_kg_per_m3 <= 0.0) {
        throw std::invalid_argument("mixture temperature, pressure, and bulk density are invalid");
    }
    if (driving.values.size() != size) {
        throw std::invalid_argument("mixture driving vector size does not match components");
    }
    require_square(thermodynamic_factor.values, size, "thermodynamic factor");
    require_square(thermodynamic_factor.standard_errors, size,
                   "thermodynamic factor uncertainty");
    if (friction.framework_D_m2_per_s.size() != size
        || friction.framework_D_standard_errors.size() != size) {
        throw std::invalid_argument("framework Maxwell-Stefan input size mismatch");
    }
    require_square(friction.exchange_D_m2_per_s, size, "exchange Maxwell-Stefan matrix");
    require_square(friction.exchange_D_standard_errors, size,
                   "exchange Maxwell-Stefan uncertainty");
    for (std::size_t row = 0; row < size; ++row) {
        if (!std::isfinite(friction.framework_D_standard_errors[row])
            || friction.framework_D_standard_errors[row] < 0.0) {
            throw std::invalid_argument("framework diffusion uncertainty must be nonnegative");
        }
        for (std::size_t column = 0; column < size; ++column) {
            if (thermodynamic_factor.standard_errors[row][column] < 0.0
                || friction.exchange_D_standard_errors[row][column] < 0.0) {
                throw std::invalid_argument("mixture matrix uncertainties must be nonnegative");
            }
        }
    }

    MixtureTransportResult result;
    result.thermodynamic_factor = thermodynamic_factor.values;
    double feed_sum = 0.0;
    double adsorbed_sum = 0.0;
    double total_loading = 0.0;
    std::size_t numerator = size;
    std::size_t denominator = size;
    for (std::size_t index = 0; index < size; ++index) {
        const auto& component = state.components[index];
        if (component.component_id.empty() || component.feed_mole_fraction <= 0.0
            || component.adsorbed_mole_fraction <= 0.0
            || component.loading_mol_per_kg <= 0.0
            || !std::isfinite(component.feed_mole_fraction)
            || !std::isfinite(component.adsorbed_mole_fraction)
            || !std::isfinite(component.loading_mol_per_kg)
            || (component.loading_standard_error.has_value()
                && (!std::isfinite(*component.loading_standard_error)
                    || *component.loading_standard_error < 0.0))
            || (component.pure_loading_mol_per_kg.has_value()
                && (!std::isfinite(*component.pure_loading_mol_per_kg)
                    || *component.pure_loading_mol_per_kg <= 0.0))) {
            throw std::invalid_argument("invalid mixture component state");
        }
        if (std::find(result.component_order.begin(), result.component_order.end(),
                      component.component_id) != result.component_order.end()) {
            throw std::invalid_argument("duplicate mixture component: "
                                        + component.component_id);
        }
        result.component_order.push_back(component.component_id);
        if (component.component_id == selectivity_numerator) numerator = index;
        if (component.component_id == selectivity_denominator) denominator = index;
        feed_sum += component.feed_mole_fraction;
        adsorbed_sum += component.adsorbed_mole_fraction;
        total_loading += component.loading_mol_per_kg;
        result.pore_feed_composition_l1 += std::abs(
            component.adsorbed_mole_fraction - component.feed_mole_fraction);
        if (component.pure_loading_mol_per_kg.has_value()
            && *component.pure_loading_mol_per_kg > 0.0) {
            result.maximum_competition_suppression = std::max(
                result.maximum_competition_suppression,
                1.0 - component.loading_mol_per_kg
                    / *component.pure_loading_mol_per_kg);
        }
    }
    if (numerator == size || denominator == size || numerator == denominator) {
        throw std::invalid_argument("selectivity pair must name two distinct components");
    }
    if (std::abs(feed_sum - 1.0) > 1.0e-8
        || std::abs(adsorbed_sum - 1.0) > 1.0e-8 || total_loading <= 0.0) {
        throw std::invalid_argument(
            "feed and adsorbed fractions must each sum to one and loading must be positive");
    }
    for (std::size_t index = 0; index < size; ++index) {
        const double loading_fraction
            = state.components[index].loading_mol_per_kg / total_loading;
        if (std::abs(loading_fraction - state.components[index].adsorbed_mole_fraction)
            > 1.0e-6) {
            throw std::invalid_argument(
                "adsorbed fractions are inconsistent with component loadings");
        }
        if (!std::isfinite(friction.framework_D_m2_per_s[index])
            || friction.framework_D_m2_per_s[index] <= 0.0) {
            throw std::invalid_argument("framework Maxwell-Stefan coefficients must be positive");
        }
    }

    result.chemical_potential_gradient_J_per_mol_m = driving.values;
    if (driving.mode == MixtureDrivingMode::LogLoadingGradient) {
        result.chemical_potential_gradient_J_per_mol_m
            = matrix_vector(thermodynamic_factor.values, driving.values);
        const double RT = gas_constant_J_per_mol_K * state.temperature_K;
        for (double& value : result.chemical_potential_gradient_J_per_mol_m) value *= RT;
        result.assumptions.push_back(
            "grad_mu = R T thermodynamic_factor grad_ln_loading");
    } else {
        result.assumptions.push_back("chemical-potential gradient supplied directly");
    }

    result.maxwell_stefan_friction_s_per_m2 = build_ms_friction(
        state, friction, true, thresholds.matrix_relative_tolerance);
    const DenseMatrix framework_only = build_ms_friction(
        state, friction, false, thresholds.matrix_relative_tolerance);
    result.flux_MS_mol_per_m2_s = compute_ms_flux(
        state, result.maxwell_stefan_friction_s_per_m2,
        result.chemical_potential_gradient_J_per_mol_m);
    result.flux_framework_only_mol_per_m2_s = compute_ms_flux(
        state, framework_only, result.chemical_potential_gradient_J_per_mol_m);
    std::vector<double> flux_difference(size);
    for (std::size_t index = 0; index < size; ++index) {
        flux_difference[index] = result.flux_MS_mol_per_m2_s[index]
                               - result.flux_framework_only_mol_per_m2_s[index];
    }
    result.cross_friction_flux_fraction = vector_norm(flux_difference)
        / std::max(vector_norm(result.flux_framework_only_mol_per_m2_s), 1.0e-300);
    result.assumptions.push_back(
        "Maxwell-Stefan friction uses adsorbed fractions, framework drag, and all pair exchange terms");

    std::vector<double> ms_variance(size, 0.0);
    for (std::size_t parameter = 0; parameter < size; ++parameter) {
        const double sigma = friction.framework_D_standard_errors[parameter];
        const double center = friction.framework_D_m2_per_s[parameter];
        const double delta = std::min(sigma, 0.49 * center);
        if (delta <= 0.0) continue;
        MaxwellStefanFrictionInput plus = friction;
        MaxwellStefanFrictionInput minus = friction;
        plus.framework_D_m2_per_s[parameter] += delta;
        minus.framework_D_m2_per_s[parameter] -= delta;
        accumulate_variance(
            ms_variance,
            compute_ms_flux(state, build_ms_friction(
                state, plus, true, thresholds.matrix_relative_tolerance),
                result.chemical_potential_gradient_J_per_mol_m),
            compute_ms_flux(state, build_ms_friction(
                state, minus, true, thresholds.matrix_relative_tolerance),
                result.chemical_potential_gradient_J_per_mol_m),
            sigma, delta);
    }
    for (std::size_t row = 0; row < size; ++row) {
        for (std::size_t column = row + 1; column < size; ++column) {
            const double sigma = 0.5 * (
                friction.exchange_D_standard_errors[row][column]
                + friction.exchange_D_standard_errors[column][row]);
            const double center = friction.exchange_D_m2_per_s[row][column];
            const double delta = std::min(sigma, 0.49 * center);
            if (delta <= 0.0) continue;
            MaxwellStefanFrictionInput plus = friction;
            MaxwellStefanFrictionInput minus = friction;
            plus.exchange_D_m2_per_s[row][column] += delta;
            plus.exchange_D_m2_per_s[column][row] += delta;
            minus.exchange_D_m2_per_s[row][column] -= delta;
            minus.exchange_D_m2_per_s[column][row] -= delta;
            accumulate_variance(
                ms_variance,
                compute_ms_flux(state, build_ms_friction(
                    state, plus, true, thresholds.matrix_relative_tolerance),
                    result.chemical_potential_gradient_J_per_mol_m),
                compute_ms_flux(state, build_ms_friction(
                    state, minus, true, thresholds.matrix_relative_tolerance),
                    result.chemical_potential_gradient_J_per_mol_m),
                sigma, delta);
        }
    }
    if (driving.mode == MixtureDrivingMode::LogLoadingGradient) {
        const double RT = gas_constant_J_per_mol_K * state.temperature_K;
        for (std::size_t row = 0; row < size; ++row) {
            for (std::size_t column = 0; column < size; ++column) {
                const double sigma = thermodynamic_factor.standard_errors[row][column];
                if (sigma <= 0.0) continue;
                std::vector<double> plus_gradient
                    = result.chemical_potential_gradient_J_per_mol_m;
                std::vector<double> minus_gradient = plus_gradient;
                const double effect = RT * sigma * driving.values[column];
                plus_gradient[row] += effect;
                minus_gradient[row] -= effect;
                accumulate_variance(
                    ms_variance,
                    compute_ms_flux(state, result.maxwell_stefan_friction_s_per_m2,
                                    plus_gradient),
                    compute_ms_flux(state, result.maxwell_stefan_friction_s_per_m2,
                                    minus_gradient),
                    sigma, sigma);
            }
        }
    }
    for (const auto& component : state.components) {
        if (!component.loading_standard_error.has_value()) continue;
        const double relative = *component.loading_standard_error / total_loading;
        for (std::size_t index = 0; index < size; ++index) {
            const double effect = result.flux_MS_mol_per_m2_s[index] * relative;
            ms_variance[index] += effect * effect;
        }
    }
    result.flux_MS_standard_error.resize(size);
    for (std::size_t index = 0; index < size; ++index) {
        result.flux_MS_standard_error[index] = std::sqrt(ms_variance[index]);
    }
    result.assumptions.push_back(
        "flux standard errors use independent-input first-order finite differences");

    if (onsager.has_value()) {
        require_square(onsager->values, size, "Onsager matrix");
        require_square(onsager->standard_errors, size, "Onsager uncertainty");
        result.onsager_validation = validate_onsager(
            onsager->values, thresholds.matrix_relative_tolerance);
        if (result.onsager_validation.symmetric
            && result.onsager_validation.positive_semidefinite) {
            result.flux_Onsager_mol_per_m2_s = matrix_vector(
                onsager->values, result.chemical_potential_gradient_J_per_mol_m);
            for (double& value : result.flux_Onsager_mol_per_m2_s) value = -value;
            std::vector<double> variance(size, 0.0);
            for (std::size_t row = 0; row < size; ++row) {
                for (std::size_t column = 0; column < size; ++column) {
                    if (onsager->standard_errors[row][column] < 0.0) {
                        throw std::invalid_argument(
                            "Onsager uncertainty must be nonnegative");
                    }
                    const double effect = onsager->standard_errors[row][column]
                        * result.chemical_potential_gradient_J_per_mol_m[column];
                    variance[row] += effect * effect;
                }
            }
            if (driving.mode == MixtureDrivingMode::LogLoadingGradient) {
                const double RT = gas_constant_J_per_mol_K * state.temperature_K;
                for (std::size_t gamma_row = 0; gamma_row < size; ++gamma_row) {
                    for (std::size_t gamma_column = 0; gamma_column < size;
                         ++gamma_column) {
                        const double grad_error = RT
                            * thermodynamic_factor.standard_errors[gamma_row][gamma_column]
                            * driving.values[gamma_column];
                        for (std::size_t flux_row = 0; flux_row < size; ++flux_row) {
                            const double effect = onsager->values[flux_row][gamma_row]
                                * grad_error;
                            variance[flux_row] += effect * effect;
                        }
                    }
                }
            }
            result.flux_Onsager_standard_error.resize(size);
            for (std::size_t index = 0; index < size; ++index) {
                result.flux_Onsager_standard_error[index] = std::sqrt(variance[index]);
            }
        } else {
            result.warnings.push_back("invalid_Onsager_matrix_flux_not_computed");
        }
    }

    result.selectivity.numerator_component = selectivity_numerator;
    result.selectivity.denominator_component = selectivity_denominator;
    const auto& numerator_state = state.components[numerator];
    const auto& denominator_state = state.components[denominator];
    if (numerator_state.feed_mole_fraction > 0.0
        && denominator_state.feed_mole_fraction > 0.0
        && numerator_state.adsorbed_mole_fraction > 0.0
        && denominator_state.adsorbed_mole_fraction > 0.0) {
        result.selectivity.alpha_adsorption
            = (numerator_state.adsorbed_mole_fraction
               / denominator_state.adsorbed_mole_fraction)
            / (numerator_state.feed_mole_fraction
               / denominator_state.feed_mole_fraction);
        result.selectivity.alpha_diffusion_framework
            = friction.framework_D_m2_per_s[numerator]
            / friction.framework_D_m2_per_s[denominator];
        result.selectivity.alpha_perm_estimated
            = *result.selectivity.alpha_adsorption
            * *result.selectivity.alpha_diffusion_framework;
    }
    result.selectivity.alpha_flux_MS = selectivity(
        result.flux_MS_mol_per_m2_s, numerator, denominator,
        numerator_state.feed_mole_fraction, denominator_state.feed_mole_fraction);
    result.selectivity.alpha_flux_Onsager = selectivity(
        result.flux_Onsager_mol_per_m2_s, numerator, denominator,
        numerator_state.feed_mole_fraction, denominator_state.feed_mole_fraction);
    result.selectivity.alpha_flux_MS_standard_error = selectivity_standard_error(
        result.selectivity.alpha_flux_MS, result.flux_MS_mol_per_m2_s,
        result.flux_MS_standard_error, numerator, denominator);
    result.selectivity.alpha_flux_Onsager_standard_error = selectivity_standard_error(
        result.selectivity.alpha_flux_Onsager, result.flux_Onsager_mol_per_m2_s,
        result.flux_Onsager_standard_error, numerator, denominator);
    if (!result.selectivity.alpha_flux_MS.has_value()) {
        result.warnings.push_back("flux_selectivity_unavailable_for_zero_or_opposed_fluxes");
    } else {
        const double log_selectivity = std::abs(std::log(*result.selectivity.alpha_flux_MS));
        bool crosses_unity = false;
        if (result.selectivity.alpha_flux_MS_standard_error.has_value()) {
            const double radius = 1.96
                * *result.selectivity.alpha_flux_MS_standard_error;
            crosses_unity = *result.selectivity.alpha_flux_MS - radius <= 1.0
                         && *result.selectivity.alpha_flux_MS + radius >= 1.0;
        }
        result.selectivity.sign_stability
            = crosses_unity || log_selectivity < thresholds.selectivity_log_margin
            ? "parameter_sensitive" : "stable";
        if (result.selectivity.alpha_flux_Onsager.has_value()) {
            const bool ms_numerator = *result.selectivity.alpha_flux_MS > 1.0;
            const bool onsager_numerator = *result.selectivity.alpha_flux_Onsager > 1.0;
            if (ms_numerator != onsager_numerator) {
                result.selectivity.sign_stability = "model_dependent";
            }
        }
    }

    UpgradeSignals signals;
    signals.strong_adsorption_competition
        = result.maximum_competition_suppression
        >= thresholds.strong_competition_suppression;
    signals.pore_composition_differs_from_feed
        = result.pore_feed_composition_l1 >= thresholds.pore_feed_composition_l1;
    signals.cross_correlation_fraction = std::max(
        result.cross_friction_flux_fraction,
        result.onsager_validation.maximum_cross_correlation_fraction);
    signals.single_file_or_shared_bottleneck = single_file_or_shared_bottleneck;
    signals.confidence_interval_crosses_decision
        = result.selectivity.sign_stability == "parameter_sensitive"
       || result.selectivity.sign_stability == "model_dependent";
    UpgradeThresholds upgrade_thresholds;
    upgrade_thresholds.cross_correlation_fraction
        = thresholds.cross_friction_flux_fraction;
    result.upgrade = evaluate_upgrade(
        FidelityLevel::L4MixtureTransport, signals, upgrade_thresholds);
    if (signals.strong_adsorption_competition) {
        result.warnings.push_back("strong_adsorption_competition");
    }
    if (signals.pore_composition_differs_from_feed) {
        result.warnings.push_back("pore_composition_differs_from_feed");
    }
    if (result.cross_friction_flux_fraction
        >= thresholds.cross_friction_flux_fraction) {
        result.warnings.push_back("component_exchange_friction_is_significant");
    }
    if (single_file_or_shared_bottleneck) {
        result.warnings.push_back("single_file_or_shared_bottleneck");
    }
    return result;
}
