#include "direct_transport.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <tuple>

namespace {

struct Statistics {
    double mean = 0.0;
    double standard_error = 0.0;
    double slope = 0.0;
};

Statistics statistics(const std::vector<double>& x,
                      const std::vector<double>& y) {
    if (x.size() != y.size() || x.size() < 2) {
        throw std::invalid_argument("time series requires at least two samples");
    }
    Statistics result;
    result.mean = std::accumulate(y.begin(), y.end(), 0.0) / y.size();
    double variance = 0.0;
    for (double value : y) variance += (value - result.mean) * (value - result.mean);
    variance /= static_cast<double>(y.size() - 1);
    result.standard_error = std::sqrt(variance / y.size());
    const double x_mean = std::accumulate(x.begin(), x.end(), 0.0) / x.size();
    double numerator = 0.0;
    double denominator = 0.0;
    for (std::size_t index = 0; index < x.size(); ++index) {
        numerator += (x[index] - x_mean) * (y[index] - result.mean);
        denominator += (x[index] - x_mean) * (x[index] - x_mean);
    }
    if (denominator > 0.0) result.slope = numerator / denominator;
    return result;
}

double normalized_drift(const Statistics& value, double duration) {
    return std::abs(value.slope) * duration
         / std::max(std::abs(value.mean), 1.0e-300);
}

NemdRunDiagnostics analyze_run(const NemdRunInput& run,
                               const std::vector<std::string>& component_order,
                               const DirectTransportThresholds& thresholds) {
    if (run.run_id.empty() || run.drive_id.empty() || run.drive_scale <= 0.0
        || run.system_length_angstrom <= 0.0
        || run.membrane_thickness_angstrom <= 0.0 || run.framework_mode.empty()) {
        throw std::invalid_argument("invalid NEMD run metadata");
    }
    NemdRunDiagnostics result;
    result.run_id = run.run_id;
    result.component_order = component_order;
    result.steady = true;
    result.mass_conserved = true;
    for (const auto& sample : run.samples) {
        if (std::find(component_order.begin(), component_order.end(),
                      sample.component_id) == component_order.end()) {
            throw std::invalid_argument(
                "NEMD series contains an undeclared component: "
                + sample.component_id);
        }
    }
    for (const std::string& component : component_order) {
        std::vector<NemdSample> selected;
        for (const auto& sample : run.samples) {
            if (sample.component_id == component) selected.push_back(sample);
        }
        std::sort(selected.begin(), selected.end(), [](const auto& left, const auto& right) {
            return left.time_ps < right.time_ps;
        });
        if (selected.size() < 4) {
            throw std::invalid_argument("each run/component requires at least four samples");
        }
        for (std::size_t index = 1; index < selected.size(); ++index) {
            if (!(selected[index].time_ps > selected[index - 1].time_ps)) {
                throw std::invalid_argument("NEMD sample times must be strictly increasing");
            }
        }
        const std::size_t tail_count = std::max<std::size_t>(
            4, static_cast<std::size_t>(std::ceil(
                thresholds.steady_tail_fraction * selected.size())));
        const std::size_t first = selected.size() - std::min(tail_count, selected.size());
        std::vector<double> time;
        std::vector<double> net_flux;
        std::vector<double> feed_flux;
        std::vector<double> permeate_flux;
        std::vector<double> gradient;
        std::vector<double> mass;
        for (std::size_t index = first; index < selected.size(); ++index) {
            const auto& sample = selected[index];
            if (!std::isfinite(sample.time_ps)
                || !std::isfinite(sample.flux_feed_mol_per_m2_s)
                || !std::isfinite(sample.flux_permeate_mol_per_m2_s)
                || !std::isfinite(sample.concentration_feed_mol_per_m3)
                || !std::isfinite(sample.concentration_permeate_mol_per_m3)
                || !std::isfinite(sample.control_mass_mol)
                || sample.time_ps < 0.0
                || sample.concentration_feed_mol_per_m3 < 0.0
                || sample.concentration_permeate_mol_per_m3 < 0.0
                || sample.control_mass_mol < 0.0) {
                throw std::invalid_argument("NEMD series contains non-finite values");
            }
            time.push_back(sample.time_ps);
            feed_flux.push_back(sample.flux_feed_mol_per_m2_s);
            permeate_flux.push_back(sample.flux_permeate_mol_per_m2_s);
            net_flux.push_back(0.5 * (sample.flux_feed_mol_per_m2_s
                                    + sample.flux_permeate_mol_per_m2_s));
            gradient.push_back((sample.concentration_permeate_mol_per_m3
                              - sample.concentration_feed_mol_per_m3)
                              / (run.membrane_thickness_angstrom * 1.0e-10));
            mass.push_back(sample.control_mass_mol);
        }
        const Statistics flux_stats = statistics(time, net_flux);
        const Statistics feed_stats = statistics(time, feed_flux);
        const Statistics permeate_stats = statistics(time, permeate_flux);
        const Statistics gradient_stats = statistics(time, gradient);
        const Statistics mass_stats = statistics(time, mass);
        const double duration = time.back() - time.front();
        const double flux_drift = normalized_drift(flux_stats, duration);
        const double mass_drift = normalized_drift(mass_stats, duration);
        const double conservation = std::abs(feed_stats.mean - permeate_stats.mean)
            / std::max(std::abs(flux_stats.mean), 1.0e-300);
        result.flux_mol_per_m2_s.push_back(flux_stats.mean);
        result.flux_standard_error.push_back(flux_stats.standard_error);
        result.concentration_gradient_mol_per_m4.push_back(gradient_stats.mean);
        result.flux_drift_fraction.push_back(flux_drift);
        result.mass_drift_fraction.push_back(mass_drift);
        result.conservation_residual.push_back(conservation);
        result.steady = result.steady
            && flux_drift <= thresholds.maximum_flux_drift_fraction
            && mass_drift <= thresholds.maximum_mass_drift_fraction;
        result.mass_conserved = result.mass_conserved
            && conservation <= thresholds.maximum_conservation_residual;
    }
    result.converged = result.steady && result.mass_conserved;
    if (!result.steady) result.warnings.push_back("nonstationary_flux_or_control_mass");
    if (!result.mass_conserved) result.warnings.push_back("mass_conservation_failed");
    return result;
}

using ConditionKey = std::tuple<std::string, double, double, double, std::string>;

double repeat_standard_error(const std::vector<double>& values,
                             const std::vector<double>& within_errors) {
    if (values.size() >= 2) {
        const double mean = std::accumulate(values.begin(), values.end(), 0.0)
                          / values.size();
        double variance = 0.0;
        for (double value : values) variance += (value - mean) * (value - mean);
        variance /= static_cast<double>(values.size() - 1);
        return std::sqrt(variance / values.size());
    }
    return within_errors.empty() ? 0.0 : within_errors.front();
}

double t_critical_975(std::size_t degrees_of_freedom) {
    static const double critical[] = {
        0.0, 12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365,
        2.306, 2.262, 2.228, 2.201, 2.179, 2.160, 2.145, 2.131,
        2.120, 2.110, 2.101, 2.093, 2.086, 2.080, 2.074, 2.069,
        2.064, 2.060, 2.056, 2.052, 2.048, 2.045, 2.042};
    if (degrees_of_freedom < sizeof(critical) / sizeof(critical[0])) {
        return critical[degrees_of_freedom];
    }
    return 1.96;
}

double through_origin_r_squared(const std::vector<double>& x,
                                const std::vector<double>& y) {
    double xy = 0.0;
    double xx = 0.0;
    for (std::size_t index = 0; index < x.size(); ++index) {
        xy += x[index] * y[index];
        xx += x[index] * x[index];
    }
    if (x.size() < 2 || xx <= 0.0) return 0.0;
    const double slope = xy / xx;
    double residual = 0.0;
    double total = 0.0;
    for (std::size_t index = 0; index < x.size(); ++index) {
        residual += (y[index] - slope * x[index]) * (y[index] - slope * x[index]);
        total += y[index] * y[index];
    }
    return total > 0.0 ? 1.0 - residual / total : 0.0;
}

std::vector<double> solve(DirectMatrix matrix, std::vector<double> rhs) {
    const std::size_t size = matrix.size();
    for (std::size_t pivot = 0; pivot < size; ++pivot) {
        std::size_t best = pivot;
        for (std::size_t row = pivot + 1; row < size; ++row) {
            if (std::abs(matrix[row][pivot]) > std::abs(matrix[best][pivot])) best = row;
        }
        if (std::abs(matrix[best][pivot]) <= 1.0e-14) {
            throw std::runtime_error("direct-transport driving matrix is rank deficient");
        }
        std::swap(matrix[pivot], matrix[best]);
        std::swap(rhs[pivot], rhs[best]);
        for (std::size_t row = pivot + 1; row < size; ++row) {
            const double factor = matrix[row][pivot] / matrix[pivot][pivot];
            for (std::size_t column = pivot; column < size; ++column) {
                matrix[row][column] -= factor * matrix[pivot][column];
            }
            rhs[row] -= factor * rhs[pivot];
        }
    }
    std::vector<double> result(size, 0.0);
    for (std::size_t reverse = 0; reverse < size; ++reverse) {
        const std::size_t row = size - 1 - reverse;
        double value = rhs[row];
        for (std::size_t column = row + 1; column < size; ++column) {
            value -= matrix[row][column] * result[column];
        }
        result[row] = value / matrix[row][row];
    }
    return result;
}

}  // namespace

DirectTransportResult analyze_nemd_runs(
    const std::vector<NemdRunInput>& run_inputs,
    const std::vector<std::string>& component_order,
    const std::vector<double>& feed_mole_fractions,
    const std::string& selectivity_numerator,
    const std::string& selectivity_denominator,
    const DirectTransportThresholds& thresholds) {
    if (run_inputs.empty() || component_order.size() < 2
        || feed_mole_fractions.size() != component_order.size()
        || thresholds.steady_tail_fraction <= 0.0
        || thresholds.steady_tail_fraction > 1.0
        || thresholds.maximum_flux_drift_fraction < 0.0
        || thresholds.maximum_mass_drift_fraction < 0.0
        || thresholds.maximum_conservation_residual < 0.0
        || thresholds.minimum_linear_response_r_squared < 0.0
        || thresholds.minimum_linear_response_r_squared > 1.0
        || thresholds.maximum_finite_size_relative_difference < 0.0
        || thresholds.minimum_repeats < 1) {
        throw std::invalid_argument("invalid direct-transport analysis input");
    }
    double feed_sum = 0.0;
    std::set<std::string> unique_components;
    std::size_t numerator = component_order.size();
    std::size_t denominator = component_order.size();
    for (std::size_t index = 0; index < component_order.size(); ++index) {
        if (component_order[index].empty() || feed_mole_fractions[index] <= 0.0
            || !std::isfinite(feed_mole_fractions[index])
            || !unique_components.insert(component_order[index]).second) {
            throw std::invalid_argument("invalid component/feed definition");
        }
        if (component_order[index] == selectivity_numerator) numerator = index;
        if (component_order[index] == selectivity_denominator) denominator = index;
        feed_sum += feed_mole_fractions[index];
    }
    if (std::abs(feed_sum - 1.0) > 1.0e-8 || numerator == component_order.size()
        || denominator == component_order.size() || numerator == denominator) {
        throw std::invalid_argument("invalid feed composition or selectivity pair");
    }

    DirectTransportResult result;
    result.component_order = component_order;
    std::map<ConditionKey, std::vector<std::size_t>> groups;
    std::set<std::string> unique_runs;
    std::size_t report_groups = 0;
    for (const auto& run : run_inputs) {
        if (!unique_runs.insert(run.run_id).second) {
            throw std::invalid_argument("duplicate NEMD run_id: " + run.run_id);
        }
        result.runs.push_back(analyze_run(run, component_order, thresholds));
        groups[{run.drive_id, run.drive_scale, run.system_length_angstrom,
                run.membrane_thickness_angstrom, run.framework_mode}]
            .push_back(result.runs.size() - 1);
    }
    for (const auto& [key, indices] : groups) {
        NemdConditionAggregate aggregate;
        aggregate.drive_id = std::get<0>(key);
        aggregate.drive_scale = std::get<1>(key);
        aggregate.system_length_angstrom = std::get<2>(key);
        aggregate.membrane_thickness_angstrom = std::get<3>(key);
        aggregate.framework_mode = std::get<4>(key);
        aggregate.repeat_count = indices.size();
        aggregate.repeats_sufficient = indices.size() >= thresholds.minimum_repeats;
        aggregate.report_condition = false;
        aggregate.converged = aggregate.repeats_sufficient;
        bool report_true = false;
        bool report_false = false;
        for (std::size_t run_index = 0; run_index < run_inputs.size(); ++run_index) {
            const bool same_group = run_inputs[run_index].drive_id == aggregate.drive_id
                && run_inputs[run_index].drive_scale == aggregate.drive_scale
                && run_inputs[run_index].system_length_angstrom
                    == aggregate.system_length_angstrom
                && run_inputs[run_index].membrane_thickness_angstrom
                    == aggregate.membrane_thickness_angstrom
                && run_inputs[run_index].framework_mode == aggregate.framework_mode;
            if (!same_group) continue;
            if (run_inputs[run_index].report_condition) report_true = true;
            else report_false = true;
        }
        if (report_true && report_false) {
            throw std::invalid_argument(
                "report_condition must be consistent across repeats");
        }
        aggregate.report_condition = report_true;
        if (aggregate.report_condition) ++report_groups;
        for (std::size_t component = 0; component < component_order.size(); ++component) {
            std::vector<double> fluxes;
            std::vector<double> errors;
            std::vector<double> gradients;
            for (std::size_t index : indices) {
                const auto& run = result.runs[index];
                aggregate.converged = aggregate.converged && run.converged;
                fluxes.push_back(run.flux_mol_per_m2_s[component]);
                errors.push_back(run.flux_standard_error[component]);
                gradients.push_back(run.concentration_gradient_mol_per_m4[component]);
            }
            aggregate.flux_mol_per_m2_s.push_back(
                std::accumulate(fluxes.begin(), fluxes.end(), 0.0) / fluxes.size());
            aggregate.flux_standard_error.push_back(
                repeat_standard_error(fluxes, errors));
            const double radius = t_critical_975(
                aggregate.repeat_count > 1 ? aggregate.repeat_count - 1 : 30)
                * aggregate.flux_standard_error.back();
            aggregate.flux_ci95_lower.push_back(
                aggregate.flux_mol_per_m2_s.back() - radius);
            aggregate.flux_ci95_upper.push_back(
                aggregate.flux_mol_per_m2_s.back() + radius);
            aggregate.concentration_gradient_mol_per_m4.push_back(
                std::accumulate(gradients.begin(), gradients.end(), 0.0)
                / gradients.size());
        }
        if (!aggregate.repeats_sufficient) {
            result.warnings.push_back("insufficient_independent_repeats:" + aggregate.drive_id);
        }
        result.conditions.push_back(aggregate);
    }
    if (report_groups != 1) {
        throw std::invalid_argument("exactly one condition group must be marked report_condition");
    }

    result.validation.linear_response_checked = true;
    result.validation.linear_response_passed = true;
    result.validation.minimum_linear_response_r_squared = 1.0;
    using LinearKey = std::tuple<std::string, double, double, std::string>;
    std::map<LinearKey, std::vector<std::size_t>> linear_groups;
    for (std::size_t index = 0; index < result.conditions.size(); ++index) {
        linear_groups[{result.conditions[index].drive_id,
                       result.conditions[index].system_length_angstrom,
                       result.conditions[index].membrane_thickness_angstrom,
                       result.conditions[index].framework_mode}].push_back(index);
    }
    for (const auto& [key, indices] : linear_groups) {
        (void)key;
        if (indices.size() < 2) {
            result.validation.linear_response_checked = false;
            result.validation.linear_response_passed = false;
            continue;
        }
        for (std::size_t index : indices) {
            if (!result.conditions[index].converged) {
                result.validation.linear_response_passed = false;
            }
        }
        for (std::size_t component = 0; component < component_order.size(); ++component) {
            std::vector<double> scales;
            std::vector<double> fluxes;
            for (std::size_t index : indices) {
                scales.push_back(result.conditions[index].drive_scale);
                fluxes.push_back(result.conditions[index].flux_mol_per_m2_s[component]);
            }
            const double r_squared = through_origin_r_squared(scales, fluxes);
            result.validation.minimum_linear_response_r_squared = std::min(
                result.validation.minimum_linear_response_r_squared, r_squared);
            result.validation.linear_response_passed
                = result.validation.linear_response_passed
               && r_squared >= thresholds.minimum_linear_response_r_squared;
        }
    }

    result.validation.finite_size_checked = true;
    result.validation.finite_size_passed = true;
    using SizeKey = std::tuple<std::string, double, double, std::string>;
    std::map<SizeKey, std::vector<std::size_t>> size_groups;
    for (std::size_t index = 0; index < result.conditions.size(); ++index) {
        size_groups[{result.conditions[index].drive_id,
                     result.conditions[index].drive_scale,
                     result.conditions[index].membrane_thickness_angstrom,
                     result.conditions[index].framework_mode}].push_back(index);
    }
    for (auto& [key, indices] : size_groups) {
        (void)key;
        std::sort(indices.begin(), indices.end(), [&](std::size_t left, std::size_t right) {
            return result.conditions[left].system_length_angstrom
                 < result.conditions[right].system_length_angstrom;
        });
        if (indices.size() < 2) {
            result.validation.finite_size_checked = false;
            result.validation.finite_size_passed = false;
            continue;
        }
        for (std::size_t index : indices) {
            if (!result.conditions[index].converged) {
                result.validation.finite_size_passed = false;
            }
        }
        const auto& smaller = result.conditions[indices[indices.size() - 2]];
        const auto& larger = result.conditions[indices.back()];
        for (std::size_t component = 0; component < component_order.size(); ++component) {
            const double difference = std::abs(
                larger.flux_mol_per_m2_s[component]
                - smaller.flux_mol_per_m2_s[component])
                / std::max(std::abs(larger.flux_mol_per_m2_s[component]), 1.0e-300);
            result.validation.maximum_finite_size_relative_difference = std::max(
                result.validation.maximum_finite_size_relative_difference, difference);
            result.validation.finite_size_passed
                = result.validation.finite_size_passed
               && difference <= thresholds.maximum_finite_size_relative_difference;
        }
    }

    for (std::size_t index = 0; index < result.conditions.size(); ++index) {
        if (result.conditions[index].report_condition) {
            result.report_condition_index = index;
            const auto& report = result.conditions[index];
            if (report.converged && result.validation.linear_response_passed
                && result.validation.finite_size_passed) {
                const double flux_num = report.flux_mol_per_m2_s[numerator];
                const double flux_den = report.flux_mol_per_m2_s[denominator];
                if (flux_num * flux_den > 0.0) {
                    result.alpha_flux = (flux_num / flux_den)
                        / (feed_mole_fractions[numerator] / feed_mole_fractions[denominator]);
                    result.alpha_flux_standard_error = std::abs(*result.alpha_flux)
                        * std::hypot(report.flux_standard_error[numerator] / flux_num,
                                     report.flux_standard_error[denominator] / flux_den);
                    const double radius = t_critical_975(
                        report.repeat_count > 1 ? report.repeat_count - 1 : 30)
                        * *result.alpha_flux_standard_error;
                    result.alpha_flux_ci95_lower = *result.alpha_flux - radius;
                    result.alpha_flux_ci95_upper = *result.alpha_flux + radius;
                }
            }
        }
    }

    std::vector<std::size_t> matrix_conditions;
    if (result.report_condition_index.has_value()) {
        const auto& report = result.conditions[*result.report_condition_index];
        for (std::size_t index = 0; index < result.conditions.size(); ++index) {
            const auto& condition = result.conditions[index];
            if (condition.drive_scale == report.drive_scale
                && condition.system_length_angstrom == report.system_length_angstrom
                && condition.membrane_thickness_angstrom
                    == report.membrane_thickness_angstrom
                && condition.framework_mode == report.framework_mode
                && condition.converged) {
                matrix_conditions.push_back(index);
            }
        }
    }
    const std::size_t size = component_order.size();
    if (matrix_conditions.size() >= size) {
        DirectMatrix gram(size, std::vector<double>(size, 0.0));
        DirectMatrix flux_gradient(size, std::vector<double>(size, 0.0));
        for (std::size_t condition_index : matrix_conditions) {
            const auto& condition = result.conditions[condition_index];
            for (std::size_t row = 0; row < size; ++row) {
                for (std::size_t column = 0; column < size; ++column) {
                    gram[row][column] += condition.concentration_gradient_mol_per_m4[row]
                                       * condition.concentration_gradient_mol_per_m4[column];
                    flux_gradient[row][column] += condition.flux_mol_per_m2_s[row]
                        * condition.concentration_gradient_mol_per_m4[column];
                }
            }
        }
        DirectMatrix matrix(size, std::vector<double>(size, 0.0));
        try {
            for (std::size_t row = 0; row < size; ++row) {
                for (std::size_t column = 0; column < size; ++column) {
                    std::vector<double> unit(size, 0.0);
                    unit[column] = 1.0;
                    const std::vector<double> inverse_column = solve(gram, unit);
                    for (std::size_t inner = 0; inner < size; ++inner) {
                        matrix[row][column] -= flux_gradient[row][inner]
                                             * inverse_column[inner];
                    }
                }
            }
            result.D_transport_m2_per_s = matrix;
        } catch (const std::runtime_error&) {
            result.warnings.push_back("transport_matrix_not_computed_rank_deficient_driving");
        }
    } else {
        result.warnings.push_back("transport_matrix_not_computed_insufficient_independent_drives");
    }

    const bool report_converged = result.report_condition_index.has_value()
        && result.conditions[*result.report_condition_index].converged;
    if (!report_converged) result.warnings.push_back("report_condition_unconverged");
    if (!result.validation.linear_response_passed) {
        result.warnings.push_back("linear_response_not_validated");
    }
    if (!result.validation.finite_size_passed) {
        result.warnings.push_back("finite_size_not_validated");
    }
    result.status = report_converged && result.validation.linear_response_passed
                 && result.validation.finite_size_passed
                 && result.alpha_flux.has_value() ? "converged" : "unconverged";
    return result;
}
