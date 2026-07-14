#ifndef TUTRAST_DIRECT_TRANSPORT_H
#define TUTRAST_DIRECT_TRANSPORT_H

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

using DirectMatrix = std::vector<std::vector<double>>;

struct NemdSample {
    double time_ps = 0.0;
    std::string component_id;
    double flux_feed_mol_per_m2_s = 0.0;
    double flux_permeate_mol_per_m2_s = 0.0;
    double concentration_feed_mol_per_m3 = 0.0;
    double concentration_permeate_mol_per_m3 = 0.0;
    double control_mass_mol = 0.0;
};

struct NemdRunInput {
    std::string run_id;
    std::string drive_id;
    double drive_scale = 0.0;
    double system_length_angstrom = 0.0;
    double membrane_thickness_angstrom = 0.0;
    bool report_condition = false;
    std::string framework_mode;
    std::uint64_t seed = 0;
    std::vector<NemdSample> samples;
};

struct DirectTransportThresholds {
    double steady_tail_fraction = 0.50;
    double maximum_flux_drift_fraction = 0.05;
    double maximum_mass_drift_fraction = 0.01;
    double maximum_conservation_residual = 0.05;
    double minimum_linear_response_r_squared = 0.98;
    double maximum_finite_size_relative_difference = 0.10;
    std::size_t minimum_repeats = 2;
};

struct NemdRunDiagnostics {
    std::string run_id;
    std::vector<std::string> component_order;
    std::vector<double> flux_mol_per_m2_s;
    std::vector<double> flux_standard_error;
    std::vector<double> concentration_gradient_mol_per_m4;
    std::vector<double> flux_drift_fraction;
    std::vector<double> mass_drift_fraction;
    std::vector<double> conservation_residual;
    bool steady = false;
    bool mass_conserved = false;
    bool converged = false;
    std::vector<std::string> warnings;
};

struct NemdConditionAggregate {
    std::string drive_id;
    double drive_scale = 0.0;
    double system_length_angstrom = 0.0;
    double membrane_thickness_angstrom = 0.0;
    std::string framework_mode;
    bool report_condition = false;
    std::size_t repeat_count = 0;
    std::vector<double> flux_mol_per_m2_s;
    std::vector<double> flux_standard_error;
    std::vector<double> flux_ci95_lower;
    std::vector<double> flux_ci95_upper;
    std::vector<double> concentration_gradient_mol_per_m4;
    bool repeats_sufficient = false;
    bool converged = false;
};

struct DirectTransportValidation {
    bool linear_response_checked = false;
    bool linear_response_passed = false;
    double minimum_linear_response_r_squared = 0.0;
    bool finite_size_checked = false;
    bool finite_size_passed = false;
    double maximum_finite_size_relative_difference = 0.0;
};

struct DirectTransportResult {
    std::string adapter_id = "tutrast.nemd_timeseries_csv/v1";
    std::vector<std::string> component_order;
    std::vector<NemdRunDiagnostics> runs;
    std::vector<NemdConditionAggregate> conditions;
    DirectTransportValidation validation;
    std::optional<DirectMatrix> D_transport_m2_per_s;
    std::optional<std::size_t> report_condition_index;
    std::optional<double> alpha_flux;
    std::optional<double> alpha_flux_standard_error;
    std::optional<double> alpha_flux_ci95_lower;
    std::optional<double> alpha_flux_ci95_upper;
    std::string status = "failed";
    std::vector<std::string> warnings;
};

DirectTransportResult analyze_nemd_runs(
    const std::vector<NemdRunInput>& runs,
    const std::vector<std::string>& component_order,
    const std::vector<double>& feed_mole_fractions,
    const std::string& selectivity_numerator,
    const std::string& selectivity_denominator,
    const DirectTransportThresholds& thresholds = {});

#endif
