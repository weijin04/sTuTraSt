#ifndef TUTRAST_CONVERGENCE_ANALYSIS_H
#define TUTRAST_CONVERGENCE_ANALYSIS_H

#include <array>
#include <string>
#include <vector>

struct ConvergenceSample {
    std::string setting_id;
    std::string probe;
    double grid_spacing_angstrom = 0.0;
    double energy_step_kjmol = 0.0;
    double energy_cutoff_kjmol = 0.0;
    int neighbors = 26;
    double smoothing_tolerance_kjmol = 0.0;
    std::string interpolation_method;
    std::string potential_model_version;
    double breakthrough_energy_kjmol = 0.0;
    double barrier_kjmol = 0.0;
    double rate_per_s = 0.0;
    std::array<std::array<double, 3>, 3> diffusion_tensor_m2_per_s = {};
    std::string path_topology_id;
    std::string force_field_id;
    std::string charge_version;
};

struct ConvergenceThresholds {
    double breakthrough_absolute_kjmol = 0.5;
    double barrier_absolute_kjmol = 0.5;
    double rate_relative = 0.1;
    double diffusion_tensor_relative = 0.1;
};

struct ProbeConvergenceResult {
    std::string probe;
    std::size_t sample_count = 0;
    double breakthrough_min_kjmol = 0.0;
    double breakthrough_max_kjmol = 0.0;
    double barrier_mean_kjmol = 0.0;
    double barrier_min_kjmol = 0.0;
    double barrier_max_kjmol = 0.0;
    double rate_mean_per_s = 0.0;
    double rate_min_per_s = 0.0;
    double rate_max_per_s = 0.0;
    std::array<std::array<double, 3>, 3> diffusion_mean_m2_per_s = {};
    std::array<std::array<double, 3>, 3> diffusion_min_m2_per_s = {};
    std::array<std::array<double, 3>, 3> diffusion_max_m2_per_s = {};
    double rate_relative_spread = 0.0;
    double diffusion_relative_spread = 0.0;
    bool breakthrough_converged = false;
    bool barrier_converged = false;
    bool rate_converged = false;
    bool diffusion_tensor_converged = false;
    bool path_topology_stable = false;
    bool converged = false;
    std::string confidence_level = "E";
    std::string confidence_basis;
    std::vector<std::string> warnings;
};

struct ConvergenceResult {
    std::vector<ConvergenceSample> samples;
    std::vector<ProbeConvergenceResult> probes;
    std::string sign_stability_Kr_vs_Xe = "undetermined";
    std::size_t paired_Kr_Xe_settings = 0;
    std::string force_field_id;
    std::vector<std::string> charge_versions;
    bool all_converged = false;
};

std::vector<ConvergenceSample> read_convergence_manifest(const std::string& path);

ConvergenceResult analyze_convergence(
    std::vector<ConvergenceSample> samples,
    const ConvergenceThresholds& thresholds = {});

void write_convergence_outputs(const std::string& output_prefix,
                               const std::string& manifest_path,
                               const ConvergenceResult& result,
                               const ConvergenceThresholds& thresholds);

#endif
