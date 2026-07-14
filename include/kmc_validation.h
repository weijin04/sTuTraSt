#ifndef TUTRAST_KMC_VALIDATION_H
#define TUTRAST_KMC_VALIDATION_H

#include "markov_diffusion.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

struct KmcValidationOptions {
    std::size_t runs = 128;
    std::size_t target_events_per_run = 20000;
    std::size_t time_samples = 24;
    std::size_t bootstrap_samples = 1000;
    std::uint64_t seed = 5489;
    int threads = 1;
    // Zero selects the diffusive interval automatically; (0,1) is a manual start.
    double fit_start_fraction = 0.0;
    double relative_tolerance = 0.35;
    bool store_full_trajectories = false;
};

struct KmcTrajectoryPoint {
    double time_s = 0.0;
    std::size_t state = 0;
    Vector3d displacement_m;
};

struct KmcTensorEstimate {
    std::array<std::array<double, 3>, 3> value = {};
    std::array<std::array<double, 3>, 3> confidence_low = {};
    std::array<std::array<double, 3>, 3> confidence_high = {};
};

struct KmcTimeSample {
    double time_s = 0.0;
    std::array<std::array<double, 3>, 3> mean_displacement_product_m2 = {};
    std::array<std::array<double, 3>, 3> apparent_tensor_m2_per_s = {};
};

struct KmcValidationResult {
    KmcTensorEstimate tensor_m2_per_s;
    std::array<std::array<double, 3>, 3> fitted_tensor_m2_per_s = {};
    std::array<std::array<double, 3>, 3> block_standard_error_m2_per_s = {};
    std::array<std::array<double, 3>, 3> relative_difference = {};
    std::vector<KmcTimeSample> time_samples;
    std::vector<std::vector<KmcTrajectoryPoint>> trajectories;
    double horizon_s = 0.0;
    double fit_start_s = 0.0;
    double total_msd_fit_r_squared = 0.0;
    std::size_t completed_runs = 0;
    std::size_t total_events = 0;
    std::size_t bootstrap_samples = 0;
    std::size_t block_count = 0;
    std::uint64_t seed = 0;
    int threads_used = 1;
    std::size_t estimated_memory_bytes = 0;
    bool within_statistical_error = false;
    bool converged = false;
    std::vector<std::string> warnings;
};

KmcValidationResult validate_diffusion_with_kmc(
    const std::vector<NetworkState>& states,
    const std::vector<NetworkEdge>& edges,
    const Matrix3d& cell_angstrom,
    const DiffusionTensorResult& analytical,
    const KmcValidationOptions& options = {});

std::size_t estimate_kmc_validation_memory_bytes(const KmcValidationOptions& options);

void write_kmc_validation_outputs(const std::string& output_prefix,
                                  const KmcValidationResult& result,
                                  const DiffusionTensorResult& analytical);

#endif
