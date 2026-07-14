#include "kmc_validation.h"

#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

namespace {

void require(bool condition) {
    if (!condition) std::abort();
}

}  // namespace

int main() {
    const std::vector<NetworkState> states = {{"s0", {}, 0.0, 1.0}};
    const std::vector<NetworkEdge> edges = {
        {"plus", 0, 0, 2.0, {1, 0, 0}, 1.0},
        {"minus", 0, 0, 2.0, {-1, 0, 0}, 1.0},
    };
    const Matrix3d cell = {{{10.0, 0.0, 0.0},
                            {0.0, 20.0, 0.0},
                            {0.0, 0.0, 30.0}}};
    DiffusionTensorResult analytical;
    analytical.tensor_m2_per_s[0][0] = 2.0e-18;
    analytical.trace_m2_per_s = 2.0e-18;
    analytical.converged = true;
    KmcValidationOptions options;
    options.runs = 256;
    options.target_events_per_run = 10000;
    options.time_samples = 20;
    options.bootstrap_samples = 300;
    options.seed = 1234567;
    options.threads = 1;
    const KmcValidationResult serial = validate_diffusion_with_kmc(
        states, edges, cell, analytical, options);
    require(serial.converged);
    require(serial.within_statistical_error);
    require(serial.total_msd_fit_r_squared > 0.95);
    require(std::abs(serial.tensor_m2_per_s.value[0][0] - 2.0e-18) < 0.25e-18);
    require(serial.tensor_m2_per_s.confidence_low[0][0] < 2.0e-18);
    require(serial.tensor_m2_per_s.confidence_high[0][0] > 2.0e-18);
    require(serial.tensor_m2_per_s.value[1][1] == 0.0);

    options.threads = 4;
    const KmcValidationResult parallel = validate_diffusion_with_kmc(
        states, edges, cell, analytical, options);
    require(parallel.tensor_m2_per_s.value == serial.tensor_m2_per_s.value);
    require(parallel.total_events == serial.total_events);
    require(parallel.warnings == serial.warnings);

    // Sixteen outgoing events exercise the O(1) alias-table branch.
    std::vector<NetworkEdge> high_degree;
    for (int index = 0; index < 16; ++index) {
        high_degree.push_back({"alias_" + std::to_string(index), 0, 0, 0.25,
                               {index < 8 ? 1 : -1, 0, 0}, 1.0});
    }
    options.threads = 2;
    const KmcValidationResult alias = validate_diffusion_with_kmc(
        states, high_degree, cell, analytical, options);
    require(alias.converged);
    require(alias.within_statistical_error);
    return 0;
}
