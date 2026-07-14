#include "mixture_transport.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <vector>

namespace {

long peak_rss_kib() {
    rusage usage = {};
    if (getrusage(RUSAGE_SELF, &usage) != 0) return -1;
#ifdef __APPLE__
    return usage.ru_maxrss / 1024;
#else
    return usage.ru_maxrss;
#endif
}

std::size_t parse_size(const char* text) {
    std::size_t consumed = 0;
    const unsigned long long value = std::stoull(text, &consumed);
    if (consumed != std::string(text).size() || value < 2 || value > 512) {
        throw std::invalid_argument("component count must be an integer from 2 to 512");
    }
    return static_cast<std::size_t>(value);
}

void run(std::size_t size) {
    MixtureStateInput state;
    state.temperature_K = 300.0;
    state.pressure_Pa = 1.0e5;
    state.adsorbent_bulk_density_kg_per_m3 = 1000.0;
    MatrixWithUncertainty gamma;
    MaxwellStefanFrictionInput friction;
    MixtureDrivingInput driving;
    driving.mode = MixtureDrivingMode::ChemicalPotentialGradient;
    gamma.values.assign(size, std::vector<double>(size, 0.0));
    gamma.standard_errors.assign(size, std::vector<double>(size, 0.0));
    friction.framework_D_m2_per_s.resize(size);
    friction.framework_D_standard_errors.assign(size, 0.0);
    friction.exchange_D_m2_per_s.assign(size, std::vector<double>(size, 0.0));
    friction.exchange_D_standard_errors.assign(size, std::vector<double>(size, 0.0));
    driving.values.resize(size);
    const double fraction = 1.0 / static_cast<double>(size);
    for (std::size_t row = 0; row < size; ++row) {
        state.components.push_back({
            "c" + std::to_string(row), fraction, fraction, fraction,
            std::nullopt, std::nullopt});
        gamma.values[row][row] = 1.0;
        friction.framework_D_m2_per_s[row] = 1.0e-9 * (1.0 + 0.01 * row);
        driving.values[row] = -1000.0 * (1.0 + 0.001 * row);
        for (std::size_t column = row + 1; column < size; ++column) {
            const double exchange = 2.0e-9 * (1.0 + 0.001 * (row + column));
            friction.exchange_D_m2_per_s[row][column] = exchange;
            friction.exchange_D_m2_per_s[column][row] = exchange;
        }
    }
    const std::size_t repetitions = std::max<std::size_t>(1, 2000 / size);
    double checksum = 0.0;
    const auto start = std::chrono::steady_clock::now();
    for (std::size_t repeat = 0; repeat < repetitions; ++repeat) {
        const MixtureTransportResult result = analyze_mixture_transport(
            state, gamma, friction, driving, std::nullopt,
            "c0", "c1", false);
        checksum += result.flux_MS_mol_per_m2_s.front();
    }
    const auto stop = std::chrono::steady_clock::now();
    const double milliseconds
        = std::chrono::duration<double, std::milli>(stop - start).count();
    std::cout << size << ',' << repetitions << ',' << milliseconds << ','
              << milliseconds / repetitions << ',' << peak_rss_kib() << ','
              << checksum << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    try {
        std::cout << "components,repetitions,total_wall_ms,wall_ms_per_solve,"
                     "peak_rss_kib,checksum\n";
        if (argc == 1) {
            for (const std::size_t size : {2UL, 8UL, 32UL, 128UL}) run(size);
        } else {
            for (int index = 1; index < argc; ++index) run(parse_size(argv[index]));
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 2;
    }
}
