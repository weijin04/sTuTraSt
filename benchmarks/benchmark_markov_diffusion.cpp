#include "markov_diffusion.h"

#include <chrono>
#include <cmath>
#include <cstdlib>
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
    if (consumed != std::string(text).size() || value < 2) {
        throw std::invalid_argument("network size must be an integer >= 2");
    }
    return static_cast<std::size_t>(value);
}

void run(std::size_t count) {
    std::vector<NetworkState> states;
    std::vector<NetworkEdge> edges;
    states.reserve(count);
    edges.reserve(2 * count);
    for (std::size_t index = 0; index < count; ++index) {
        states.push_back({"s" + std::to_string(index),
                          {static_cast<double>(index) / count, 0.0, 0.0},
                          0.0, 1.0 / count});
    }
    for (std::size_t index = 0; index < count; ++index) {
        const std::size_t next = (index + 1) % count;
        const double phase = 6.2831853071795864769 * static_cast<double>(index) / count;
        const double rate = 1.0 + 0.45 * std::sin(phase) + 0.15 * std::sin(7.0 * phase);
        const int crossing = next == 0 ? 1 : 0;
        edges.push_back({"f" + std::to_string(index), index, next, rate,
                         {crossing, 0, 0}, 1.0});
        edges.push_back({"r" + std::to_string(index), next, index, rate,
                         {-crossing, 0, 0}, 1.0});
    }
    const Matrix3d cell = {{{static_cast<double>(count), 0.0, 0.0},
                            {0.0, 10.0, 0.0},
                            {0.0, 0.0, 10.0}}};
    const auto start = std::chrono::steady_clock::now();
    const DiffusionTensorResult result = solve_periodic_markov_diffusion(states, edges, cell);
    const auto stop = std::chrono::steady_clock::now();
    const double milliseconds = std::chrono::duration<double, std::milli>(stop - start).count();
    std::cout << count << ',' << edges.size() << ',' << milliseconds << ','
              << peak_rss_kib() << ',' << result.tensor_m2_per_s[0][0] << ','
              << result.poisson_residuals[0] << ','
              << (result.converged ? "true" : "false") << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    try {
        std::cout << "states,edges,wall_ms,peak_rss_kib,D_xx_m2_per_s,poisson_residual,converged\n";
        if (argc == 1) {
            for (const std::size_t count : {100UL, 1000UL, 5000UL}) run(count);
        } else {
            for (int index = 1; index < argc; ++index) run(parse_size(argv[index]));
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 2;
    }
}
