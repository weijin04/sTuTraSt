#ifndef TUTRAST_RUNTIME_PROVENANCE_H
#define TUTRAST_RUNTIME_PROVENANCE_H

#include "provenance.h"

#include <chrono>
#include <ctime>
#include <string>

class RuntimeProvenanceTracker {
public:
    RuntimeProvenanceTracker();
    ComputationProvenance finish(
        const std::string& cache_key = {},
        bool cache_hit = false,
        int restart_count = 0) const;

private:
    std::chrono::steady_clock::time_point wall_start_;
    std::clock_t cpu_start_ = 0;
};

#endif
