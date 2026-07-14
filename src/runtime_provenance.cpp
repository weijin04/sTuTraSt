#include "runtime_provenance.h"

#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <sys/resource.h>

#ifdef __APPLE__
#include <sys/sysctl.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

#ifndef TUTRAST_GIT_COMMIT
#define TUTRAST_GIT_COMMIT "unknown"
#endif

#ifndef TUTRAST_BUILD_TYPE
#define TUTRAST_BUILD_TYPE "unknown"
#endif

namespace {

std::string utc_now() {
    const std::time_t now = std::time(nullptr);
    std::tm value = {};
    gmtime_r(&now, &value);
    std::ostringstream output;
    output << std::put_time(&value, "%Y-%m-%dT%H:%M:%SZ");
    return output.str();
}

std::string cpu_model() {
#ifdef __APPLE__
    std::size_t size = 0;
    if (sysctlbyname("machdep.cpu.brand_string", nullptr, &size, nullptr, 0) == 0
        && size > 1) {
        std::string value(size, '\0');
        if (sysctlbyname(
                "machdep.cpu.brand_string", value.data(), &size, nullptr, 0) == 0) {
            value.resize(value.find('\0'));
            return value;
        }
    }
    return "unknown";
#else
    std::ifstream input("/proc/cpuinfo");
    std::string line;
    while (std::getline(input, line)) {
        const std::string label = "model name";
        if (line.compare(0, label.size(), label) != 0) continue;
        const std::size_t colon = line.find(':');
        if (colon == std::string::npos) continue;
        const std::size_t first = line.find_first_not_of(" \t", colon + 1);
        return first == std::string::npos ? "unknown" : line.substr(first);
    }
    return "unknown";
#endif
}

std::string compiler_version() {
#if defined(__clang__)
    return std::string("Clang ") + __clang_version__;
#elif defined(__GNUC__)
    return std::string("GCC ") + __VERSION__;
#else
    return "unknown";
#endif
}

long peak_rss_kib() {
    rusage usage = {};
    if (getrusage(RUSAGE_SELF, &usage) != 0) return -1;
#ifdef __APPLE__
    return usage.ru_maxrss / 1024;
#else
    return usage.ru_maxrss;
#endif
}

}  // namespace

RuntimeProvenanceTracker::RuntimeProvenanceTracker()
    : wall_start_(std::chrono::steady_clock::now()),
      cpu_start_(std::clock()) {}

ComputationProvenance RuntimeProvenanceTracker::finish(
    const std::string& cache_key,
    bool cache_hit,
    int restart_count) const {
    if (restart_count < 0) throw std::invalid_argument("restart count cannot be negative");
    ComputationProvenance result;
    result.git_commit = TUTRAST_GIT_COMMIT;
    result.compiler = compiler_version();
    result.build_type = TUTRAST_BUILD_TYPE;
    result.generated_at_utc = utc_now();
    result.cpu_model = cpu_model();
    const char* visible_devices = std::getenv("CUDA_VISIBLE_DEVICES");
    result.gpu_info = visible_devices == nullptr
        ? "not_detected_by_core"
        : std::string("CUDA_VISIBLE_DEVICES=") + visible_devices;
#ifdef _OPENMP
    result.thread_count = omp_get_max_threads();
#else
    result.thread_count = 1;
#endif
    result.wall_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - wall_start_).count();
    result.cpu_seconds = static_cast<double>(std::clock() - cpu_start_) / CLOCKS_PER_SEC;
    result.peak_rss_kib = peak_rss_kib();
    result.cache_key = cache_key;
    result.cache_hit = cache_hit;
    result.restart_count = restart_count;
    return result;
}
