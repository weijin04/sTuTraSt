#include "runtime_provenance.h"

#include <cstdlib>
#include <iostream>

int main() {
    RuntimeProvenanceTracker tracker;
    const ComputationProvenance result = tracker.finish(
        std::string(64, 'a'), true, 2);
    if (result.generated_at_utc.empty() || result.compiler.empty()
        || result.cpu_model.empty() || result.thread_count < 1
        || result.wall_seconds < 0.0 || result.cpu_seconds < 0.0
        || result.peak_rss_kib <= 0 || !result.cache_hit
        || result.cache_key != std::string(64, 'a') || result.restart_count != 2) {
        std::cerr << "runtime provenance test failed\n";
        return 1;
    }
    return 0;
}
