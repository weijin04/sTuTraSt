#ifndef TUTRAST_LEGACY_ANALYZE_H
#define TUTRAST_LEGACY_ANALYZE_H

#include <string>

struct LegacyAnalyzeOptions {
    std::string basin_labels_path;
    std::string network_output_prefix;
};

// Run the production TuTraSt workflow using the historical input.param and
// grid.cube files in the current working directory. This function intentionally
// has no option surface so the no-argument compatibility contract stays narrow.
int run_legacy_analyze();
int run_legacy_analyze(const std::string& basin_labels_path);
int run_legacy_analyze(const LegacyAnalyzeOptions& options);

#endif
