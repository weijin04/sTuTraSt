#ifndef TUTRAST_PATH_EXPORT_H
#define TUTRAST_PATH_EXPORT_H

#include "minimax_search.h"
#include "path_io.h"

#include <string>
#include <vector>

struct PathExportInputs {
    std::string grid_path;
    std::string basis_path;
    std::string ts_path;
    std::string processes_path;
    std::string output_prefix;
    std::string probe_label = "X";
    std::string force_field_id = "UFF+Greathouse/uff-greathouse-v1";
    std::string charge_version = "structure-provided";
    LegacyBasisSite start;
    LegacyBasisSite target;
    LegacyPathProcess process;
    LegacyTransitionRegion ts_region;
    PathMetric metric = PathMetric::Minimax;
    double requested_energy_cutoff_kjmol = 0.0;
    double requested_hard_mask_energy_kjmol = 0.0;
    double search_wall_seconds = 0.0;
    double search_cpu_seconds = 0.0;
    long peak_rss_kib_at_validation = -1;
};

struct PathValidationSummary {
    bool valid = false;
    bool starts_at_requested_basin = false;
    bool ends_at_requested_basin = false;
    bool passes_requested_ts = false;
    bool crossing_matches_process = false;
    bool all_nodes_accessible = false;
    bool neighbor_steps_valid = false;
    bool self_intersection = false;
    std::vector<std::string> warnings;
};

PathValidationSummary validate_discrete_path(
    const PathGraph& graph,
    const DiscretePath& path,
    const PathExportInputs& inputs,
    const std::vector<std::uint8_t>& requested_ts_mask);

void write_discrete_path_outputs(
    const PathGraph& graph,
    const DiscretePath& path,
    const PathExportInputs& inputs,
    const std::vector<std::uint8_t>& requested_ts_mask,
    const PathValidationSummary& validation);

#endif
