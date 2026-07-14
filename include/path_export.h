#ifndef TUTRAST_PATH_EXPORT_H
#define TUTRAST_PATH_EXPORT_H

#include "minimax_search.h"
#include "path_io.h"
#include "path_smoothing.h"
#include "path_quality.h"
#include "basin_labels.h"

#include <cstddef>
#include <limits>
#include <string>
#include <vector>

struct PathExportInputs {
    std::string grid_path;
    std::string basis_path;
    std::string ts_path;
    std::string processes_path;
    std::string basin_labels_path;
    std::string output_prefix;
    std::string probe_label = "X";
    std::string framework_cif;
    std::string alignment_selection;
    std::string displacement_selection;
    std::string force_field_id = "UFF+Greathouse/uff-greathouse-v1";
    std::string charge_version = "not_applicable-neutral-noble-gas-probe";
    std::string electrostatics_method = "not_included-lennard-jones-grid-only";
    LegacyBasisSite start;
    LegacyBasisSite target;
    std::vector<std::array<int, 3>> start_degenerate_minima;
    std::vector<std::array<int, 3>> target_degenerate_minima;
    LegacyPathProcess process;
    LegacyTransitionRegion ts_region;
    PathMetric metric = PathMetric::Minimax;
    double requested_energy_cutoff_kjmol = 0.0;
    double requested_hard_mask_energy_kjmol = 0.0;
    std::string cube_io_mode = "streaming_transpose";
    std::size_t cube_value_storage_bytes = 0;
    std::string edge_cache_mode = "none";
    std::size_t edge_cache_cached_nodes = 0;
    std::size_t edge_cache_cached_edges = 0;
    std::size_t edge_cache_payload_bytes = 0;
    std::size_t edge_cache_hits = 0;
    std::size_t edge_cache_misses = 0;
    double search_wall_seconds = 0.0;
    double search_cpu_seconds = 0.0;
    double bypass_search_wall_seconds = 0.0;
    double bypass_search_cpu_seconds = 0.0;
    bool reverse_path_cache_hit = false;
    int candidate_rank = 1;
    int requested_k_paths = 1;
    int returned_k_paths = 1;
    double minimum_candidate_hausdorff_angstrom = 0.0;
    double maximum_candidate_overlap_fraction = 0.0;
    std::size_t k_path_searches_attempted = 1;
    bool k_path_search_budget_exhausted = false;
    std::string search_strategy = "forward";
    std::size_t bidirectional_meeting_candidates = 0;
    std::size_t bidirectional_successful_joins = 0;
    int coarse_factor = 1;
    double refine_radius_angstrom = 0.0;
    std::string coarse_fine_status = "not_requested";
    std::array<int, 3> coarse_dimensions = {0, 0, 0};
    std::size_t coarse_path_points = 0;
    std::size_t corridor_nodes = 0;
    double coarse_guidance_barrier_kjmol = 0.0;
    bool coarse_guidance_barrier_available = false;
    bool coarse_corridor_used = false;
    bool coarse_fallback_full_grid = false;
    long peak_rss_kib_at_validation = -1;
    bool lower_unspecified_bypass_found = false;
    double lower_unspecified_bypass_barrier_kjmol
        = std::numeric_limits<double>::infinity();
    int frames = 32;
    std::string smoothing = "none";
    double simplification_tolerance_kjmol = 0.0;
    double path_lambda = 500.0;
    double z_upper = 0.0;
    const BasinLabelGrid* basin_labels = nullptr;
    const HardMaskClearanceField* hard_mask_clearance = nullptr;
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
    bool ordered_basin_ts_sequence = false;
    std::vector<std::string> warnings;
};

PathValidationSummary validate_discrete_path(
    const PathGraph& graph,
    const DiscretePath& path,
    const PathExportInputs& inputs,
    const std::vector<std::uint8_t>& requested_ts_mask);

std::size_t validate_path_export_geometry(
    const PathGraph& graph,
    const DiscretePath& path,
    const PathExportInputs& inputs,
    const std::vector<std::uint8_t>& requested_ts_mask,
    PathSmoothingResult* smoothing_result = nullptr);

void write_path_outputs(
    const PathGraph& graph,
    const DiscretePath& path,
    const PathExportInputs& inputs,
    const std::vector<std::uint8_t>& requested_ts_mask,
    const PathValidationSummary& validation);

#endif
