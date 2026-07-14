#include "path_command.h"

#include "cube_parser.h"
#include "basin_labels.h"
#include "bidirectional_path_search.h"
#include "coarse_path_search.h"
#include "k_path_search.h"
#include "minimax_search.h"
#include "path_export.h"
#include "path_endpoints.h"
#include "path_io.h"
#include "path_quality.h"
#include "potential_grid.h"
#include "sha256.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cctype>
#include <ctime>
#include <cmath>
#include <limits>
#include <map>
#include <ostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <utility>
#include <vector>

namespace {

struct Options {
    std::string grid;
    std::string basis;
    std::string ts;
    std::string processes;
    std::string basin_labels;
    std::string output_prefix = "path";
    std::string probe_label = "X";
    std::string force_field_id = "UFF+Greathouse/uff-greathouse-v1";
    std::string charge_version = "not_applicable-neutral-noble-gas-probe";
    std::string electrostatics_method = "not_included-lennard-jones-grid-only";
    std::string framework;
    std::string alignment_selection;
    std::string displacement_selection;
    int ts_group = 0;
    int from_basin = 0;
    int to_basin = 0;
    int neighbors = 26;
    int energy_unit = 1;
    int k_paths = 1;
    int coarse_factor = 1;
    int index_origin = 0;
    int frames = 32;
    bool all_processes = false;
    bool bidirectional = false;
    bool edge_cache = false;
    bool refine_radius_set = false;
    double hard_mask_energy = 1.0e6;
    double energy_cutoff = 1.0e6;
    double edge_spacing = 0.0;
    double smooth_tolerance = 0.0;
    double path_lambda = 500.0;
    double z_upper = 0.0;
    double refine_radius = 0.0;
    PathMetric metric = PathMetric::Minimax;
    std::string smooth = "none";
};

int integer(const std::string& text, const std::string& option) {
    std::size_t consumed = 0;
    const long value = std::stol(text, &consumed);
    if (consumed != text.size() || value < std::numeric_limits<int>::min()
        || value > std::numeric_limits<int>::max()) {
        throw std::invalid_argument(option + " requires an integer");
    }
    return static_cast<int>(value);
}

double number(const std::string& text, const std::string& option) {
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value)) {
        throw std::invalid_argument(option + " requires a finite number");
    }
    return value;
}

int energy_unit(const std::string& value) {
    if (value == "kJ/mol") return 1;
    if (value == "kcal/mol") return 2;
    if (value == "Ry") return 3;
    if (value == "eV") return 4;
    if (value == "Hartree") return 5;
    if (value == "K") return 6;
    throw std::invalid_argument(
        "--energy-unit must be kJ/mol, kcal/mol, Ry, eV, Hartree, or K");
}

Options parse_options(int argc, char** argv) {
    Options options;
    for (int index = 2; index < argc; ++index) {
        const std::string option = argv[index];
        auto value = [&]() -> std::string {
            if (++index >= argc) throw std::invalid_argument(option + " requires a value");
            return argv[index];
        };
        if (option == "--grid") options.grid = value();
        else if (option == "--basis") options.basis = value();
        else if (option == "--ts") options.ts = value();
        else if (option == "--processes") options.processes = value();
        else if (option == "--basin-labels") options.basin_labels = value();
        else if (option == "--output-prefix") options.output_prefix = value();
        else if (option == "--force-field-id") options.force_field_id = value();
        else if (option == "--charge-version") options.charge_version = value();
        else if (option == "--electrostatics-method") {
            options.electrostatics_method = value();
        }
        else if (option == "--ts-group") options.ts_group = integer(value(), option);
        else if (option == "--from-basin") options.from_basin = integer(value(), option);
        else if (option == "--to-basin") options.to_basin = integer(value(), option);
        else if (option == "--all-processes") options.all_processes = true;
        else if (option == "--bidirectional") options.bidirectional = true;
        else if (option == "--edge-cache") {
            const std::string mode = value();
            if (mode == "all") options.edge_cache = true;
            else if (mode != "none") {
                throw std::invalid_argument("--edge-cache must be none or all");
            }
        }
        else if (option == "--neighbors") options.neighbors = integer(value(), option);
        else if (option == "--energy-unit") options.energy_unit = energy_unit(value());
        else if (option == "--k-paths") options.k_paths = integer(value(), option);
        else if (option == "--coarse-factor") options.coarse_factor = integer(value(), option);
        else if (option == "--index-origin") options.index_origin = integer(value(), option);
        else if (option == "--energy-cutoff") options.energy_cutoff = number(value(), option);
        else if (option == "--hard-mask-energy") options.hard_mask_energy = number(value(), option);
        else if (option == "--edge-sampling-spacing") options.edge_spacing = number(value(), option);
        else if (option == "--metric") {
            const std::string selected = value();
            if (selected == "minimax") options.metric = PathMetric::Minimax;
            else if (selected == "lexicographic") options.metric = PathMetric::Lexicographic;
            else throw std::invalid_argument("--metric must be minimax or lexicographic");
        } else if (option == "--smooth") options.smooth = value();
        else if (option == "--probe") {
            const std::string probe = value();
            if (probe == "Kr" || probe == "Xe") options.probe_label = probe;
            else if (probe != "custom") throw std::invalid_argument("--probe must be Kr, Xe, or custom");
        } else if (option == "--probe-label") options.probe_label = value();
        else if (option == "--frames") {
            options.frames = integer(value(), option);
        }
        else if (option == "--refine-radius") {
            options.refine_radius = number(value(), option);
            options.refine_radius_set = true;
        }
        else if (option == "--smooth-tolerance") {
            options.smooth_tolerance = number(value(), option);
        }
        else if (option == "--framework") options.framework = value();
        else if (option == "--align-selection") options.alignment_selection = value();
        else if (option == "--displace-selection") options.displacement_selection = value();
        else if (option == "--path-lambda") options.path_lambda = number(value(), option);
        else if (option == "--z-upper") options.z_upper = number(value(), option);
        else {
            throw std::invalid_argument("unknown path option: " + option);
        }
    }
    if (options.grid.empty() || options.basis.empty() || options.ts.empty()
        || options.processes.empty()) {
        throw std::invalid_argument("path requires --grid, --basis, --ts, and --processes");
    }
    const bool endpoint_selector = options.from_basin != 0 || options.to_basin != 0;
    if (endpoint_selector && (options.from_basin <= 0 || options.to_basin <= 0)) {
        throw std::invalid_argument("--from-basin and --to-basin must be supplied together and be positive");
    }
    if (options.ts_group < 0) throw std::invalid_argument("--ts-group must be positive");
    if (!options.all_processes && options.ts_group == 0 && !endpoint_selector) {
        throw std::invalid_argument(
            "path requires --ts-group, both basin selectors, or --all-processes");
    }
    if (options.all_processes && (options.ts_group != 0 || endpoint_selector)) {
        throw std::invalid_argument("--all-processes cannot be combined with edge selectors");
    }
    if (options.neighbors != 6 && options.neighbors != 18 && options.neighbors != 26) {
        throw std::invalid_argument("--neighbors must be 6, 18, or 26");
    }
    if (options.index_origin != 0 && options.index_origin != 1) {
        throw std::invalid_argument("--index-origin must be 0 or 1");
    }
    if (options.k_paths < 1 || options.k_paths > 64) {
        throw std::invalid_argument("--k-paths must be between 1 and 64");
    }
    if (options.coarse_factor < 1 || options.coarse_factor > 64) {
        throw std::invalid_argument("--coarse-factor must be between 1 and 64");
    }
    if (options.coarse_factor == 1 && options.refine_radius_set) {
        throw std::invalid_argument("--refine-radius requires --coarse-factor above 1");
    }
    if (options.coarse_factor > 1 && options.k_paths > 1) {
        throw std::invalid_argument(
            "coarse/fine refinement and multi-path generation cannot yet be combined");
    }
    if (options.bidirectional && options.k_paths > 1) {
        throw std::invalid_argument(
            "bidirectional TS joining and multi-path generation cannot yet be combined");
    }
    if (options.bidirectional && options.coarse_factor > 1) {
        throw std::invalid_argument(
            "bidirectional TS joining and coarse/fine refinement cannot yet be combined");
    }
    if (options.smooth != "none" && options.smooth != "energy-aware-spline") {
        throw std::invalid_argument("--smooth must be none or energy-aware-spline");
    }
    if (options.frames < 20 || options.frames > 200) {
        throw std::invalid_argument("--frames must be between 20 and 200");
    }
    if (options.framework.empty()
        && (!options.alignment_selection.empty()
            || !options.displacement_selection.empty())) {
        throw std::invalid_argument("atom selections require --framework");
    }
    if (options.hard_mask_energy < 0.0 || options.energy_cutoff < 0.0
        || options.edge_spacing < 0.0 || options.smooth_tolerance < 0.0
        || options.path_lambda <= 0.0 || options.z_upper < 0.0
        || (options.refine_radius_set && options.refine_radius <= 0.0)
        || options.probe_label.empty()
        || options.force_field_id.empty() || options.charge_version.empty()
        || options.electrostatics_method.empty()) {
        throw std::invalid_argument(
            "path energies/spacing must be nonnegative and provenance labels nonempty");
    }
    if (options.probe_label.size() > 4
        || !std::all_of(options.probe_label.begin(), options.probe_label.end(),
                        [](unsigned char character) { return std::isalnum(character) != 0; })) {
        throw std::invalid_argument("--probe-label must contain 1-4 alphanumeric characters");
    }
    return options;
}

bool endpoint_matches(const LegacyPathProcess& process, int selector, bool from) {
    return selector == (from ? process.from_basis : process.to_basis)
        || selector == (from ? process.from_basin_id : process.to_basin_id);
}

std::vector<LegacyPathProcess> select_processes(
    const Options& options, const std::vector<LegacyPathProcess>& all) {
    if (options.all_processes) return all;
    std::vector<LegacyPathProcess> selected;
    for (const auto& process : all) {
        if (options.ts_group != 0 && process.ts_group_id != options.ts_group) continue;
        if (options.from_basin != 0
            && (!endpoint_matches(process, options.from_basin, true)
                || !endpoint_matches(process, options.to_basin, false))) continue;
        selected.push_back(process);
    }
    if (selected.empty()) throw std::invalid_argument("no process matches the requested TS/basin selectors");
    if (selected.size() != 1) {
        std::ostringstream message;
        message << "selectors match " << selected.size()
                << " directed process rows; add --from-basin and --to-basin to disambiguate (rows";
        for (const auto& process : selected) message << ' ' << process.row_id;
        message << ')';
        throw std::invalid_argument(message.str());
    }
    return selected;
}

NeighborConnectivity connectivity(int value) {
    if (value == 6) return NeighborConnectivity::Six;
    if (value == 18) return NeighborConnectivity::Eighteen;
    return NeighborConnectivity::TwentySix;
}

void validate_grid_coordinate(const std::array<int, 3>& coordinate,
                              const std::array<int, 3>& dimensions,
                              const std::string& description) {
    for (int axis = 0; axis < 3; ++axis) {
        if (coordinate[axis] < 0 || coordinate[axis] >= dimensions[axis]) {
            throw std::invalid_argument(description + " lies outside the cube grid");
        }
    }
}

struct SolvedPath {
    DiscretePath path;
    PathExportInputs inputs;
    std::vector<std::uint8_t> ts_mask;
    PathValidationSummary validation;
};

using PathCacheKey = std::tuple<PathNodeIndex, PathNodeIndex, int, int, int, int>;

struct CachedPathQc {
    DiscretePath path;
    bool lower_bypass_found = false;
    double lower_bypass_barrier_kjmol = std::numeric_limits<double>::infinity();
};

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

int run_path_command(int argc, char** argv, std::ostream& out, std::ostream& err) {
    try {
        const Options options = parse_options(argc, argv);
        std::optional<PotentialGrid> parsed_grid
            = CubeParser::parse_streaming_grid(options.grid, options.energy_unit);
        if (!parsed_grid.has_value()) {
            throw std::runtime_error("failed to parse path cube: " + options.grid);
        }
        PotentialGrid grid = std::move(*parsed_grid);
        const std::array<int, 3> dimensions = grid.geometry().dimensions;
        PathGraphOptions graph_options;
        graph_options.connectivity = connectivity(options.neighbors);
        graph_options.hard_mask_energy_kjmol = std::min(
            options.hard_mask_energy, options.energy_cutoff);
        graph_options.edge_sampling_spacing_angstrom = options.edge_spacing;
        graph_options.cache_validated_edges = options.edge_cache;
        PathGraph graph(grid, graph_options);
        const HardMaskClearanceField hard_mask_clearance
            = compute_hard_mask_clearance(graph);

        const auto basis = read_legacy_basis(options.basis, options.index_origin);
        const auto regions = read_legacy_ts_regions(options.ts, options.index_origin);
        const auto processes = read_legacy_processes(options.processes);
        const std::optional<BasinLabelGrid> basin_labels = options.basin_labels.empty()
            ? std::optional<BasinLabelGrid>{}
            : std::optional<BasinLabelGrid>{read_basin_labels(options.basin_labels)};
        if (basin_labels.has_value() && basin_labels->dimensions != dimensions) {
            throw std::invalid_argument("basin-label sidecar dimensions differ from the cube");
        }
        if (basin_labels.has_value()
            && basin_labels->source_grid_sha256 != sha256_file(options.grid)) {
            throw std::invalid_argument("basin-label sidecar was generated from a different cube");
        }
        const auto selected = select_processes(options, processes);
        std::vector<SolvedPath> solved;
        solved.reserve(selected.size() * static_cast<std::size_t>(options.k_paths));
        std::map<PathCacheKey, CachedPathQc> reverse_cache;
        for (const auto& process : selected) {
            if (process.from_basis > static_cast<int>(basis.size())
                || process.to_basis > static_cast<int>(basis.size())) {
                throw std::invalid_argument("process row " + std::to_string(process.row_id)
                                            + " references a missing basis row");
            }
            const auto region_iterator = regions.find(process.ts_group_id);
            if (region_iterator == regions.end()) {
                throw std::invalid_argument("process row " + std::to_string(process.row_id)
                                            + " references a missing TS group");
            }
            const LegacyBasisSite& legacy_start = basis[process.from_basis - 1];
            const LegacyBasisSite& legacy_target = basis[process.to_basis - 1];
            if (legacy_start.basin_id != process.from_basin_id
                || legacy_target.basin_id != process.to_basin_id) {
                throw std::invalid_argument("basis/process basin identifiers are inconsistent");
            }
            validate_grid_coordinate(legacy_start.grid, dimensions, "start basis minimum");
            validate_grid_coordinate(legacy_target.grid, dimensions, "target basis minimum");
            std::vector<std::uint8_t> selected_mask(
                static_cast<std::size_t>(graph.node_count()), 0);
            std::vector<std::uint8_t> forbidden(selected_mask.size(), 0);
            for (const auto& [group_id, region] : regions) {
                for (const auto& point : region.grid_points) {
                    validate_grid_coordinate(
                        point, dimensions, "TS group " + std::to_string(group_id) + " point");
                    const PathNodeIndex node = graph.encode(point[0], point[1], point[2]);
                    if (group_id == process.ts_group_id) selected_mask[node] = 1;
                    else forbidden[node] = 1;
                }
            }
            for (std::size_t node = 0; node < selected_mask.size(); ++node) {
                if (selected_mask[node]) forbidden[node] = 0;
            }
            if (std::none_of(selected_mask.begin(), selected_mask.end(),
                             [](std::uint8_t value) { return value != 0; })) {
                throw std::invalid_argument("selected TS group contains no grid nodes");
            }
            const BasinEndpointChoice start_choice = select_basin_endpoint(
                legacy_start, basin_labels.has_value() ? &*basin_labels : nullptr,
                graph, selected_mask);
            const BasinEndpointChoice target_choice = select_basin_endpoint(
                legacy_target, basin_labels.has_value() ? &*basin_labels : nullptr,
                graph, selected_mask);
            const LegacyBasisSite& start = start_choice.site;
            const LegacyBasisSite& target = target_choice.site;
            PeriodicSearchConstraint constraint;
            constraint.required_target_image = process.crossing;
            constraint.image_extent = std::max({1, std::abs(process.crossing.a) + 1,
                                                std::abs(process.crossing.b) + 1,
                                                std::abs(process.crossing.c) + 1});
            constraint.forbidden_nodes = std::move(forbidden);
            constraint.required_region = selected_mask;
            constraint.require_region_passage = true;
            if (basin_labels.has_value()) {
                std::vector<std::uint8_t> sidecar_ts(selected_mask.size(), 0);
                constraint.pre_region_nodes.assign(selected_mask.size(), 0);
                constraint.post_region_nodes.assign(selected_mask.size(), 0);
                for (std::size_t node = 0; node < selected_mask.size(); ++node) {
                    if (basin_labels->ts_group_ids[node] == process.ts_group_id) {
                        sidecar_ts[node] = 1;
                    }
                    const bool ordinary = basin_labels->ts_group_ids[node] == 0
                                       && basin_labels->ts_flags[node] == 0;
                    if (ordinary && basin_labels->basin_ids[node] == process.from_basin_id) {
                        constraint.pre_region_nodes[node] = 1;
                    }
                    if (ordinary && basin_labels->basin_ids[node] == process.to_basin_id) {
                        constraint.post_region_nodes[node] = 1;
                    }
                }
                if (sidecar_ts != selected_mask) {
                    throw std::invalid_argument(
                        "basin-label TS region differs from TS_data for process row "
                        + std::to_string(process.row_id));
                }
                constraint.enforce_ordered_regions = true;
            }
            const PathNodeIndex start_node = graph.encode(
                start.grid[0], start.grid[1], start.grid[2]);
            const PathNodeIndex target_node = graph.encode(
                target.grid[0], target.grid[1], target.grid[2]);
            const PathCacheKey cache_key{
                start_node, target_node, process.ts_group_id,
                process.crossing.a, process.crossing.b, process.crossing.c};
            const PathCacheKey reverse_key{
                target_node, start_node, process.ts_group_id,
                -process.crossing.a, -process.crossing.b, -process.crossing.c};
            const auto cached = reverse_cache.find(reverse_key);
            const bool reverse_path_cache_hit
                = !options.bidirectional && options.k_paths == 1
                && options.coarse_factor == 1
                && cached != reverse_cache.end();
            KPathSearchResult path_search;
            CoarseFinePathResult coarse_fine;
            BidirectionalPathResult bidirectional;
            double effective_refine_radius = 0.0;
            double search_wall_seconds = 0.0;
            double search_cpu_seconds = 0.0;
            if (reverse_path_cache_hit) {
                path_search.candidates.push_back({
                    reverse_periodic_path(cached->second.path), 0.0, 0.0});
                path_search.searches_attempted = 0;
            } else {
                const auto wall_start = std::chrono::steady_clock::now();
                const std::clock_t cpu_start = std::clock();
                if (options.bidirectional) {
                    bidirectional = search_bidirectional_via_region(
                        graph, start_node, target_node, constraint, options.metric);
                    path_search.searches_attempted
                        = bidirectional.meeting_candidates_tested * 2;
                    if (bidirectional.path.found) {
                        path_search.candidates.push_back({
                            std::move(bidirectional.path), 0.0, 0.0});
                    }
                } else if (options.coarse_factor > 1) {
                    effective_refine_radius = options.refine_radius_set
                        ? options.refine_radius
                        : 2.0 * options.coarse_factor
                            * graph.grid().geometry().shortest_voxel_length();
                    coarse_fine = search_coarse_then_refine(
                        graph, start_node, target_node, constraint, options.metric,
                        options.coarse_factor, effective_refine_radius);
                    path_search.searches_attempted = 1;
                    if (coarse_fine.path.found) {
                        path_search.candidates.push_back({
                            std::move(coarse_fine.path), 0.0, 0.0});
                    }
                } else if (options.k_paths == 1) {
                    DiscretePath path = minimax_search_periodic(
                        graph, start_node, target_node, constraint, options.metric);
                    path_search.searches_attempted = 1;
                    if (path.found) {
                        path_search.candidates.push_back({std::move(path), 0.0, 0.0});
                    }
                } else {
                    path_search = search_topologically_distinct_paths(
                        graph, start_node, target_node, constraint, options.metric,
                        options.k_paths);
                }
                search_wall_seconds = std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - wall_start).count();
                search_cpu_seconds = static_cast<double>(std::clock() - cpu_start)
                                   / CLOCKS_PER_SEC;
            }
            if (path_search.candidates.empty()) {
                throw std::runtime_error("no legal path for process row "
                                         + std::to_string(process.row_id)
                                         + " under the requested mask/crossing constraints");
            }

            const std::string base_output_prefix = options.all_processes
                ? options.output_prefix + "_process_" + std::to_string(process.row_id)
                : options.output_prefix;
            for (std::size_t candidate_index = 0;
                 candidate_index < path_search.candidates.size(); ++candidate_index) {
                KPathCandidate& candidate = path_search.candidates[candidate_index];
                DiscretePath& path = candidate.path;
                bool lower_bypass_found = false;
                double lower_bypass_barrier_kjmol
                    = std::numeric_limits<double>::infinity();
                double bypass_search_wall_seconds = 0.0;
                double bypass_search_cpu_seconds = 0.0;
                if (reverse_path_cache_hit) {
                    lower_bypass_found = cached->second.lower_bypass_found;
                    lower_bypass_barrier_kjmol
                        = cached->second.lower_bypass_barrier_kjmol;
                } else {
                    PeriodicSearchConstraint bypass_constraint;
                    bypass_constraint.required_target_image = process.crossing;
                    bypass_constraint.image_extent = constraint.image_extent;
                    bypass_constraint.forbidden_nodes = selected_mask;
                    const auto bypass_wall_start = std::chrono::steady_clock::now();
                    const std::clock_t bypass_cpu_start = std::clock();
                    const DiscretePath lower_bypass = minimax_search_periodic_bounded(
                        graph, start_node, target_node, bypass_constraint,
                        std::nextafter(path.cost.maximum_energy_kjmol,
                                       -std::numeric_limits<double>::infinity()));
                    bypass_search_wall_seconds = std::chrono::duration<double>(
                        std::chrono::steady_clock::now() - bypass_wall_start).count();
                    bypass_search_cpu_seconds = static_cast<double>(
                        std::clock() - bypass_cpu_start) / CLOCKS_PER_SEC;
                    lower_bypass_found = lower_bypass.found;
                    if (lower_bypass.found) {
                        lower_bypass_barrier_kjmol
                            = lower_bypass.cost.maximum_energy_kjmol;
                    }
                    if (!options.bidirectional && options.k_paths == 1
                        && options.coarse_factor == 1) {
                        reverse_cache.emplace(cache_key, CachedPathQc{
                            path, lower_bypass_found, lower_bypass_barrier_kjmol});
                    }
                }
                PathExportInputs inputs;
            inputs.grid_path = options.grid;
            inputs.basis_path = options.basis;
            inputs.ts_path = options.ts;
            inputs.processes_path = options.processes;
            inputs.basin_labels_path = options.basin_labels;
            inputs.output_prefix = candidate_index == 0
                ? base_output_prefix
                : base_output_prefix + "_candidate_"
                    + std::to_string(candidate_index + 1);
            inputs.probe_label = options.probe_label;
            inputs.framework_cif = options.framework;
            inputs.alignment_selection = options.alignment_selection;
            inputs.displacement_selection = options.displacement_selection;
            inputs.force_field_id = options.force_field_id;
            inputs.charge_version = options.charge_version;
            inputs.electrostatics_method = options.electrostatics_method;
            inputs.start = start;
            inputs.target = target;
            inputs.start_degenerate_minima = start_choice.degenerate_minima;
            inputs.target_degenerate_minima = target_choice.degenerate_minima;
            inputs.process = process;
            inputs.ts_region = region_iterator->second;
            inputs.metric = options.metric;
            inputs.requested_energy_cutoff_kjmol = options.energy_cutoff;
            inputs.requested_hard_mask_energy_kjmol = options.hard_mask_energy;
            inputs.cube_io_mode = "streaming_transpose";
            inputs.cube_value_storage_bytes = grid.node_count() * sizeof(double);
            inputs.search_wall_seconds = search_wall_seconds;
            inputs.search_cpu_seconds = search_cpu_seconds;
            inputs.bypass_search_wall_seconds = bypass_search_wall_seconds;
            inputs.bypass_search_cpu_seconds = bypass_search_cpu_seconds;
            inputs.reverse_path_cache_hit = reverse_path_cache_hit;
            inputs.candidate_rank = static_cast<int>(candidate_index + 1);
            inputs.requested_k_paths = options.k_paths;
            inputs.returned_k_paths
                = static_cast<int>(path_search.candidates.size());
            inputs.minimum_candidate_hausdorff_angstrom
                = candidate.minimum_hausdorff_distance_angstrom;
            inputs.maximum_candidate_overlap_fraction
                = candidate.maximum_overlap_fraction;
            inputs.k_path_searches_attempted = path_search.searches_attempted;
            inputs.k_path_search_budget_exhausted
                = path_search.search_budget_exhausted;
            inputs.search_strategy = options.bidirectional
                ? "bidirectional_ts_join" : "forward";
            inputs.bidirectional_meeting_candidates
                = bidirectional.meeting_candidates_tested;
            inputs.bidirectional_successful_joins
                = bidirectional.successful_joins;
            inputs.coarse_factor = options.coarse_factor;
            inputs.refine_radius_angstrom = effective_refine_radius;
            inputs.coarse_fine_status = coarse_fine.status;
            inputs.coarse_dimensions = coarse_fine.coarse_dimensions;
            inputs.coarse_path_points = coarse_fine.coarse_path_points;
            inputs.corridor_nodes = coarse_fine.corridor_nodes;
            inputs.coarse_guidance_barrier_kjmol
                = coarse_fine.coarse_guidance_barrier_kjmol;
            inputs.coarse_guidance_barrier_available
                = coarse_fine.coarse_guidance_barrier_available;
            inputs.coarse_corridor_used = coarse_fine.corridor_used;
            inputs.coarse_fallback_full_grid = coarse_fine.fallback_full_grid;
            inputs.peak_rss_kib_at_validation = peak_rss_kib();
            inputs.lower_unspecified_bypass_found = lower_bypass_found;
            if (lower_bypass_found) {
                inputs.lower_unspecified_bypass_barrier_kjmol
                    = lower_bypass_barrier_kjmol;
            }
            inputs.basin_labels = basin_labels.has_value() ? &*basin_labels : nullptr;
            inputs.hard_mask_clearance = &hard_mask_clearance;
            inputs.frames = options.frames;
            inputs.smoothing = options.smooth;
            inputs.simplification_tolerance_kjmol = options.smooth_tolerance;
            inputs.path_lambda = options.path_lambda;
            inputs.z_upper = options.z_upper;
            PathValidationSummary validation = validate_discrete_path(
                graph, path, inputs, selected_mask);
            if (!validation.valid) {
                throw std::runtime_error("reconstructed path failed validation for process row "
                                         + std::to_string(process.row_id));
            }
            if (!basin_labels.has_value()) {
                validation.warnings.push_back(
                    "basin interior labels are unavailable in legacy files; only endpoint and TS constraints were audited");
            }
            if (lower_bypass_found) {
                validation.warnings.push_back(
                    "a strictly lower path avoiding the selected TS group exists");
            }
            if (options.framework.empty()) {
                validation.warnings.push_back(
                    "PLUMED export was not requested because --framework was omitted");
            }
            if (candidate_index == 0
                && path_search.candidates.size()
                    < static_cast<std::size_t>(options.k_paths)) {
                validation.warnings.push_back(
                    "fewer topology-distinct paths were found than requested");
            }
            if (path_search.search_budget_exhausted) {
                validation.warnings.push_back(
                    "multi-path deviation-search budget was exhausted");
            }
            solved.push_back({std::move(path), std::move(inputs),
                              selected_mask, std::move(validation)});
            }
        }
        std::vector<std::size_t> export_point_counts;
        std::vector<PathSmoothingResult> smoothing_results;
        export_point_counts.reserve(solved.size());
        smoothing_results.resize(solved.size());
        for (std::size_t index = 0; index < solved.size(); ++index) {
            const auto& result = solved[index];
            export_point_counts.push_back(validate_path_export_geometry(
                graph, result.path, result.inputs, result.ts_mask,
                &smoothing_results[index]));
        }
        for (std::size_t index = 0; index < solved.size(); ++index) {
            auto& result = solved[index];
            const PathGraphCacheStats cache = graph.cache_stats();
            result.inputs.edge_cache_mode = options.edge_cache ? "all" : "none";
            result.inputs.edge_cache_cached_nodes = cache.cached_nodes;
            result.inputs.edge_cache_cached_edges = cache.cached_edges;
            result.inputs.edge_cache_payload_bytes = cache.edge_payload_bytes;
            result.inputs.edge_cache_hits = cache.hits;
            result.inputs.edge_cache_misses = cache.misses;
            write_path_outputs(graph, result.path, result.inputs,
                               result.ts_mask, result.validation);
            out << "path process_row=" << result.inputs.process.row_id
                << " ts_group=" << result.inputs.process.ts_group_id
                << " candidate=" << result.inputs.candidate_rank << '/'
                << result.inputs.returned_k_paths
                << " raw_points=" << result.path.nodes.size()
                << " export_frames=" << export_point_counts[index]
                << " smoothing="
                << (result.inputs.smoothing == "none" ? "not_requested"
                    : smoothing_results[index].fallback ? "fallback"
                    : smoothing_results[index].applied ? "applied" : "not_needed")
                << " reverse_cache="
                << (result.inputs.reverse_path_cache_hit ? "hit" : "miss")
                << " barrier_kjmol=" << result.path.cost.maximum_energy_kjmol
                << " length_angstrom=" << result.path.cost.path_length_angstrom
                << " validation=passed prefix='" << result.inputs.output_prefix << "'\n";
        }
        return 0;
    } catch (const std::exception& error) {
        err << "Error: " << error.what() << '\n';
        return 2;
    }
}
