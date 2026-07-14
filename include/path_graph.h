#ifndef TUTRAST_PATH_GRAPH_H
#define TUTRAST_PATH_GRAPH_H

#include "potential_grid.h"

#include <array>
#include <atomic>
#include <cstdint>
#include <mutex>
#include <unordered_map>
#include <vector>

using PathNodeIndex = std::uint64_t;

enum class NeighborConnectivity {
    Six = 6,
    Eighteen = 18,
    TwentySix = 26,
};

struct PathGraphOptions {
    NeighborConnectivity connectivity = NeighborConnectivity::TwentySix;
    double hard_mask_energy_kjmol = 1.0e6;
    double edge_sampling_spacing_angstrom = 0.0;
    bool cache_validated_edges = false;
};

struct PathGraphCacheStats {
    std::size_t cached_nodes = 0;
    std::size_t cached_edges = 0;
    std::size_t edge_payload_bytes = 0;
    std::size_t hits = 0;
    std::size_t misses = 0;
};

struct PathEdge {
    PathNodeIndex target = 0;
    std::array<int, 3> offset = {0, 0, 0};
    PeriodicImage image_delta;
    double cartesian_length_angstrom = 0.0;
    double maximum_energy_kjmol = 0.0;
    double integrated_energy_kjmol_angstrom = 0.0;
};

class PathGraph {
public:
    PathGraph(const PotentialGrid& grid, PathGraphOptions options);

    const PotentialGrid& grid() const { return grid_; }
    const PathGraphOptions& options() const { return options_; }
    PathNodeIndex node_count() const;
    PathNodeIndex encode(int x, int y, int z) const;
    std::array<int, 3> decode(PathNodeIndex node) const;
    bool node_accessible(PathNodeIndex node) const;
    std::vector<PathEdge> neighbors(PathNodeIndex node) const;
    PathGraphCacheStats cache_stats() const;
    const std::vector<std::array<int, 3>>& neighbor_offsets() const {
        return neighbor_offsets_;
    }

private:
    const PotentialGrid& grid_;
    PathGraphOptions options_;
    std::vector<std::array<int, 3>> neighbor_offsets_;
    mutable std::mutex edge_cache_mutex_;
    mutable std::unordered_map<PathNodeIndex, std::vector<PathEdge>> edge_cache_;
    mutable std::atomic<std::size_t> edge_cache_hits_{0};
    mutable std::atomic<std::size_t> edge_cache_misses_{0};

    PathEdge validate_edge(const std::array<int, 3>& source,
                           const std::array<int, 3>& offset,
                           bool& valid) const;
    std::vector<PathEdge> generate_neighbors(PathNodeIndex node) const;
};

#endif
