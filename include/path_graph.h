#ifndef TUTRAST_PATH_GRAPH_H
#define TUTRAST_PATH_GRAPH_H

#include "potential_grid.h"

#include <array>
#include <cstdint>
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
    const std::vector<std::array<int, 3>>& neighbor_offsets() const {
        return neighbor_offsets_;
    }

private:
    const PotentialGrid& grid_;
    PathGraphOptions options_;
    std::vector<std::array<int, 3>> neighbor_offsets_;

    PathEdge validate_edge(const std::array<int, 3>& source,
                           const std::array<int, 3>& offset,
                           bool& valid) const;
};

#endif
