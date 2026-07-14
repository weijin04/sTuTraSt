#ifndef TUTRAST_BASIN_LABELS_H
#define TUTRAST_BASIN_LABELS_H

#include "cluster.h"
#include "transition_state.h"

#include <array>
#include <cstdint>
#include <string>
#include <vector>

struct BasinLabelGrid {
    std::array<int, 3> dimensions = {0, 0, 0};
    std::string source_grid_sha256;
    std::vector<int> basin_ids;
    std::vector<int> ts_group_ids;
    std::vector<std::uint8_t> ts_flags;
    std::vector<double> energies_kjmol;

    std::size_t index(int x, int y, int z) const;
    bool valid() const;
};

void write_basin_labels(const std::string& path,
                        const std::string& source_grid_path,
                        const Grid& grid,
                        const ClusterManager& clusters,
                        const TransitionStateManager& transition_states);

BasinLabelGrid read_basin_labels(const std::string& path);

#endif
