#ifndef TUTRAST_PATH_IO_H
#define TUTRAST_PATH_IO_H

#include "path_graph.h"

#include <array>
#include <map>
#include <string>
#include <vector>

struct LegacyBasisSite {
    int basis_id = 0;
    std::array<int, 3> grid = {0, 0, 0};
    int tunnel_id = 0;
    int basin_id = 0;
};

struct LegacyTransitionRegion {
    int ts_group_id = 0;
    std::vector<std::array<int, 3>> grid_points;
    double reported_min_energy_kjmol = 0.0;
    double reported_max_energy_kjmol = 0.0;
};

struct LegacyPathProcess {
    int row_id = 0;
    int from_basis = 0;
    int to_basis = 0;
    double rate_per_s = 0.0;
    PeriodicImage crossing;
    PeriodicImage ts_crossing;
    int tunnel_id = 0;
    int ts_group_id = 0;
    int from_basin_id = 0;
    int to_basin_id = 0;
};

std::vector<LegacyBasisSite> read_legacy_basis(const std::string& path, int index_origin = 0);
std::map<int, LegacyTransitionRegion> read_legacy_ts_regions(
    const std::string& path, int index_origin = 0);
std::vector<LegacyPathProcess> read_legacy_processes(const std::string& path);

#endif
