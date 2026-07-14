#include "path_io.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

bool blank(const std::string& line) {
    return line.find_first_not_of(" \t\r") == std::string::npos;
}

void reject_extra(std::istringstream& stream, const std::string& path, int line_number) {
    std::string extra;
    if (stream >> extra) {
        throw std::runtime_error(path + ":" + std::to_string(line_number)
                                 + ": unexpected extra field '" + extra + "'");
    }
}

int ts_coordinate(double value, int index_origin,
                  const std::string& path, int line_number) {
    const double shifted = value + 0.5;
    const long rounded = std::lround(shifted);
    if (!std::isfinite(value) || std::abs(shifted - rounded) > 1.0e-7
        || rounded < std::numeric_limits<int>::min()
        || rounded > std::numeric_limits<int>::max()) {
        throw std::runtime_error(path + ":" + std::to_string(line_number)
                                 + ": TS coordinate is not a legacy half-grid coordinate");
    }
    return static_cast<int>(rounded) - index_origin;
}

}  // namespace

std::vector<LegacyBasisSite> read_legacy_basis(const std::string& path, int index_origin) {
    if (index_origin != 0 && index_origin != 1) {
        throw std::invalid_argument("legacy index origin must be zero or one");
    }
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open basis file: " + path);
    std::vector<LegacyBasisSite> sites;
    std::string line;
    int line_number = 0;
    while (std::getline(file, line)) {
        ++line_number;
        if (blank(line)) continue;
        LegacyBasisSite site;
        site.basis_id = static_cast<int>(sites.size()) + 1;
        std::istringstream stream(line);
        if (!(stream >> site.grid[0] >> site.grid[1] >> site.grid[2]
                     >> site.tunnel_id >> site.basin_id)) {
            throw std::runtime_error(path + ":" + std::to_string(line_number)
                                     + ": expected five basis fields");
        }
        reject_extra(stream, path, line_number);
        for (int& coordinate : site.grid) coordinate -= index_origin;
        sites.push_back(site);
    }
    if (sites.empty()) throw std::runtime_error("basis file contains no sites: " + path);
    return sites;
}

std::map<int, LegacyTransitionRegion> read_legacy_ts_regions(
    const std::string& path, int index_origin) {
    if (index_origin != 0 && index_origin != 1) {
        throw std::invalid_argument("legacy index origin must be zero or one");
    }
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open TS file: " + path);
    std::map<int, LegacyTransitionRegion> regions;
    std::string line;
    int line_number = 0;
    while (std::getline(file, line)) {
        ++line_number;
        if (blank(line)) continue;
        int group = 0;
        double energy = 0.0;
        double zero = 0.0;
        double x = 0.0, y = 0.0, z = 0.0;
        std::istringstream stream(line);
        if (!(stream >> group >> energy >> zero >> x >> y >> z)) {
            throw std::runtime_error(path + ":" + std::to_string(line_number)
                                     + ": expected six TS fields");
        }
        reject_extra(stream, path, line_number);
        if (group <= 0 || !std::isfinite(energy) || zero != 0.0) {
            throw std::runtime_error(path + ":" + std::to_string(line_number)
                                     + ": invalid TS group, energy, or reserved field");
        }
        auto [iterator, inserted] = regions.emplace(group, LegacyTransitionRegion{});
        auto& region = iterator->second;
        if (inserted) {
            region.ts_group_id = group;
            region.reported_min_energy_kjmol = energy;
            region.reported_max_energy_kjmol = energy;
        } else {
            region.reported_min_energy_kjmol = std::min(region.reported_min_energy_kjmol, energy);
            region.reported_max_energy_kjmol = std::max(region.reported_max_energy_kjmol, energy);
        }
        region.grid_points.push_back({ts_coordinate(x, index_origin, path, line_number),
                                      ts_coordinate(y, index_origin, path, line_number),
                                      ts_coordinate(z, index_origin, path, line_number)});
    }
    if (regions.empty()) throw std::runtime_error("TS file contains no regions: " + path);
    for (auto& [unused, region] : regions) {
        (void)unused;
        std::sort(region.grid_points.begin(), region.grid_points.end());
        region.grid_points.erase(
            std::unique(region.grid_points.begin(), region.grid_points.end()),
            region.grid_points.end());
    }
    return regions;
}

std::vector<LegacyPathProcess> read_legacy_processes(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open processes file: " + path);
    std::vector<LegacyPathProcess> processes;
    std::string line;
    int line_number = 0;
    while (std::getline(file, line)) {
        ++line_number;
        if (blank(line)) continue;
        LegacyPathProcess process;
        process.row_id = static_cast<int>(processes.size()) + 1;
        std::istringstream stream(line);
        if (!(stream >> process.from_basis >> process.to_basis >> process.rate_per_s
                     >> process.crossing.a >> process.crossing.b >> process.crossing.c
                     >> process.ts_crossing.a >> process.ts_crossing.b >> process.ts_crossing.c
                     >> process.tunnel_id >> process.ts_group_id
                     >> process.from_basin_id >> process.to_basin_id)) {
            throw std::runtime_error(path + ":" + std::to_string(line_number)
                                     + ": expected thirteen process fields");
        }
        reject_extra(stream, path, line_number);
        if (process.from_basis <= 0 || process.to_basis <= 0
            || process.ts_group_id <= 0 || !std::isfinite(process.rate_per_s)
            || process.rate_per_s < 0.0) {
            throw std::runtime_error(path + ":" + std::to_string(line_number)
                                     + ": invalid process identifiers or rate");
        }
        processes.push_back(process);
    }
    if (processes.empty()) throw std::runtime_error("processes file contains no edges: " + path);
    return processes;
}
