#include "basin_labels.h"
#include "sha256.h"

#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

std::size_t BasinLabelGrid::index(int x, int y, int z) const {
    if (x < 0 || y < 0 || z < 0 || x >= dimensions[0]
        || y >= dimensions[1] || z >= dimensions[2]) {
        throw std::out_of_range("basin-label coordinate is outside the grid");
    }
    return static_cast<std::size_t>(x)
         + static_cast<std::size_t>(dimensions[0])
         * (static_cast<std::size_t>(y)
         + static_cast<std::size_t>(dimensions[1]) * static_cast<std::size_t>(z));
}

bool BasinLabelGrid::valid() const {
    if (dimensions[0] <= 0 || dimensions[1] <= 0 || dimensions[2] <= 0) return false;
    const std::size_t nx = static_cast<std::size_t>(dimensions[0]);
    const std::size_t ny = static_cast<std::size_t>(dimensions[1]);
    const std::size_t nz = static_cast<std::size_t>(dimensions[2]);
    if (nx > std::numeric_limits<std::size_t>::max() / ny
        || nx * ny > std::numeric_limits<std::size_t>::max() / nz) return false;
    const std::size_t count = nx * ny * nz;
    if (source_grid_sha256.size() != 64
        || source_grid_sha256.find_first_not_of("0123456789abcdef") != std::string::npos
        || basin_ids.size() != count || ts_group_ids.size() != count
        || ts_flags.size() != count || energies_kjmol.size() != count) return false;
    for (std::size_t node = 0; node < count; ++node) {
        if (basin_ids[node] < 0 || ts_group_ids[node] < 0 || ts_flags[node] > 1
            || (ts_group_ids[node] > 0 && ts_flags[node] == 0)) return false;
    }
    return true;
}

void write_basin_labels(const std::string& path,
                        const std::string& source_grid_path,
                        const Grid& grid,
                        const ClusterManager& clusters,
                        const TransitionStateManager& transition_states) {
    BasinLabelGrid labels;
    labels.dimensions = {grid.nx(), grid.ny(), grid.nz()};
    labels.source_grid_sha256 = sha256_file(source_grid_path);
    const std::size_t count = static_cast<std::size_t>(grid.nx())
                            * grid.ny() * grid.nz();
    labels.basin_ids.assign(count, 0);
    labels.ts_group_ids.assign(count, 0);
    labels.ts_flags.assign(count, 0);
    labels.energies_kjmol.assign(count, 0.0);
    for (int z = 0; z < grid.nz(); ++z)
        for (int y = 0; y < grid.ny(); ++y)
            for (int x = 0; x < grid.nx(); ++x)
                labels.energies_kjmol[labels.index(x, y, z)] = grid.energy_at(x, y, z);
    for (const auto& cluster : clusters.clusters()) {
        for (const auto& point : cluster.points) {
            const std::size_t node = labels.index(point.x, point.y, point.z);
            if (labels.basin_ids[node] != 0 && labels.basin_ids[node] != cluster.id) {
                throw std::runtime_error("cluster points overlap while exporting basin labels");
            }
            labels.basin_ids[node] = cluster.id;
            if (point.ts_flag != 0) labels.ts_flags[node] = 1;
        }
    }
    const auto& groups = transition_states.ts_groups();
    for (std::size_t group = 0; group < groups.size(); ++group) {
        for (const auto& point : groups[group].points) {
            const std::size_t node = labels.index(point.x, point.y, point.z);
            const int group_id = static_cast<int>(group) + 1;
            if (labels.ts_group_ids[node] != 0 && labels.ts_group_ids[node] != group_id) {
                throw std::runtime_error("TS groups overlap while exporting basin labels");
            }
            labels.ts_group_ids[node] = group_id;
            labels.ts_flags[node] = 1;
        }
    }
    std::ofstream file(path);
    if (!file) throw std::runtime_error("cannot write basin-label sidecar: " + path);
    file << "# sTuTraSt basin labels v1\n"
         << "# dimensions " << grid.nx() << ' ' << grid.ny() << ' ' << grid.nz() << '\n'
         << "# grid_sha256 " << labels.source_grid_sha256 << '\n'
         << "grid_i,grid_j,grid_k,basin_id,ts_group_id,is_ts,energy_kjmol\n"
         << std::scientific << std::setprecision(17);
    for (int z = 0; z < grid.nz(); ++z) {
        for (int y = 0; y < grid.ny(); ++y) {
            for (int x = 0; x < grid.nx(); ++x) {
                const std::size_t node = labels.index(x, y, z);
                file << x << ',' << y << ',' << z << ',' << labels.basin_ids[node]
                     << ',' << labels.ts_group_ids[node] << ','
                     << static_cast<int>(labels.ts_flags[node]) << ','
                     << labels.energies_kjmol[node] << '\n';
            }
        }
    }
    if (!file) throw std::runtime_error("failed while writing basin-label sidecar: " + path);
}

BasinLabelGrid read_basin_labels(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open basin-label sidecar: " + path);
    BasinLabelGrid labels;
    std::string line;
    if (!std::getline(file, line) || line != "# sTuTraSt basin labels v1") {
        throw std::runtime_error("unsupported basin-label sidecar header");
    }
    if (!std::getline(file, line)) throw std::runtime_error("basin-label dimensions are missing");
    std::istringstream dimensions(line);
    std::string hash, keyword, extra;
    if (!(dimensions >> hash >> keyword >> labels.dimensions[0]
                     >> labels.dimensions[1] >> labels.dimensions[2])
        || hash != "#" || keyword != "dimensions" || (dimensions >> extra)) {
        throw std::runtime_error("invalid basin-label dimensions header");
    }
    if (!std::getline(file, line)) throw std::runtime_error("basin-label grid hash is missing");
    std::istringstream hash_line(line);
    std::string hash_keyword;
    if (!(hash_line >> hash >> hash_keyword >> labels.source_grid_sha256)
        || hash != "#" || hash_keyword != "grid_sha256" || (hash_line >> extra)
        || labels.source_grid_sha256.size() != 64
        || labels.source_grid_sha256.find_first_not_of("0123456789abcdef") != std::string::npos) {
        throw std::runtime_error("invalid basin-label grid hash header");
    }
    if (!std::getline(file, line)
        || line != "grid_i,grid_j,grid_k,basin_id,ts_group_id,is_ts,energy_kjmol") {
        throw std::runtime_error("invalid basin-label CSV columns");
    }
    if (labels.dimensions[0] <= 0 || labels.dimensions[1] <= 0 || labels.dimensions[2] <= 0) {
        throw std::runtime_error("invalid basin-label grid dimensions");
    }
    const std::size_t nx = static_cast<std::size_t>(labels.dimensions[0]);
    const std::size_t ny = static_cast<std::size_t>(labels.dimensions[1]);
    const std::size_t nz = static_cast<std::size_t>(labels.dimensions[2]);
    if (nx > std::numeric_limits<std::size_t>::max() / ny
        || nx * ny > std::numeric_limits<std::size_t>::max() / nz) {
        throw std::runtime_error("basin-label grid dimensions overflow addressable memory");
    }
    const std::size_t count = nx * ny * nz;
    labels.basin_ids.assign(count, -1);
    labels.ts_group_ids.assign(count, -1);
    labels.ts_flags.assign(count, 2);
    labels.energies_kjmol.assign(count, 0.0);
    std::size_t rows = 0;
    while (std::getline(file, line)) {
        if (line.empty()) continue;
        for (char& character : line) if (character == ',') character = ' ';
        int x=0, y=0, z=0, basin=0, group=0, is_ts=0;
        double energy=0.0;
        std::istringstream row(line);
        if (!(row >> x >> y >> z >> basin >> group >> is_ts >> energy) || (row >> extra)
            || basin < 0 || group < 0 || (is_ts != 0 && is_ts != 1)) {
            throw std::runtime_error("invalid basin-label row " + std::to_string(rows + 5));
        }
        const std::size_t node = labels.index(x, y, z);
        if (labels.basin_ids[node] != -1) {
            throw std::runtime_error("duplicate basin-label grid coordinate");
        }
        labels.basin_ids[node] = basin;
        labels.ts_group_ids[node] = group;
        labels.ts_flags[node] = static_cast<std::uint8_t>(is_ts);
        labels.energies_kjmol[node] = energy;
        ++rows;
    }
    if (rows != count || !labels.valid()) {
        throw std::runtime_error("basin-label sidecar does not cover the complete grid");
    }
    return labels;
}
