#ifndef TUTRAST_POTENTIAL_GRID_H
#define TUTRAST_POTENTIAL_GRID_H

#include "grid_geometry.h"

#include <array>
#include <cstdint>
#include <limits>
#include <vector>

struct EnergySample {
    double energy_kjmol = std::numeric_limits<double>::quiet_NaN();
    bool accessible = false;
};

class PotentialGrid {
public:
    PotentialGrid(GridGeometry geometry,
                  std::vector<double> energy_kjmol,
                  std::vector<double> invalid_sentinels = {},
                  std::vector<std::uint8_t> spatial_mask = {});

    static PotentialGrid from_cube_rows(
        GridGeometry geometry,
        const std::vector<std::vector<double>>& rows,
        std::vector<double> invalid_sentinels = {});

    const GridGeometry& geometry() const { return geometry_; }
    std::size_t node_count() const { return energy_kjmol_.size(); }
    double energy_at(int x, int y, int z) const;
    bool node_accessible(int x, int y, int z, double hard_mask_energy) const;
    EnergySample interpolate(const std::array<double, 3>& grid_coordinate,
                             double hard_mask_energy) const;

private:
    GridGeometry geometry_;
    std::vector<double> energy_kjmol_;
    std::vector<double> invalid_sentinels_;
    std::vector<std::uint8_t> spatial_mask_;

    std::size_t index(int x, int y, int z) const;
    bool value_is_invalid(double value) const;
};

#endif
