#include "potential_grid.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace {

int wrap_index(int value, int dimension) {
    const int remainder = value % dimension;
    return remainder < 0 ? remainder + dimension : remainder;
}

}  // namespace

PotentialGrid::PotentialGrid(GridGeometry geometry,
                             std::vector<double> energy_kjmol,
                             std::vector<double> invalid_sentinels,
                             std::vector<std::uint8_t> spatial_mask)
    : geometry_(std::move(geometry)),
      energy_kjmol_(std::move(energy_kjmol)),
      invalid_sentinels_(std::move(invalid_sentinels)),
      spatial_mask_(std::move(spatial_mask)) {
    const std::size_t expected = static_cast<std::size_t>(geometry_.dimensions[0])
                               * static_cast<std::size_t>(geometry_.dimensions[1])
                               * static_cast<std::size_t>(geometry_.dimensions[2]);
    if (energy_kjmol_.size() != expected) {
        throw std::invalid_argument("potential value count does not match grid dimensions");
    }
    if (!spatial_mask_.empty() && spatial_mask_.size() != expected) {
        throw std::invalid_argument("spatial mask size does not match grid dimensions");
    }
}

PotentialGrid PotentialGrid::from_cube_rows(
    GridGeometry geometry,
    const std::vector<std::vector<double>>& rows,
    std::vector<double> invalid_sentinels) {
    std::vector<double> values;
    values.reserve(static_cast<std::size_t>(geometry.dimensions[0])
                 * static_cast<std::size_t>(geometry.dimensions[1])
                 * static_cast<std::size_t>(geometry.dimensions[2]));
    for (const auto& row : rows) {
        values.insert(values.end(), row.begin(), row.end());
    }
    return PotentialGrid(std::move(geometry), std::move(values),
                         std::move(invalid_sentinels));
}

std::size_t PotentialGrid::index(int x, int y, int z) const {
    const int nx = geometry_.dimensions[0];
    const int ny = geometry_.dimensions[1];
    const int nz = geometry_.dimensions[2];
    const int wrapped_x = wrap_index(x, nx);
    const int wrapped_y = wrap_index(y, ny);
    const int wrapped_z = wrap_index(z, nz);
    return static_cast<std::size_t>(wrapped_x)
         + static_cast<std::size_t>(nx)
         * (static_cast<std::size_t>(wrapped_y)
         + static_cast<std::size_t>(ny) * static_cast<std::size_t>(wrapped_z));
}

bool PotentialGrid::value_is_invalid(double value) const {
    if (!std::isfinite(value)) {
        return true;
    }
    return std::any_of(invalid_sentinels_.begin(), invalid_sentinels_.end(),
                       [value](double sentinel) { return value == sentinel; });
}

double PotentialGrid::energy_at(int x, int y, int z) const {
    return energy_kjmol_[index(x, y, z)];
}

bool PotentialGrid::node_accessible(int x, int y, int z,
                                    double hard_mask_energy) const {
    const std::size_t node = index(x, y, z);
    if (!spatial_mask_.empty() && spatial_mask_[node] == 0) {
        return false;
    }
    const double value = energy_kjmol_[node];
    return !value_is_invalid(value) && value <= hard_mask_energy;
}

EnergySample PotentialGrid::interpolate(
    const std::array<double, 3>& coordinate,
    double hard_mask_energy) const {
    std::array<int, 3> lower = {};
    std::array<double, 3> fraction = {};
    for (int axis = 0; axis < 3; ++axis) {
        const double base = std::floor(coordinate[axis]);
        lower[axis] = static_cast<int>(base);
        fraction[axis] = coordinate[axis] - base;
    }

    double result = 0.0;
    for (int dz = 0; dz <= 1; ++dz) {
        const double wz = dz == 0 ? 1.0 - fraction[2] : fraction[2];
        for (int dy = 0; dy <= 1; ++dy) {
            const double wy = dy == 0 ? 1.0 - fraction[1] : fraction[1];
            for (int dx = 0; dx <= 1; ++dx) {
                const double wx = dx == 0 ? 1.0 - fraction[0] : fraction[0];
                const double weight = wx * wy * wz;
                if (weight == 0.0) {
                    continue;
                }
                const int x = lower[0] + dx;
                const int y = lower[1] + dy;
                const int z = lower[2] + dz;
                const std::size_t node = index(x, y, z);
                const double value = energy_kjmol_[node];
                if ((!spatial_mask_.empty() && spatial_mask_[node] == 0)
                    || value_is_invalid(value)) {
                    return {value, false};
                }
                result += weight * value;
            }
        }
    }
    return {result, std::isfinite(result) && result <= hard_mask_energy};
}
