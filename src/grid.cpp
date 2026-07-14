#include "grid.h"
#include <algorithm>
#include <iostream>
#include <cmath>
#include <limits>
#include <cstdlib>
#include <string>

namespace {

bool is_verbose_logging_enabled() {
    static const bool enabled = []() {
        const char* value = std::getenv("TUTRAST_VERBOSE");
        return value != nullptr && std::string(value) == "1";
    }();
    return enabled;
}

}  // namespace

Grid::Grid(const std::array<int, 3>& dimensions) 
    : dims_(dimensions), min_energy_(0.0), max_energy_(0.0),
      level_min_(0), level_max_(0), level_scale_(1.0) {
    
    size_t total_size = dims_[0] * dims_[1] * dims_[2];
    
    E_matrix_.resize(total_size, 0.0);
    level_matrix_.resize(total_size, 0);
    minID_L_matrix_.resize(total_size, 0);
    minID_C_matrix_.resize(total_size, 0);
    TS_matrix_.resize(total_size, 0);
    TS_ever_matrix_.resize(total_size, 0);
    cross_i_matrix_.resize(total_size, 0);
    cross_j_matrix_.resize(total_size, 0);
    cross_k_matrix_.resize(total_size, 0);
}

void Grid::initialize(const std::vector<std::vector<double>>& pot_data,
                     double energy_step, double energy_cutoff) {
    // MATLAB first does:
    //   pot_data(pot_data==max(pot_data)) = 10*cutoff;
    //   pot_data(isinf(pot_data)) = 10*cutoff;
    // before building E_matrix.
    // This matters when pot_data contains Inf: max(pot_data) is Inf, so only Inf entries
    // are replaced, and finite maxima must be preserved.
    double raw_max = -std::numeric_limits<double>::infinity();
    for (const auto& row : pot_data) {
        for (double v : row) {
            if (v > raw_max) raw_max = v;
        }
    }

    // Convert pot_data to E_matrix.
    // pot_data is already reordered in CubeParser to match MATLAB cube2xsfdat.m output,
    // and TuTraSt_main.m consumes it with z->y->x loops.
    int ind = 0;
    for (int z = 0; z < dims_[2]; z++) {
        for (int y = 0; y < dims_[1]; y++) {
            for (int x = 0; x < dims_[0]; x++) {
                int row_ind = ind / 6;
                int col_ind = ind % 6;
                
                if (row_ind >= (int)pot_data.size()) {
                    std::cerr << "Error: row_ind " << row_ind << " >= pot_data.size() " << pot_data.size() << std::endl;
                    return;
                }
                if (col_ind >= (int)pot_data[row_ind].size()) {
                    std::cerr << "Error: col_ind " << col_ind << " >= pot_data[" << row_ind << "].size() " << pot_data[row_ind].size() << " (ind=" << ind << ")" << std::endl;
                    return;
                }
                
                double energy = pot_data[row_ind][col_ind];

                // MATLAB stores levels as double, whereas this implementation
                // uses integers. Real force-field grids can contain many finite
                // near-framework spikes far above the search cutoff; casting
                // those levels to int overflows before the cutoff-limited search
                // begins. Values above this sentinel cannot affect topology at
                // or below the requested cutoff, so clamp them like Inf/max.
                const double sentinel = 10.0 * energy_cutoff;
                if (energy == raw_max || std::isinf(energy) || energy > sentinel) {
                    energy = sentinel;
                }
                
                size_t idx = index(x, y, z);
                E_matrix_[idx] = energy;
                
                ind++;
            }
        }
    }
    
    // Find min and max energy
    min_energy_ = *std::min_element(E_matrix_.begin(), E_matrix_.end());
    max_energy_ = *std::max_element(E_matrix_.begin(), E_matrix_.end());
    
    // Calculate level scaling
    double nlevel = (max_energy_ - min_energy_) / energy_step;
    level_scale_ = nlevel / (max_energy_ - min_energy_);
    
    int level_stop = static_cast<int>(std::ceil(energy_cutoff / energy_step));
    
    // Convert energies to levels
    for (size_t i = 0; i < E_matrix_.size(); i++) {
        double pot_value_shifted = E_matrix_[i] - min_energy_;
        double pot_value_scaled = pot_value_shifted * level_scale_ + 1.0 / (level_stop * 1000.0);
        level_matrix_[i] = static_cast<int>(std::ceil(pot_value_scaled));
    }
    
    level_min_ = *std::min_element(level_matrix_.begin(), level_matrix_.end());
    level_max_ = *std::max_element(level_matrix_.begin(), level_matrix_.end());

    const int tracked_level_max = std::min(level_max_, level_stop);
    level_point_indices_.assign(static_cast<std::size_t>(tracked_level_max + 1), {});
    for (std::size_t index = 0; index < level_matrix_.size(); ++index) {
        const int level = level_matrix_[index];
        if (level >= 0 && level <= tracked_level_max) {
            level_point_indices_[static_cast<std::size_t>(level)].push_back(
                static_cast<uint32_t>(index));
        }
    }

    if (is_verbose_logging_enabled()) {
        std::cout << "First 20 energy values: ";
        for (int i = 0; i < std::min(20, static_cast<int>(E_matrix_.size())); ++i) {
            std::cout << E_matrix_[static_cast<std::size_t>(i)] << " ";
        }
        std::cout << '\n';
        std::cout << "Level calculation:\n"
                  << "  min_energy: " << min_energy_ << " kJ/mol\n"
                  << "  max_energy: " << max_energy_ << " kJ/mol\n"
                  << "  nlevel: " << nlevel << '\n'
                  << "  level_scale: " << level_scale_ << '\n'
                  << "  level_stop: " << level_stop << '\n';
        std::cout << "First 20 level values: ";
        for (int i = 0; i < std::min(20, static_cast<int>(level_matrix_.size())); ++i) {
            std::cout << level_matrix_[static_cast<std::size_t>(i)] << " ";
        }
        std::cout << '\n';
        for (int level = level_min_;
             level <= std::min(level_min_ + 4, tracked_level_max); ++level) {
            std::cout << "  Level " << level << ": "
                      << points_at_level(level).size() << " points\n";
        }
    }

    std::cout << "Grid initialized:" << '\n';
    std::cout << "  Energy range: " << min_energy_ << " - " << max_energy_ << " kJ/mol" << '\n';
    std::cout << "  Level range: " << level_min_ << " - " << level_max_ << '\n';
}

double Grid::energy_at(int x, int y, int z) const {
    return E_matrix_[index(x, y, z)];
}

int Grid::level_at(int x, int y, int z) const {
    return level_matrix_[index(x, y, z)];
}

double Grid::interpolated_energy(const std::array<double, 3>& coordinate) const {
    std::array<int, 3> lower = {};
    std::array<double, 3> fraction = {};
    for (int axis = 0; axis < 3; ++axis) {
        const double base = std::floor(coordinate[axis]);
        lower[axis] = static_cast<int>(base);
        fraction[axis] = coordinate[axis] - base;
    }

    auto wrap = [](int value, int dimension) {
        const int remainder = value % dimension;
        return remainder < 0 ? remainder + dimension : remainder;
    };

    double result = 0.0;
    for (int dz = 0; dz <= 1; ++dz) {
        const double wz = dz == 0 ? 1.0 - fraction[2] : fraction[2];
        for (int dy = 0; dy <= 1; ++dy) {
            const double wy = dy == 0 ? 1.0 - fraction[1] : fraction[1];
            for (int dx = 0; dx <= 1; ++dx) {
                const double wx = dx == 0 ? 1.0 - fraction[0] : fraction[0];
                result += wx * wy * wz * energy_at(
                    wrap(lower[0] + dx, dims_[0]),
                    wrap(lower[1] + dy, dims_[1]),
                    wrap(lower[2] + dz, dims_[2]));
            }
        }
    }
    return result;
}

int16_t& Grid::minID_L(int x, int y, int z) {
    return minID_L_matrix_[index(x, y, z)];
}

int16_t Grid::minID_L(int x, int y, int z) const {
    return minID_L_matrix_[index(x, y, z)];
}

int& Grid::minID_C(int x, int y, int z) {
    return minID_C_matrix_[index(x, y, z)];
}

int Grid::minID_C(int x, int y, int z) const {
    return minID_C_matrix_[index(x, y, z)];
}

uint8_t& Grid::ts_matrix(int x, int y, int z) {
    return TS_matrix_[index(x, y, z)];
}

uint8_t Grid::ts_matrix(int x, int y, int z) const {
    return TS_matrix_[index(x, y, z)];
}

uint8_t& Grid::ts_ever(int x, int y, int z) {
    return TS_ever_matrix_[index(x, y, z)];
}

uint8_t Grid::ts_ever(int x, int y, int z) const {
    return TS_ever_matrix_[index(x, y, z)];
}

int8_t& Grid::cross_i(int x, int y, int z) {
    return cross_i_matrix_[index(x, y, z)];
}

int8_t Grid::cross_i(int x, int y, int z) const {
    return cross_i_matrix_[index(x, y, z)];
}

int8_t& Grid::cross_j(int x, int y, int z) {
    return cross_j_matrix_[index(x, y, z)];
}

int8_t Grid::cross_j(int x, int y, int z) const {
    return cross_j_matrix_[index(x, y, z)];
}

int8_t& Grid::cross_k(int x, int y, int z) {
    return cross_k_matrix_[index(x, y, z)];
}

int8_t Grid::cross_k(int x, int y, int z) const {
    return cross_k_matrix_[index(x, y, z)];
}

const std::vector<uint32_t>& Grid::points_at_level(int level) const {
    static const std::vector<uint32_t> empty;
    if (level < 0 || level >= static_cast<int>(level_point_indices_.size())) {
        return empty;
    }
    return level_point_indices_[static_cast<std::size_t>(level)];
}

Coord3D Grid::coord_from_index(size_t flat_index) const {
    const int x = static_cast<int>(flat_index % static_cast<size_t>(dims_[0]));
    flat_index /= static_cast<size_t>(dims_[0]);
    const int y = static_cast<int>(flat_index % static_cast<size_t>(dims_[1]));
    const int z = static_cast<int>(flat_index / static_cast<size_t>(dims_[1]));
    return Coord3D(x, y, z);
}
