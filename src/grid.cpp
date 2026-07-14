#include "grid.h"
#include <algorithm>
#include <iostream>
#include <cmath>
#include <limits>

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

                // Match MATLAB preprocessing order on pot_data.
                if (energy == raw_max || std::isinf(energy)) {
                    energy = 10 * energy_cutoff;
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
    
    // Debug: print first 20 energy values
    std::cout << "First 20 energy values: ";
    for (int i = 0; i < std::min(20, (int)E_matrix_.size()); i++) {
        std::cout << E_matrix_[i] << " ";
    }
    std::cout << '\n';
    
    // Calculate level scaling
    double nlevel = (max_energy_ - min_energy_) / energy_step;
    level_scale_ = nlevel / (max_energy_ - min_energy_);
    
    int level_stop = static_cast<int>(std::ceil(energy_cutoff / energy_step));
    
    std::cout << "Level calculation:" << '\n';
    std::cout << "  min_energy: " << min_energy_ << " kJ/mol" << '\n';
    std::cout << "  max_energy: " << max_energy_ << " kJ/mol" << '\n';
    std::cout << "  nlevel: " << nlevel << '\n';
    std::cout << "  level_scale: " << level_scale_ << '\n';
    std::cout << "  level_stop: " << level_stop << '\n';
    
    // Convert energies to levels
    for (size_t i = 0; i < E_matrix_.size(); i++) {
        double pot_value_shifted = E_matrix_[i] - min_energy_;
        double pot_value_scaled = pot_value_shifted * level_scale_ + 1.0 / (level_stop * 1000.0);
        level_matrix_[i] = static_cast<int>(std::ceil(pot_value_scaled));
    }
    
    level_min_ = *std::min_element(level_matrix_.begin(), level_matrix_.end());
    level_max_ = *std::max_element(level_matrix_.begin(), level_matrix_.end());
    
    // Debug: print first 20 level values
    std::cout << "First 20 level values: ";
    for (int i = 0; i < std::min(20, (int)level_matrix_.size()); i++) {
        std::cout << level_matrix_[i] << " ";
    }
    std::cout << '\n';
    
    // Debug: count points at each level (first 5 levels)
    for (int lev = level_min_; lev <= std::min(level_min_ + 4, level_max_); lev++) {
        int count = 0;
        for (size_t i = 0; i < level_matrix_.size(); i++) {
            if (level_matrix_[i] == lev) count++;
        }
        std::cout << "  Level " << lev << ": " << count << " points" << '\n';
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
