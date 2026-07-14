#include "cube_parser.h"
#include <fstream>
#include <iostream>
#include <sstream>
#include <cmath>
#include <algorithm>
#include <exception>
#include <limits>

double CubeParser::convert_energy(double energy, int from_unit) {
    // Convert to kJ/mol
    switch (from_unit) {
        case 1: // kJ/mol
            return energy;
        case 2: // kcal/mol
            return energy * 4.184;
        case 3: // Ry (Rydberg)
            return energy * 1312.75;
        case 4: // eV
            return energy * 96.4853;
        case 5: // Hartree
            // Keep MATLAB compatibility (legacy factor used in original script).
            return energy * 627.5096;
        case 6: // Kelvin (K)
            return energy * R_GAS / 1000.0;  // 0.0083144621 kJ/(mol*K)
        default:
            std::cerr << "Warning: Unknown energy unit, assuming kJ/mol" << std::endl;
            return energy;
    }
}

bool CubeParser::parse(const std::string& filename, int energy_unit,
                      std::array<int, 3>& ngrid,
                      std::array<double, 3>& grid_size,
                      std::vector<std::vector<double>>& pot_data,
                      GridGeometry* geometry) {
    std::ifstream file(filename);
    
    if (!file.is_open()) {
        std::cerr << "Error: Cannot open " << filename << std::endl;
        return false;
    }
    
    std::string line;
    
    // Skip first two comment lines
    std::getline(file, line);
    std::getline(file, line);
    
    // Read number of atoms and origin
    int n_atoms;
    double ox, oy, oz;
    file >> n_atoms >> ox >> oy >> oz;
    
    // Read grid dimensions and voxel vectors
    int nx, ny, nz;
    double vx1, vy1, vz1;
    double vx2, vy2, vz2;
    double vx3, vy3, vz3;
    
    file >> nx >> vx1 >> vy1 >> vz1;
    file >> ny >> vx2 >> vy2 >> vz2;
    file >> nz >> vx3 >> vy3 >> vz3;

    if (geometry != nullptr && (n_atoms < 0 || nx <= 0 || ny <= 0 || nz <= 0)) {
        std::cerr << "Error: path-mode cube parsing does not support orbital cubes "
                  << "or non-positive grid counts" << std::endl;
        return false;
    }
    
    // Consume the trailing newline after grid dimensions
    std::getline(file, line);
    
    ngrid[0] = nx;
    ngrid[1] = ny;
    ngrid[2] = nz;
    
    // Match MATLAB exactly: norm of voxel vector components in Bohr -> Angstrom.
    const double BOHR_TO_ANGSTROM = 0.529177249;
    grid_size[0] = std::sqrt(vx1 * vx1 + vy1 * vy1 + vz1 * vz1) * BOHR_TO_ANGSTROM;
    grid_size[1] = std::sqrt(vx2 * vx2 + vy2 * vy2 + vz2 * vz2) * BOHR_TO_ANGSTROM;
    grid_size[2] = std::sqrt(vx3 * vx3 + vy3 * vy3 + vz3 * vz3) * BOHR_TO_ANGSTROM;

    if (geometry != nullptr) {
        try {
            *geometry = GridGeometry::create(
                ngrid,
                {ox * BOHR_TO_ANGSTROM, oy * BOHR_TO_ANGSTROM, oz * BOHR_TO_ANGSTROM},
                {{{vx1 * BOHR_TO_ANGSTROM, vy1 * BOHR_TO_ANGSTROM, vz1 * BOHR_TO_ANGSTROM},
                  {vx2 * BOHR_TO_ANGSTROM, vy2 * BOHR_TO_ANGSTROM, vz2 * BOHR_TO_ANGSTROM},
                  {vx3 * BOHR_TO_ANGSTROM, vy3 * BOHR_TO_ANGSTROM, vz3 * BOHR_TO_ANGSTROM}}},
                energy_unit);
        } catch (const std::exception& error) {
            std::cerr << "Error: invalid cube geometry: " << error.what() << std::endl;
            return false;
        }
    }
    
    // Skip atom lines
    for (int i = 0; i < std::abs(n_atoms); i++) {
        std::getline(file, line);
    }
    
    // Read raw cube values (linear file order)
    const int total_points = nx * ny * nz;
    std::vector<double> raw_values;
    raw_values.reserve(total_points);

    double value;
    while (file >> value && static_cast<int>(raw_values.size()) < total_points) {
        raw_values.push_back(convert_energy(value, energy_unit));
    }

    if (static_cast<int>(raw_values.size()) < total_points) {
        std::cerr << "Error: insufficient cube data values, got " << raw_values.size()
                  << " expected " << total_points << '\n';
        return false;
    }

    // Match MATLAB cube2xsfdat.m exactly:
    // shift_cube_data = (cube_data - min(cube_data)) * conv2kJmol
    // We already converted units while reading, so subtract the converted minimum here.
    double min_raw = 0.0;
    if (geometry == nullptr) {
        min_raw = *std::min_element(raw_values.begin(), raw_values.end());
    } else {
        min_raw = std::numeric_limits<double>::infinity();
        for (double raw_value : raw_values) {
            if (std::isfinite(raw_value)) {
                min_raw = std::min(min_raw, raw_value);
            }
        }
        if (!std::isfinite(min_raw)) {
            std::cerr << "Error: cube contains no finite potential values" << std::endl;
            return false;
        }
    }
    for (auto& v : raw_values) {
        if (geometry == nullptr || std::isfinite(v)) {
            v -= min_raw;
        }
    }

    // Match MATLAB cube2xsfdat.m exactly:
    // 1) data_mat(a,b,c) filled with raw values in (a,b,c) loop order (c fastest)
    // 2) pot_data emitted in (c,b,a) order (a fastest)
    std::vector<double> matlab_ordered;
    matlab_ordered.reserve(total_points);
    for (int z = 0; z < nz; z++) {
        for (int y = 0; y < ny; y++) {
            for (int x = 0; x < nx; x++) {
                const int line = z + nz * (y + ny * x);
                matlab_ordered.push_back(raw_values[line]);
            }
        }
    }

    // Reshape into rows of 6 for compatibility with Grid::initialize
    const int n_rows = (total_points + 5) / 6;
    pot_data.assign(n_rows, {});
    for (int i = 0; i < total_points; i++) {
        pot_data[i / 6].push_back(matlab_ordered[i]);
    }
    
    file.close();
    
    std::cout << "Loaded cube file:" << '\n';
    std::cout << "  Grid dimensions: " << nx << " x " << ny << " x " << nz << '\n';
    std::cout << "  Grid size: " << grid_size[0] << " x " 
              << grid_size[1] << " x " << grid_size[2] << " Angstrom" << '\n';
    
    return true;
}

std::optional<PotentialGrid> CubeParser::parse_streaming_grid(
    const std::string& filename, int energy_unit) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error: Cannot open " << filename << std::endl;
        return std::nullopt;
    }

    std::string line;
    if (!std::getline(file, line) || !std::getline(file, line)) {
        std::cerr << "Error: incomplete cube comments" << std::endl;
        return std::nullopt;
    }
    int atom_count = 0;
    double origin_x = 0.0;
    double origin_y = 0.0;
    double origin_z = 0.0;
    if (!(file >> atom_count >> origin_x >> origin_y >> origin_z)
        || atom_count < 0) {
        std::cerr << "Error: path-mode cube parsing does not support orbital cubes"
                  << std::endl;
        return std::nullopt;
    }
    std::array<int, 3> dimensions = {};
    std::array<Vector3d, 3> voxel_bohr = {};
    for (int axis = 0; axis < 3; ++axis) {
        if (!(file >> dimensions[axis]
                   >> voxel_bohr[axis].x
                   >> voxel_bohr[axis].y
                   >> voxel_bohr[axis].z)
            || dimensions[axis] <= 0) {
            std::cerr << "Error: invalid cube grid header" << std::endl;
            return std::nullopt;
        }
    }
    std::getline(file, line);
    for (int atom = 0; atom < atom_count; ++atom) {
        if (!std::getline(file, line)) {
            std::cerr << "Error: incomplete cube atom block" << std::endl;
            return std::nullopt;
        }
    }

    const std::size_t nx = static_cast<std::size_t>(dimensions[0]);
    const std::size_t ny = static_cast<std::size_t>(dimensions[1]);
    const std::size_t nz = static_cast<std::size_t>(dimensions[2]);
    if (nx > std::numeric_limits<std::size_t>::max() / ny
        || nx * ny > std::numeric_limits<std::size_t>::max() / nz) {
        std::cerr << "Error: cube grid point count overflows addressable memory"
                  << std::endl;
        return std::nullopt;
    }
    const std::size_t point_count = nx * ny * nz;
    std::vector<double> values(point_count);
    double minimum = std::numeric_limits<double>::infinity();
    for (std::size_t x = 0; x < nx; ++x) {
        for (std::size_t y = 0; y < ny; ++y) {
            for (std::size_t z = 0; z < nz; ++z) {
                double raw = 0.0;
                if (!(file >> raw)) {
                    std::cerr << "Error: insufficient cube data values" << std::endl;
                    return std::nullopt;
                }
                const double converted = convert_energy(raw, energy_unit);
                values[x + nx * (y + ny * z)] = converted;
                if (std::isfinite(converted)) minimum = std::min(minimum, converted);
            }
        }
    }
    if (!std::isfinite(minimum)) {
        std::cerr << "Error: cube contains no finite potential values" << std::endl;
        return std::nullopt;
    }
    for (double& value : values) {
        if (std::isfinite(value)) value -= minimum;
    }

    constexpr double bohr_to_angstrom = 0.529177249;
    GridGeometry geometry;
    try {
        geometry = GridGeometry::create(
            dimensions,
            {origin_x * bohr_to_angstrom,
             origin_y * bohr_to_angstrom,
             origin_z * bohr_to_angstrom},
            {{{voxel_bohr[0].x * bohr_to_angstrom,
               voxel_bohr[0].y * bohr_to_angstrom,
               voxel_bohr[0].z * bohr_to_angstrom},
              {voxel_bohr[1].x * bohr_to_angstrom,
               voxel_bohr[1].y * bohr_to_angstrom,
               voxel_bohr[1].z * bohr_to_angstrom},
              {voxel_bohr[2].x * bohr_to_angstrom,
               voxel_bohr[2].y * bohr_to_angstrom,
               voxel_bohr[2].z * bohr_to_angstrom}}},
            energy_unit);
    } catch (const std::exception& error) {
        std::cerr << "Error: invalid cube geometry: " << error.what() << std::endl;
        return std::nullopt;
    }

    std::cout << "Loaded cube file (streaming transpose):\n"
              << "  Grid dimensions: " << dimensions[0] << " x "
              << dimensions[1] << " x " << dimensions[2] << '\n'
              << "  Potential storage: " << point_count * sizeof(double)
              << " bytes\n";
    return PotentialGrid(std::move(geometry), std::move(values));
}
