#ifndef TUTRAST_GRID_GEOMETRY_H
#define TUTRAST_GRID_GEOMETRY_H

#include <array>
#include <string>

struct Vector3d {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    Vector3d operator+(const Vector3d& other) const;
    Vector3d operator-(const Vector3d& other) const;
    Vector3d operator*(double scale) const;
};

struct PeriodicImage {
    int a = 0;
    int b = 0;
    int c = 0;
};

struct WrappedFractional {
    Vector3d wrapped;
    PeriodicImage image;
};

using Matrix3d = std::array<std::array<double, 3>, 3>;

struct GridGeometry {
    std::array<int, 3> dimensions = {0, 0, 0};
    Vector3d origin_angstrom;
    std::array<Vector3d, 3> voxel_vectors_angstrom;
    Matrix3d cell_matrix_angstrom = {};
    Matrix3d inverse_cell_per_angstrom = {};
    double voxel_volume_angstrom3 = 0.0;
    double cell_volume_angstrom3 = 0.0;
    // Area normal to each lattice direction: bc, ac, ab respectively.
    std::array<double, 3> voxel_face_areas_angstrom2 = {0.0, 0.0, 0.0};
    std::array<double, 3> cell_face_areas_angstrom2 = {0.0, 0.0, 0.0};
    int declared_energy_unit = 1;
    std::string internal_energy_unit = "kJ/mol";

    static GridGeometry create(
        const std::array<int, 3>& dimensions,
        const Vector3d& origin_angstrom,
        const std::array<Vector3d, 3>& voxel_vectors_angstrom,
        int declared_energy_unit);

    Vector3d grid_to_cartesian(const Vector3d& unwrapped_grid_coordinate) const;
    Vector3d fractional_to_cartesian(const Vector3d& unwrapped_fractional) const;
    Vector3d cartesian_to_fractional(const Vector3d& cartesian) const;
    WrappedFractional wrap_fractional(const Vector3d& unwrapped_fractional) const;
    std::array<int, 3> nearest_grid_point(
        const Vector3d& unwrapped_grid_coordinate) const;
    double shortest_voxel_length() const;
};

double determinant(const Matrix3d& matrix);
Matrix3d inverse(const Matrix3d& matrix);

#endif
