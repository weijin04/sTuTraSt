#include "grid_geometry.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {

Vector3d multiply(const Matrix3d& matrix, const Vector3d& vector) {
    return {
        matrix[0][0] * vector.x + matrix[0][1] * vector.y + matrix[0][2] * vector.z,
        matrix[1][0] * vector.x + matrix[1][1] * vector.y + matrix[1][2] * vector.z,
        matrix[2][0] * vector.x + matrix[2][1] * vector.y + matrix[2][2] * vector.z,
    };
}

double norm(const Vector3d& vector) {
    return std::sqrt(vector.x * vector.x + vector.y * vector.y + vector.z * vector.z);
}

Vector3d cross(const Vector3d& left, const Vector3d& right) {
    return {
        left.y * right.z - left.z * right.y,
        left.z * right.x - left.x * right.z,
        left.x * right.y - left.y * right.x,
    };
}

std::pair<double, int> wrap_component(double value) {
    const double image_as_double = std::floor(value);
    double wrapped = value - image_as_double;
    int image = static_cast<int>(image_as_double);
    if (wrapped >= 1.0) {
        wrapped = 0.0;
        ++image;
    } else if (wrapped < 0.0) {
        wrapped += 1.0;
        --image;
    }
    return {wrapped, image};
}

}  // namespace

Vector3d Vector3d::operator+(const Vector3d& other) const {
    return {x + other.x, y + other.y, z + other.z};
}

Vector3d Vector3d::operator-(const Vector3d& other) const {
    return {x - other.x, y - other.y, z - other.z};
}

Vector3d Vector3d::operator*(double scale) const {
    return {x * scale, y * scale, z * scale};
}

double determinant(const Matrix3d& matrix) {
    return matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
         - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
         + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0]);
}

Matrix3d inverse(const Matrix3d& matrix) {
    const double det = determinant(matrix);
    if (!std::isfinite(det) || std::abs(det) < 1.0e-14) {
        throw std::invalid_argument("cell matrix is singular or non-finite");
    }
    Matrix3d result = {};
    result[0][0] =  (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1]) / det;
    result[0][1] = -(matrix[0][1] * matrix[2][2] - matrix[0][2] * matrix[2][1]) / det;
    result[0][2] =  (matrix[0][1] * matrix[1][2] - matrix[0][2] * matrix[1][1]) / det;
    result[1][0] = -(matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0]) / det;
    result[1][1] =  (matrix[0][0] * matrix[2][2] - matrix[0][2] * matrix[2][0]) / det;
    result[1][2] = -(matrix[0][0] * matrix[1][2] - matrix[0][2] * matrix[1][0]) / det;
    result[2][0] =  (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0]) / det;
    result[2][1] = -(matrix[0][0] * matrix[2][1] - matrix[0][1] * matrix[2][0]) / det;
    result[2][2] =  (matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]) / det;
    return result;
}

GridGeometry GridGeometry::create(
    const std::array<int, 3>& input_dimensions,
    const Vector3d& input_origin,
    const std::array<Vector3d, 3>& input_voxel_vectors,
    int input_energy_unit) {
    if (std::any_of(input_dimensions.begin(), input_dimensions.end(),
                    [](int dimension) { return dimension <= 0; })) {
        throw std::invalid_argument("grid dimensions must be positive");
    }

    GridGeometry geometry;
    geometry.dimensions = input_dimensions;
    geometry.origin_angstrom = input_origin;
    geometry.voxel_vectors_angstrom = input_voxel_vectors;
    geometry.declared_energy_unit = input_energy_unit;

    for (int column = 0; column < 3; ++column) {
        const Vector3d cell_vector = input_voxel_vectors[column] * input_dimensions[column];
        geometry.cell_matrix_angstrom[0][column] = cell_vector.x;
        geometry.cell_matrix_angstrom[1][column] = cell_vector.y;
        geometry.cell_matrix_angstrom[2][column] = cell_vector.z;
    }
    geometry.inverse_cell_per_angstrom = inverse(geometry.cell_matrix_angstrom);
    geometry.cell_volume_angstrom3 = std::abs(determinant(geometry.cell_matrix_angstrom));

    Matrix3d voxel_matrix = {};
    for (int column = 0; column < 3; ++column) {
        voxel_matrix[0][column] = input_voxel_vectors[column].x;
        voxel_matrix[1][column] = input_voxel_vectors[column].y;
        voxel_matrix[2][column] = input_voxel_vectors[column].z;
    }
    geometry.voxel_volume_angstrom3 = std::abs(determinant(voxel_matrix));
    geometry.voxel_face_areas_angstrom2 = {
        norm(cross(input_voxel_vectors[1], input_voxel_vectors[2])),
        norm(cross(input_voxel_vectors[0], input_voxel_vectors[2])),
        norm(cross(input_voxel_vectors[0], input_voxel_vectors[1])),
    };
    const std::array<Vector3d, 3> cell_vectors = {
        input_voxel_vectors[0] * input_dimensions[0],
        input_voxel_vectors[1] * input_dimensions[1],
        input_voxel_vectors[2] * input_dimensions[2],
    };
    geometry.cell_face_areas_angstrom2 = {
        norm(cross(cell_vectors[1], cell_vectors[2])),
        norm(cross(cell_vectors[0], cell_vectors[2])),
        norm(cross(cell_vectors[0], cell_vectors[1])),
    };
    return geometry;
}

Vector3d GridGeometry::grid_to_cartesian(const Vector3d& coordinate) const {
    return origin_angstrom
         + voxel_vectors_angstrom[0] * coordinate.x
         + voxel_vectors_angstrom[1] * coordinate.y
         + voxel_vectors_angstrom[2] * coordinate.z;
}

Vector3d GridGeometry::fractional_to_cartesian(const Vector3d& fractional) const {
    return origin_angstrom + multiply(cell_matrix_angstrom, fractional);
}

Vector3d GridGeometry::cartesian_to_fractional(const Vector3d& cartesian) const {
    return multiply(inverse_cell_per_angstrom, cartesian - origin_angstrom);
}

WrappedFractional GridGeometry::wrap_fractional(const Vector3d& unwrapped) const {
    const auto [x, a] = wrap_component(unwrapped.x);
    const auto [y, b] = wrap_component(unwrapped.y);
    const auto [z, c] = wrap_component(unwrapped.z);
    return {{x, y, z}, {a, b, c}};
}

std::array<int, 3> GridGeometry::nearest_grid_point(
    const Vector3d& coordinate) const {
    if (!std::isfinite(coordinate.x) || !std::isfinite(coordinate.y)
        || !std::isfinite(coordinate.z)) {
        throw std::invalid_argument("nearest-grid coordinate must be finite");
    }
    std::array<int, 3> best = {
        static_cast<int>(std::llround(coordinate.x)),
        static_cast<int>(std::llround(coordinate.y)),
        static_cast<int>(std::llround(coordinate.z))};
    const Vector3d target = grid_to_cartesian(coordinate);
    double best_distance = norm(grid_to_cartesian(
        {static_cast<double>(best[0]), static_cast<double>(best[1]),
         static_cast<double>(best[2])}) - target);
    const std::array<double, 3> values = {coordinate.x, coordinate.y, coordinate.z};
    std::array<int, 3> lower = {};
    std::array<int, 3> upper = {};
    for (int axis = 0; axis < 3; ++axis) {
        const double row_norm = std::sqrt(
            std::pow(inverse_cell_per_angstrom[axis][0] * dimensions[axis], 2)
          + std::pow(inverse_cell_per_angstrom[axis][1] * dimensions[axis], 2)
          + std::pow(inverse_cell_per_angstrom[axis][2] * dimensions[axis], 2));
        const double bound = row_norm * best_distance + 1.0e-12;
        lower[axis] = static_cast<int>(std::ceil(values[axis] - bound));
        upper[axis] = static_cast<int>(std::floor(values[axis] + bound));
    }
    for (int z = lower[2]; z <= upper[2]; ++z) {
        for (int y = lower[1]; y <= upper[1]; ++y) {
            for (int x = lower[0]; x <= upper[0]; ++x) {
                const double distance = norm(grid_to_cartesian(
                    {static_cast<double>(x), static_cast<double>(y),
                     static_cast<double>(z)}) - target);
                const std::array<int, 3> candidate = {x, y, z};
                if (distance < best_distance
                    || (distance == best_distance && candidate < best)) {
                    best_distance = distance;
                    best = candidate;
                }
            }
        }
    }
    return best;
}

double GridGeometry::shortest_voxel_length() const {
    return std::min({norm(voxel_vectors_angstrom[0]),
                     norm(voxel_vectors_angstrom[1]),
                     norm(voxel_vectors_angstrom[2])});
}
