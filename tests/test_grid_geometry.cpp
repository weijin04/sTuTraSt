#include "cube_parser.h"
#include "grid.h"
#include "grid_geometry.h"
#include "potential_grid.h"

#include <array>
#include <cmath>
#include <cstdlib>
#include <vector>
#include <limits>

namespace {

void require(bool condition) {
    if (!condition) {
        std::abort();
    }
}

void require_close(double actual, double expected, double tolerance = 1.0e-11) {
    require(std::abs(actual - expected) <= tolerance);
}

}  // namespace

int main(int argc, char** argv) {
    require(argc == 2);
    const GridGeometry geometry = GridGeometry::create(
        {4, 5, 6},
        {0.25, -0.5, 1.0},
        {{{1.0, 0.0, 0.0}, {0.2, 2.0, 0.0}, {0.1, 0.3, 3.0}}},
        1);

    require_close(geometry.cell_matrix_angstrom[0][0], 4.0);
    require_close(geometry.cell_matrix_angstrom[0][1], 1.0);
    require_close(geometry.cell_matrix_angstrom[1][2], 1.8);
    require_close(geometry.voxel_volume_angstrom3, 6.0);
    require_close(geometry.cell_volume_angstrom3, 720.0);
    require_close(geometry.voxel_face_areas_angstrom2[0],
                  std::sqrt(36.3796));
    require_close(geometry.cell_face_areas_angstrom2[2], 40.0);

    const Vector3d fractional{1.25, -0.2, 2.5};
    const Vector3d cartesian = geometry.fractional_to_cartesian(fractional);
    const Vector3d round_trip = geometry.cartesian_to_fractional(cartesian);
    require_close(round_trip.x, fractional.x);
    require_close(round_trip.y, fractional.y);
    require_close(round_trip.z, fractional.z);

    const WrappedFractional wrapped = geometry.wrap_fractional(fractional);
    require_close(wrapped.wrapped.x, 0.25);
    require_close(wrapped.wrapped.y, 0.8);
    require_close(wrapped.wrapped.z, 0.5);
    require(wrapped.image.a == 1 && wrapped.image.b == -1 && wrapped.image.c == 2);

    const Vector3d off_grid{2.49, -1.47, 3.51};
    const auto nearest = geometry.nearest_grid_point(off_grid);
    const Vector3d off_grid_cartesian = geometry.grid_to_cartesian(off_grid);
    double brute_distance = std::numeric_limits<double>::infinity();
    std::array<int, 3> brute = {};
    for (int z = -3; z <= 7; ++z) {
        for (int y = -5; y <= 3; ++y) {
            for (int x = -2; x <= 7; ++x) {
                const Vector3d difference = geometry.grid_to_cartesian(
                    {static_cast<double>(x), static_cast<double>(y),
                     static_cast<double>(z)}) - off_grid_cartesian;
                const double distance = std::sqrt(
                    difference.x * difference.x + difference.y * difference.y
                    + difference.z * difference.z);
                const std::array<int, 3> candidate = {x, y, z};
                if (distance < brute_distance
                    || (distance == brute_distance && candidate < brute)) {
                    brute_distance = distance;
                    brute = candidate;
                }
            }
        }
    }
    require(nearest == brute);

    Grid grid({2, 2, 2});
    std::vector<std::vector<double>> values = {{0.0, 1.0, 2.0, 3.0, 4.0, 5.0},
                                               {6.0, 7.0}};
    grid.initialize(values, 1.0, 100.0);
    // Legacy initialization maps the finite maximum (7) to 10*cutoff.
    require_close(grid.interpolated_energy({0.5, 0.5, 0.5}), 127.625);
    require_close(grid.interpolated_energy({-0.5, 0.5, 0.5}), 127.625);

    // Real force-field grids can contain multiple enormous, finite repulsive
    // values near framework atoms. All such inaccessible values must be
    // clamped before converting energy to an integer level.
    Grid spiky_grid({2, 2, 2});
    std::vector<std::vector<double>> spiky_values = {
        {0.0, 1.0, 2.0, 3.0, 1.0e100, 2.0e100}, {4.0, 5.0}};
    spiky_grid.initialize(spiky_values, 0.1, 60.0);
    require(spiky_grid.max_level() == 6001);
    require_close(spiky_grid.max_energy(), 600.0);
    require(spiky_grid.points_at_level(6001).empty());
    require(spiky_grid.points_at_level(11).size() == 1);

    std::array<int, 3> parsed_dimensions = {};
    std::array<double, 3> parsed_spacing = {};
    std::vector<std::vector<double>> parsed_values;
    GridGeometry parsed_geometry;
    require(CubeParser::parse(argv[1], 1, parsed_dimensions, parsed_spacing,
                              parsed_values, &parsed_geometry));
    require(parsed_dimensions == std::array<int, 3>{4, 4, 4});
    require_close(parsed_geometry.origin_angstrom.x, 0.0);
    require_close(parsed_geometry.voxel_vectors_angstrom[0].x, 0.529177249);
    require_close(parsed_geometry.cell_matrix_angstrom[0][0], 4.0 * 0.529177249);
    require_close(parsed_geometry.voxel_volume_angstrom3,
                  std::pow(0.529177249, 3));
    require(parsed_geometry.declared_energy_unit == 1);
    require(parsed_geometry.internal_energy_unit == "kJ/mol");
    const std::optional<PotentialGrid> streamed
        = CubeParser::parse_streaming_grid(argv[1], 1);
    require(streamed.has_value());
    require(streamed->geometry().dimensions == parsed_dimensions);
    const PotentialGrid legacy_path_grid
        = PotentialGrid::from_cube_rows(parsed_geometry, parsed_values);
    for (int z = 0; z < parsed_dimensions[2]; ++z) {
        for (int y = 0; y < parsed_dimensions[1]; ++y) {
            for (int x = 0; x < parsed_dimensions[0]; ++x) {
                require_close(streamed->energy_at(x, y, z),
                              legacy_path_grid.energy_at(x, y, z));
            }
        }
    }

    std::vector<double> hard_values(8, 0.0);
    hard_values[1] = 8.0;
    hard_values[2] = std::numeric_limits<double>::infinity();
    hard_values[3] = -9999.0;
    std::vector<std::uint8_t> mask(8, 1);
    mask[4] = 0;
    PotentialGrid potential(
        GridGeometry::create({2, 2, 2}, {0.0, 0.0, 0.0},
                             {{{1.0, 0.0, 0.0},
                               {0.0, 1.0, 0.0},
                               {0.0, 0.0, 1.0}}}, 1),
        hard_values, {-9999.0}, mask);
    require(potential.node_accessible(0, 0, 0, 5.0));
    require(!potential.node_accessible(1, 0, 0, 5.0));
    require(!potential.node_accessible(0, 1, 0, 100.0));
    require(!potential.node_accessible(1, 1, 0, 100.0));
    require(!potential.node_accessible(0, 0, 1, 100.0));
    require(potential.interpolate({0.0, 0.0, 0.0}, 5.0).accessible);
    require(!potential.interpolate({0.5, 0.0, 0.0}, 3.0).accessible);
    require(!potential.interpolate({0.0, 0.5, 0.0}, 100.0).accessible);

    return 0;
}
