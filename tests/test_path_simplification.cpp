#include "path_simplification.h"

#include <array>
#include <cstdlib>
#include <vector>

namespace {

void require(bool condition) {
    if (!condition) std::abort();
}

SimplificationVertex vertex(int x, double energy, int basin = 1) {
    return {{static_cast<double>(x), 0.0, 0.0},
            {static_cast<double>(x), 0.0, 0.0}, {}, energy, basin, 0, false};
}

}  // namespace

int main() {
    const GridGeometry geometry = GridGeometry::create(
        {5, 1, 1}, {}, {{{1.0, 0.0, 0.0},
                         {0.0, 1.0, 0.0},
                         {0.0, 0.0, 1.0}}}, 1);
    PotentialGrid potential(geometry, {0.0, 1.0, 2.0, 1.0, 0.0});
    PathGraph graph(potential, {NeighborConnectivity::Six, 10.0, 0.25});
    std::vector<SimplificationVertex> vertices;
    for (int x = 0; x < 5; ++x) {
        vertices.push_back(vertex(x, potential.energy_at(x, 0, 0)));
    }
    const auto simplified = simplify_path_energy_aware(graph, vertices, 2.0, 0.0);
    require(simplified.retained_indices == std::vector<std::size_t>({0, 2, 4}));
    require(simplified.removed_points == 2);
    require(simplified.maximum_checked_energy_kjmol <= 2.0);

    vertices[3].basin_id = 2;
    vertices[4].basin_id = 2;
    const auto boundary = simplify_path_energy_aware(graph, vertices, 2.0, 0.0);
    require(boundary.retained_indices == std::vector<std::size_t>({0, 2, 3, 4}));

    auto duplicates = vertices;
    duplicates.insert(duplicates.begin() + 1, duplicates.front());
    const auto deduplicated = simplify_path_energy_aware(graph, duplicates, 2.0, 0.0);
    require(deduplicated.removed_points >= 1);
    for (std::size_t index = 1; index < deduplicated.retained_indices.size(); ++index) {
        const auto left = duplicates[deduplicated.retained_indices[index - 1]].cartesian;
        const auto right = duplicates[deduplicated.retained_indices[index]].cartesian;
        require(left.x != right.x || left.y != right.y || left.z != right.z);
    }
    return 0;
}
