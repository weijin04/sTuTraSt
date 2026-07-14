#include "minimax_search.h"
#include "k_path_search.h"
#include "coarse_path_search.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <vector>

namespace {

void require(bool condition) {
    if (!condition) {
        std::abort();
    }
}

void require_close(double actual, double expected, double tolerance = 1.0e-10) {
    require(std::abs(actual - expected) <= tolerance);
}

GridGeometry orthogonal_geometry(std::array<int, 3> dimensions) {
    return GridGeometry::create(dimensions, {0.0, 0.0, 0.0},
                                {{{1.0, 0.0, 0.0},
                                  {0.0, 1.0, 0.0},
                                  {0.0, 0.0, 1.0}}}, 1);
}

std::size_t index(int x, int y, int z, const std::array<int, 3>& dimensions) {
    return static_cast<std::size_t>(x + dimensions[0] * (y + dimensions[1] * z));
}

}  // namespace

int main() {
    {
        const std::array<int, 3> dimensions = {5, 3, 1};
        std::vector<double> energies(15, 100.0);
        for (int x = 0; x < 5; ++x) {
            energies[index(x, 1, 0, dimensions)] = static_cast<double>(x);
        }
        PotentialGrid grid(orthogonal_geometry(dimensions), energies);
        PathGraph graph(grid, {NeighborConnectivity::Six, 10.0, 0.25});
        const DiscretePath path = minimax_search(
            graph, graph.encode(0, 1, 0), {graph.encode(4, 1, 0)}, PathMetric::Minimax);
        require(path.found);
        require(path.nodes.size() == 2);  // periodic nearest image: x=0 -> x=4
        require(path.images.back().a == -1);
        require_close(path.cost.maximum_energy_kjmol, 4.0);
    }

    {
        // A short central route has barrier 9; the longer U-shaped route has barrier 4.
        const std::array<int, 3> dimensions = {7, 5, 1};
        std::vector<double> energies(35, 100.0);
        for (int x = 1; x <= 5; ++x) {
            energies[index(x, 2, 0, dimensions)] = (x == 3 ? 9.0 : 0.0);
            energies[index(x, 1, 0, dimensions)] = 4.0;
        }
        energies[index(1, 2, 0, dimensions)] = 0.0;
        energies[index(5, 2, 0, dimensions)] = 0.0;
        PotentialGrid grid(orthogonal_geometry(dimensions), energies);
        PathGraph graph(grid, {NeighborConnectivity::Six, 10.0, 0.25});
        const DiscretePath path = minimax_search(
            graph, graph.encode(1, 2, 0), {graph.encode(5, 2, 0)});
        require(path.found);
        require_close(path.cost.maximum_energy_kjmol, 4.0);
        require(path.nodes.size() >= 7);
        PeriodicSearchConstraint constraint;
        constraint.required_target_image = {0, 0, 0};
        constraint.image_extent = 1;
        const CoarseFinePathResult refined = search_coarse_then_refine(
            graph, graph.encode(1, 2, 0), graph.encode(5, 2, 0),
            constraint, PathMetric::Lexicographic, 2, 1.5);
        require(refined.path.found);
        require_close(refined.path.cost.maximum_energy_kjmol, 4.0);
        require(refined.coarse_guidance_barrier_available);
        require_close(refined.coarse_guidance_barrier_kjmol, 0.0);
        require(refined.status == "corridor_used");
        require(refined.corridor_used);
        require(!refined.fallback_full_grid);
    }

    {
        // A coarse guide in an open 3D cell must refine on the original grid.
        const std::array<int, 3> dimensions = {8, 8, 4};
        PotentialGrid grid(orthogonal_geometry(dimensions),
                           std::vector<double>(8 * 8 * 4, 0.0));
        PathGraph graph(grid, {NeighborConnectivity::TwentySix, 10.0, 0.25});
        PeriodicSearchConstraint constraint;
        constraint.required_target_image = {0, 0, 0};
        constraint.image_extent = 1;
        const CoarseFinePathResult refined = search_coarse_then_refine(
            graph, graph.encode(1, 1, 1), graph.encode(6, 6, 2),
            constraint, PathMetric::Lexicographic, 2, 2.0);
        require(refined.path.found);
        require_close(refined.path.cost.maximum_energy_kjmol, 0.0);
        require(refined.coarse_guidance_barrier_available);
        require(refined.status == "corridor_used");
        require(refined.corridor_used);
        require(!refined.fallback_full_grid);
    }

    {
        // Diagonal endpoints are open, but trilinear edge samples see the hard corners.
        const std::array<int, 3> dimensions = {3, 3, 1};
        std::vector<double> energies(9, 100.0);
        energies[index(0, 0, 0, dimensions)] = 0.0;
        energies[index(1, 1, 0, dimensions)] = 0.0;
        PotentialGrid grid(orthogonal_geometry(dimensions), energies);
        PathGraph graph(grid, {NeighborConnectivity::TwentySix, 10.0, 0.2});
        const DiscretePath path = minimax_search(
            graph, graph.encode(0, 0, 0), {graph.encode(1, 1, 0)});
        require(!path.found);
    }

    {
        const GridGeometry skewed = GridGeometry::create(
            {2, 2, 2}, {0.0, 0.0, 0.0},
            {{{1.0, 0.0, 0.0}, {0.5, 1.0, 0.0}, {0.0, 0.0, 2.0}}}, 1);
        PotentialGrid grid(skewed, std::vector<double>(8, 0.0));
        PathGraph graph(grid, {NeighborConnectivity::TwentySix, 1.0, 0.1});
        const auto edges = graph.neighbors(graph.encode(0, 0, 0));
        bool found = false;
        for (const auto& edge : edges) {
            if (edge.offset == std::array<int, 3>{1, 1, 0}) {
                require_close(edge.cartesian_length_angstrom, std::sqrt(3.25));
                found = true;
            }
        }
        require(found);
    }

    {
        // A periodic self connection must end in the requested nonzero image.
        const std::array<int, 3> dimensions = {3, 1, 1};
        PotentialGrid grid(orthogonal_geometry(dimensions), std::vector<double>(3, 0.0));
        PathGraph graph(grid, {NeighborConnectivity::Six, 1.0, 0.25});
        PeriodicSearchConstraint constraint;
        constraint.required_target_image = {1, 0, 0};
        constraint.image_extent = 1;
        const DiscretePath path = minimax_search_periodic(
            graph, graph.encode(0, 0, 0), graph.encode(0, 0, 0), constraint);
        require(path.found);
        require(path.images.back().a == 1);
        require_close(path.cost.path_length_angstrom, 3.0);
        const DiscretePath reversed = reverse_periodic_path(path);
        require(reversed.nodes.front() == path.nodes.back());
        require(reversed.nodes.back() == path.nodes.front());
        require(reversed.images.front().a == 0);
        require(reversed.images.back().a == -1);
        require_close(reversed.cost.maximum_energy_kjmol,
                      path.cost.maximum_energy_kjmol);
        require_close(reversed.cost.path_length_angstrom,
                      path.cost.path_length_angstrom);
    }

    {
        // Equal-cost routes merge with different incoming directions.  The route
        // arriving eastward is globally straighter after the shared final edge.
        const std::array<int, 3> dimensions = {6, 4, 1};
        std::vector<double> energies(24, 100.0);
        const std::vector<std::array<int, 3>> open = {
            {1,1,0}, {2,1,0}, {3,1,0}, {3,2,0},
            {1,2,0}, {2,2,0}, {4,2,0}};
        for (const auto& point : open) energies[index(point[0], point[1], 0, dimensions)] = 0.0;
        PotentialGrid grid(orthogonal_geometry(dimensions), energies);
        PathGraph graph(grid, {NeighborConnectivity::Six, 1.0, 0.25});
        const DiscretePath path = minimax_search(
            graph, graph.encode(1,1,0), {graph.encode(4,2,0)}, PathMetric::Lexicographic);
        require(path.found);
        require_close(path.cost.path_length_angstrom, 4.0);
        require_close(path.cost.curvature_proxy, 0.5 * 3.14159265358979323846);
        require(path.nodes[1] == graph.encode(1,2,0));
    }

    {
        // The unconstrained low route avoids the selected TS; constrained search must use it.
        const std::array<int, 3> dimensions = {5, 3, 1};
        std::vector<double> energies(15, 100.0);
        for (int x = 0; x < 5; ++x) {
            energies[index(x, 0, 0, dimensions)] = 0.0;
            energies[index(x, 1, 0, dimensions)] = (x == 2 ? 5.0 : 1.0);
        }
        PotentialGrid grid(orthogonal_geometry(dimensions), energies);
        PathGraph graph(grid, {NeighborConnectivity::Six, 10.0, 0.25});
        const auto start = graph.encode(0, 1, 0);
        const auto target = graph.encode(4, 1, 0);
        const auto selected_ts = graph.encode(2, 1, 0);
        PeriodicSearchConstraint constraint;
        constraint.required_target_image = {0, 0, 0};
        constraint.image_extent = 1;
        constraint.require_region_passage = true;
        constraint.required_region.assign(graph.node_count(), 0);
        constraint.required_region[static_cast<std::size_t>(selected_ts)] = 1;
        constraint.enforce_ordered_regions = true;
        constraint.pre_region_nodes.assign(graph.node_count(), 0);
        constraint.post_region_nodes.assign(graph.node_count(), 0);
        constraint.pre_region_nodes[graph.encode(0,1,0)] = 1;
        constraint.pre_region_nodes[graph.encode(1,1,0)] = 1;
        constraint.post_region_nodes[graph.encode(3,1,0)] = 1;
        constraint.post_region_nodes[graph.encode(4,1,0)] = 1;
        const DiscretePath path = minimax_search_periodic(
            graph, start, target, constraint, PathMetric::Minimax);
        require(path.found);
        require_close(path.cost.maximum_energy_kjmol, 5.0);
        require(std::find(path.nodes.begin(), path.nodes.end(), selected_ts) != path.nodes.end());
        require(path.nodes.size() == 5);

        PeriodicSearchConstraint bypass;
        bypass.required_target_image = {0, 0, 0};
        bypass.image_extent = 1;
        bypass.forbidden_nodes.assign(graph.node_count(), 0);
        bypass.forbidden_nodes[static_cast<std::size_t>(selected_ts)] = 1;
        const DiscretePath lower = minimax_search_periodic_bounded(
            graph, start, target, bypass, std::nextafter(5.0, 0.0));
        require(lower.found);
        require_close(lower.cost.maximum_energy_kjmol, 1.0);
        const DiscretePath too_low = minimax_search_periodic_bounded(
            graph, start, target, bypass, -1.0);
        require(!too_low.found);
    }

    {
        // Two spatially separated corridors cross different points of the same
        // TS region. The lower top route ranks first and the bottom route is a
        // genuine second topology, not a one-voxel perturbation.
        const std::array<int, 3> dimensions = {9, 7, 1};
        std::vector<double> energies(63, 100.0);
        for (int y = 1; y <= 5; ++y) {
            energies[index(1, y, 0, dimensions)] = 0.0;
            energies[index(7, y, 0, dimensions)] = 0.0;
        }
        for (int x = 1; x <= 7; ++x) {
            energies[index(x, 1, 0, dimensions)] = 0.0;
            energies[index(x, 5, 0, dimensions)] = 0.0;
        }
        energies[index(4, 1, 0, dimensions)] = 2.0;
        energies[index(4, 5, 0, dimensions)] = 3.0;
        PotentialGrid grid(orthogonal_geometry(dimensions), energies);
        PathGraph graph(grid, {NeighborConnectivity::Six, 10.0, 0.25});
        PeriodicSearchConstraint constraint;
        constraint.required_target_image = {0, 0, 0};
        constraint.image_extent = 1;
        constraint.require_region_passage = true;
        constraint.required_region.assign(graph.node_count(), 0);
        constraint.required_region[graph.encode(4, 1, 0)] = 1;
        constraint.required_region[graph.encode(4, 5, 0)] = 1;
        const KPathSearchResult paths = search_topologically_distinct_paths(
            graph, graph.encode(1, 3, 0), graph.encode(7, 3, 0), constraint,
            PathMetric::Lexicographic, 2);
        require(paths.candidates.size() == 2);
        require_close(paths.candidates[0].path.cost.maximum_energy_kjmol, 2.0);
        require_close(paths.candidates[1].path.cost.maximum_energy_kjmol, 3.0);
        require(paths.candidates[1].minimum_hausdorff_distance_angstrom >= 3.0);
        require(paths.candidates[1].maximum_overlap_fraction < 0.75);
    }

    return 0;
}
