#include "k_path_search.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

Vector3d unwrapped_cartesian(const PathGraph& graph,
                             PathNodeIndex node,
                             const PeriodicImage& image) {
    const auto coordinate = graph.decode(node);
    const auto dimensions = graph.grid().geometry().dimensions;
    return graph.grid().geometry().grid_to_cartesian({
        static_cast<double>(coordinate[0] + image.a * dimensions[0]),
        static_cast<double>(coordinate[1] + image.b * dimensions[1]),
        static_cast<double>(coordinate[2] + image.c * dimensions[2])});
}

std::vector<Vector3d> cartesian_points(const PathGraph& graph,
                                       const DiscretePath& path) {
    std::vector<Vector3d> points;
    points.reserve(path.nodes.size());
    for (std::size_t index = 0; index < path.nodes.size(); ++index) {
        points.push_back(unwrapped_cartesian(
            graph, path.nodes[index], path.images[index]));
    }
    return points;
}

double distance(const Vector3d& left, const Vector3d& right) {
    const Vector3d delta = left - right;
    return std::sqrt(delta.x * delta.x + delta.y * delta.y + delta.z * delta.z);
}

double directed_hausdorff(const std::vector<Vector3d>& left,
                          const std::vector<Vector3d>& right) {
    double maximum = 0.0;
    for (const Vector3d& point : left) {
        double nearest = std::numeric_limits<double>::infinity();
        for (const Vector3d& other : right) {
            nearest = std::min(nearest, distance(point, other));
        }
        maximum = std::max(maximum, nearest);
    }
    return maximum;
}

double directed_overlap(const std::vector<Vector3d>& left,
                        const std::vector<Vector3d>& right,
                        double radius) {
    if (left.empty()) return 0.0;
    std::size_t overlapping = 0;
    for (const Vector3d& point : left) {
        bool close = false;
        for (const Vector3d& other : right) {
            if (distance(point, other) <= radius) {
                close = true;
                break;
            }
        }
        if (close) ++overlapping;
    }
    return static_cast<double>(overlapping) / static_cast<double>(left.size());
}

struct Similarity {
    double hausdorff = 0.0;
    double overlap = 1.0;
};

Similarity similarity(const PathGraph& graph,
                      const DiscretePath& left,
                      const DiscretePath& right) {
    const auto left_points = cartesian_points(graph, left);
    const auto right_points = cartesian_points(graph, right);
    const double radius = 1.25 * graph.grid().geometry().shortest_voxel_length();
    return {
        std::max(directed_hausdorff(left_points, right_points),
                 directed_hausdorff(right_points, left_points)),
        0.5 * (directed_overlap(left_points, right_points, radius)
             + directed_overlap(right_points, left_points, radius))};
}

bool distinct_from_all(const PathGraph& graph,
                       const DiscretePath& candidate,
                       const std::vector<KPathCandidate>& accepted,
                       double* minimum_hausdorff,
                       double* maximum_overlap) {
    const double voxel = graph.grid().geometry().shortest_voxel_length();
    double nearest_shape = std::numeric_limits<double>::infinity();
    double largest_overlap = 0.0;
    for (const KPathCandidate& existing : accepted) {
        const Similarity compared = similarity(graph, candidate, existing.path);
        nearest_shape = std::min(nearest_shape, compared.hausdorff);
        largest_overlap = std::max(largest_overlap, compared.overlap);
        // A one-voxel perturbation of the same centerline is not a new topology.
        if (compared.hausdorff < 1.5 * voxel && compared.overlap > 0.75) {
            return false;
        }
    }
    *minimum_hausdorff = std::isfinite(nearest_shape) ? nearest_shape : 0.0;
    *maximum_overlap = largest_overlap;
    return true;
}

std::string signature(const DiscretePath& path) {
    std::ostringstream text;
    for (std::size_t index = 0; index < path.nodes.size(); ++index) {
        text << path.nodes[index] << '@' << path.images[index].a << ','
             << path.images[index].b << ',' << path.images[index].c << ';';
    }
    return text.str();
}

bool candidate_less(const KPathCandidate& left, const KPathCandidate& right) {
    const PathCost& a = left.path.cost;
    const PathCost& b = right.path.cost;
    if (a.maximum_energy_kjmol != b.maximum_energy_kjmol) {
        return a.maximum_energy_kjmol < b.maximum_energy_kjmol;
    }
    if (a.integrated_energy_kjmol_angstrom != b.integrated_energy_kjmol_angstrom) {
        return a.integrated_energy_kjmol_angstrom
             < b.integrated_energy_kjmol_angstrom;
    }
    if (a.path_length_angstrom != b.path_length_angstrom) {
        return a.path_length_angstrom < b.path_length_angstrom;
    }
    if (a.curvature_proxy != b.curvature_proxy) {
        return a.curvature_proxy < b.curvature_proxy;
    }
    return signature(left.path) < signature(right.path);
}

}  // namespace

KPathSearchResult search_topologically_distinct_paths(
    const PathGraph& graph,
    PathNodeIndex start,
    PathNodeIndex target,
    const PeriodicSearchConstraint& constraint,
    PathMetric metric,
    int requested_paths,
    std::size_t maximum_deviation_searches) {
    if (requested_paths <= 0) {
        throw std::invalid_argument("requested path count must be positive");
    }
    // A multi-path set always needs deterministic secondary ordering among
    // equal bottlenecks, even when the caller names the primary metric minimax.
    const PathMetric ranked_metric = requested_paths > 1
        ? PathMetric::Lexicographic : metric;
    KPathSearchResult result;
    DiscretePath primary = minimax_search_periodic(
        graph, start, target, constraint, ranked_metric);
    ++result.searches_attempted;
    if (!primary.found) return result;
    result.candidates.push_back({std::move(primary), 0.0, 0.0});
    std::set<std::string> seen;
    seen.insert(signature(result.candidates.front().path));
    std::size_t expanded = 0;
    std::vector<KPathCandidate> pool;

    while (static_cast<int>(result.candidates.size()) < requested_paths) {
        while (expanded < result.candidates.size()) {
            const DiscretePath& source = result.candidates[expanded].path;
            for (std::size_t node_index = 1;
                 node_index + 1 < source.nodes.size(); ++node_index) {
                if (result.searches_attempted >= maximum_deviation_searches + 1) {
                    result.search_budget_exhausted = true;
                    break;
                }
                const PathNodeIndex forbidden_node = source.nodes[node_index];
                if (forbidden_node == start || forbidden_node == target) continue;
                PeriodicSearchConstraint deviation = constraint;
                if (deviation.forbidden_nodes.empty()) {
                    deviation.forbidden_nodes.assign(
                        static_cast<std::size_t>(graph.node_count()), 0);
                }
                deviation.forbidden_nodes[static_cast<std::size_t>(forbidden_node)] = 1;
                DiscretePath alternative = minimax_search_periodic(
                    graph, start, target, deviation, ranked_metric);
                ++result.searches_attempted;
                if (!alternative.found) continue;
                const std::string path_signature = signature(alternative);
                if (!seen.insert(path_signature).second) continue;
                double minimum_hausdorff = 0.0;
                double maximum_overlap = 0.0;
                if (!distinct_from_all(graph, alternative, result.candidates,
                                       &minimum_hausdorff, &maximum_overlap)) {
                    continue;
                }
                pool.push_back({std::move(alternative), minimum_hausdorff,
                                maximum_overlap});
            }
            ++expanded;
            if (result.search_budget_exhausted) break;
        }

        pool.erase(std::remove_if(pool.begin(), pool.end(), [&](KPathCandidate& candidate) {
            return !distinct_from_all(graph, candidate.path, result.candidates,
                                      &candidate.minimum_hausdorff_distance_angstrom,
                                      &candidate.maximum_overlap_fraction);
        }), pool.end());
        if (pool.empty()) break;
        const auto best = std::min_element(pool.begin(), pool.end(), candidate_less);
        result.candidates.push_back(std::move(*best));
        pool.erase(best);
        if (result.search_budget_exhausted) break;
    }
    return result;
}
