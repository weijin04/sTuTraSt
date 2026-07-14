#include "bidirectional_path_search.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace {

PeriodicImage subtract(const PeriodicImage& left, const PeriodicImage& right) {
    return {left.a - right.a, left.b - right.b, left.c - right.c};
}

PeriodicImage add(const PeriodicImage& left, const PeriodicImage& right) {
    return {left.a + right.a, left.b + right.b, left.c + right.c};
}

std::array<int, 3> unwrapped_coordinate(const PathGraph& graph,
                                        PathNodeIndex node,
                                        const PeriodicImage& image) {
    const auto point = graph.decode(node);
    const auto dimensions = graph.grid().geometry().dimensions;
    return {point[0] + image.a * dimensions[0],
            point[1] + image.b * dimensions[1],
            point[2] + image.c * dimensions[2]};
}

double join_curvature(const PathGraph& graph,
                      const DiscretePath& left,
                      const DiscretePath& right_reversed) {
    if (left.nodes.size() < 2 || right_reversed.nodes.size() < 2) return 0.0;
    const auto before = unwrapped_coordinate(
        graph, left.nodes[left.nodes.size() - 2],
        left.images[left.images.size() - 2]);
    const auto meeting = unwrapped_coordinate(
        graph, left.nodes.back(), left.images.back());
    const PeriodicImage shift = left.images.back();
    const auto after = unwrapped_coordinate(
        graph, right_reversed.nodes[1], add(right_reversed.images[1], shift));
    const std::array<double, 3> incoming = {
        static_cast<double>(meeting[0] - before[0]),
        static_cast<double>(meeting[1] - before[1]),
        static_cast<double>(meeting[2] - before[2])};
    const std::array<double, 3> outgoing = {
        static_cast<double>(after[0] - meeting[0]),
        static_cast<double>(after[1] - meeting[1]),
        static_cast<double>(after[2] - meeting[2])};
    double dot = 0.0;
    double incoming_squared = 0.0;
    double outgoing_squared = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        dot += incoming[axis] * outgoing[axis];
        incoming_squared += incoming[axis] * incoming[axis];
        outgoing_squared += outgoing[axis] * outgoing[axis];
    }
    if (incoming_squared == 0.0 || outgoing_squared == 0.0) return 0.0;
    return std::acos(std::clamp(
        dot / std::sqrt(incoming_squared * outgoing_squared), -1.0, 1.0));
}

DiscretePath join(const PathGraph& graph,
                  const DiscretePath& left,
                  const DiscretePath& target_to_meeting) {
    const DiscretePath right = reverse_periodic_path(target_to_meeting);
    DiscretePath result;
    result.found = true;
    result.cost.maximum_energy_kjmol = std::max(
        left.cost.maximum_energy_kjmol, right.cost.maximum_energy_kjmol);
    result.cost.integrated_energy_kjmol_angstrom
        = left.cost.integrated_energy_kjmol_angstrom
        + right.cost.integrated_energy_kjmol_angstrom;
    result.cost.path_length_angstrom = left.cost.path_length_angstrom
                                     + right.cost.path_length_angstrom;
    result.cost.curvature_proxy = left.cost.curvature_proxy
                                + right.cost.curvature_proxy
                                + join_curvature(graph, left, right);
    result.nodes = left.nodes;
    result.images = left.images;
    const PeriodicImage shift = left.images.back();
    for (std::size_t index = 1; index < right.nodes.size(); ++index) {
        result.nodes.push_back(right.nodes[index]);
        result.images.push_back(add(right.images[index], shift));
    }
    return result;
}

bool cost_less(const PathCost& left, const PathCost& right) {
    if (left.maximum_energy_kjmol != right.maximum_energy_kjmol) {
        return left.maximum_energy_kjmol < right.maximum_energy_kjmol;
    }
    if (left.integrated_energy_kjmol_angstrom != right.integrated_energy_kjmol_angstrom) {
        return left.integrated_energy_kjmol_angstrom
             < right.integrated_energy_kjmol_angstrom;
    }
    if (left.path_length_angstrom != right.path_length_angstrom) {
        return left.path_length_angstrom < right.path_length_angstrom;
    }
    return left.curvature_proxy < right.curvature_proxy;
}

PeriodicSearchConstraint leg_constraint(
    const PathGraph& graph,
    const PeriodicSearchConstraint& full,
    PathNodeIndex meeting,
    const PeriodicImage& target_image,
    bool pre_leg) {
    PeriodicSearchConstraint leg;
    leg.required_target_image = target_image;
    leg.image_extent = std::max({full.image_extent,
                                 std::abs(target_image.a),
                                 std::abs(target_image.b),
                                 std::abs(target_image.c)});
    leg.forbidden_nodes = full.forbidden_nodes;
    if (leg.forbidden_nodes.empty()) {
        leg.forbidden_nodes.assign(static_cast<std::size_t>(graph.node_count()), 0);
    }
    for (PathNodeIndex node = 0; node < graph.node_count(); ++node) {
        if (!full.required_region.empty()
            && full.required_region[static_cast<std::size_t>(node)] != 0
            && node != meeting) {
            leg.forbidden_nodes[static_cast<std::size_t>(node)] = 1;
        }
        if (full.enforce_ordered_regions && node != meeting) {
            const auto& allowed = pre_leg ? full.pre_region_nodes : full.post_region_nodes;
            if (allowed.empty() || allowed[static_cast<std::size_t>(node)] == 0) {
                leg.forbidden_nodes[static_cast<std::size_t>(node)] = 1;
            }
        }
    }
    leg.forbidden_nodes[static_cast<std::size_t>(meeting)] = 0;
    return leg;
}

}  // namespace

BidirectionalPathResult search_bidirectional_via_region(
    const PathGraph& graph,
    PathNodeIndex start,
    PathNodeIndex target,
    const PeriodicSearchConstraint& constraint,
    PathMetric metric) {
    if (!constraint.require_region_passage || constraint.required_region.empty()) {
        throw std::invalid_argument(
            "bidirectional TS search requires a nonempty required region");
    }
    const std::size_t node_count = static_cast<std::size_t>(graph.node_count());
    if (constraint.required_region.size() != node_count
        || (!constraint.forbidden_nodes.empty()
            && constraint.forbidden_nodes.size() != node_count)
        || (constraint.enforce_ordered_regions
            && (constraint.pre_region_nodes.size() != node_count
                || constraint.post_region_nodes.size() != node_count))) {
        throw std::invalid_argument(
            "bidirectional TS search mask size does not match graph node count");
    }
    if (constraint.image_extent < 0) {
        throw std::invalid_argument(
            "bidirectional TS search image extent must be nonnegative");
    }
    BidirectionalPathResult result;
    const PeriodicImage crossing = constraint.required_target_image;
    for (PathNodeIndex meeting = 0; meeting < graph.node_count(); ++meeting) {
        if (constraint.required_region[static_cast<std::size_t>(meeting)] == 0
            || !graph.node_accessible(meeting)) {
            continue;
        }
        for (int c = -constraint.image_extent; c <= constraint.image_extent; ++c) {
            for (int b = -constraint.image_extent; b <= constraint.image_extent; ++b) {
                for (int a = -constraint.image_extent; a <= constraint.image_extent; ++a) {
                    const PeriodicImage meeting_image = {a, b, c};
                    ++result.meeting_candidates_tested;
                    const PeriodicSearchConstraint left_constraint = leg_constraint(
                        graph, constraint, meeting, meeting_image, true);
                    const DiscretePath left = minimax_search_periodic(
                        graph, start, meeting, left_constraint, metric);
                    if (!left.found) continue;
                    const PeriodicImage meeting_from_target = subtract(
                        meeting_image, crossing);
                    const PeriodicSearchConstraint right_constraint = leg_constraint(
                        graph, constraint, meeting, meeting_from_target, false);
                    const DiscretePath right = minimax_search_periodic(
                        graph, target, meeting, right_constraint, metric);
                    if (!right.found) continue;
                    DiscretePath candidate = join(graph, left, right);
                    if (candidate.images.back().a != crossing.a
                        || candidate.images.back().b != crossing.b
                        || candidate.images.back().c != crossing.c) {
                        continue;
                    }
                    ++result.successful_joins;
                    if (!result.path.found || cost_less(candidate.cost, result.path.cost)) {
                        result.path = std::move(candidate);
                    }
                }
            }
        }
    }
    return result;
}
