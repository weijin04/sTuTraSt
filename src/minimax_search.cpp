#include "minimax_search.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <queue>
#include <stdexcept>
#include <tuple>
#include <unordered_map>

namespace {

bool cost_less(const PathCost& left, const PathCost& right, PathMetric metric) {
    if (left.maximum_energy_kjmol != right.maximum_energy_kjmol) {
        return left.maximum_energy_kjmol < right.maximum_energy_kjmol;
    }
    if (metric == PathMetric::Minimax) {
        return false;
    }
    if (left.integrated_energy_kjmol_angstrom != right.integrated_energy_kjmol_angstrom) {
        return left.integrated_energy_kjmol_angstrom < right.integrated_energy_kjmol_angstrom;
    }
    if (left.path_length_angstrom != right.path_length_angstrom) {
        return left.path_length_angstrom < right.path_length_angstrom;
    }
    return left.curvature_proxy < right.curvature_proxy;
}

double direction_curvature(const std::array<int, 3>& previous,
                           const std::array<int, 3>& next) {
    const double previous_norm = std::sqrt(
        previous[0] * previous[0] + previous[1] * previous[1] + previous[2] * previous[2]);
    const double next_norm = std::sqrt(
        next[0] * next[0] + next[1] * next[1] + next[2] * next[2]);
    if (previous_norm == 0.0 || next_norm == 0.0) {
        return 0.0;
    }
    const double cosine = std::clamp(
        (previous[0] * next[0] + previous[1] * next[1] + previous[2] * next[2])
        / (previous_norm * next_norm), -1.0, 1.0);
    return std::acos(cosine);
}

struct Record {
    PathCost cost;
    PathNodeIndex predecessor = 0;
    PeriodicImage image_delta;
    std::array<int, 3> incoming_offset = {0, 0, 0};
    bool reached = false;
    bool has_predecessor = false;
};

struct QueueItem {
    PathCost cost;
    PathNodeIndex node = 0;
};

struct QueueGreater {
    PathMetric metric;
    bool operator()(const QueueItem& left, const QueueItem& right) const {
        if (cost_less(right.cost, left.cost, metric)) {
            return true;
        }
        if (cost_less(left.cost, right.cost, metric)) {
            return false;
        }
        return left.node > right.node;
    }
};

bool costs_equal(const PathCost& left, const PathCost& right) {
    return left.maximum_energy_kjmol == right.maximum_energy_kjmol
        && left.integrated_energy_kjmol_angstrom == right.integrated_energy_kjmol_angstrom
        && left.path_length_angstrom == right.path_length_angstrom
        && left.curvature_proxy == right.curvature_proxy;
}

PeriodicImage add(const PeriodicImage& left, const PeriodicImage& right) {
    return {left.a + right.a, left.b + right.b, left.c + right.c};
}

bool equal(const PeriodicImage& left, const PeriodicImage& right) {
    return left.a == right.a && left.b == right.b && left.c == right.c;
}

struct PeriodicState {
    PathNodeIndex node = 0;
    PeriodicImage image;
    bool passed_region = false;

    bool operator==(const PeriodicState& other) const {
        return node == other.node && equal(image, other.image)
            && passed_region == other.passed_region;
    }
};

struct PeriodicStateHash {
    std::size_t operator()(const PeriodicState& state) const {
        std::size_t hash = std::hash<PathNodeIndex>{}(state.node);
        auto combine = [&hash](std::size_t value) {
            hash ^= value + 0x9e3779b97f4a7c15ULL + (hash << 6) + (hash >> 2);
        };
        combine(std::hash<int>{}(state.image.a));
        combine(std::hash<int>{}(state.image.b));
        combine(std::hash<int>{}(state.image.c));
        combine(std::hash<bool>{}(state.passed_region));
        return hash;
    }
};

struct PeriodicRecord {
    PathCost cost;
    PeriodicState predecessor;
    std::array<int, 3> incoming_offset = {0, 0, 0};
    bool has_predecessor = false;
};

struct PeriodicQueueItem {
    PathCost cost;
    PeriodicState state;
};

struct PeriodicQueueGreater {
    PathMetric metric;
    bool operator()(const PeriodicQueueItem& left,
                    const PeriodicQueueItem& right) const {
        if (cost_less(right.cost, left.cost, metric)) {
            return true;
        }
        if (cost_less(left.cost, right.cost, metric)) {
            return false;
        }
        return std::tie(left.state.node, left.state.image.a, left.state.image.b,
                        left.state.image.c, left.state.passed_region)
             > std::tie(right.state.node, right.state.image.a, right.state.image.b,
                        right.state.image.c, right.state.passed_region);
    }
};

bool inside_extent(const PeriodicImage& image, int extent) {
    return std::abs(image.a) <= extent
        && std::abs(image.b) <= extent
        && std::abs(image.c) <= extent;
}

}  // namespace

DiscretePath minimax_search(const PathGraph& graph,
                            PathNodeIndex start,
                            const std::vector<PathNodeIndex>& targets,
                            PathMetric metric) {
    if (start >= graph.node_count()) {
        throw std::invalid_argument("path start is outside the graph");
    }
    if (!graph.node_accessible(start)) {
        return {};
    }
    std::vector<bool> is_target(static_cast<std::size_t>(graph.node_count()), false);
    for (PathNodeIndex target : targets) {
        if (target >= graph.node_count()) {
            throw std::invalid_argument("path target is outside the graph");
        }
        is_target[static_cast<std::size_t>(target)] = true;
    }

    std::vector<Record> records(static_cast<std::size_t>(graph.node_count()));
    Record& start_record = records[static_cast<std::size_t>(start)];
    const auto start_coordinate = graph.decode(start);
    start_record.cost = {
        graph.grid().energy_at(start_coordinate[0], start_coordinate[1], start_coordinate[2]),
        0.0, 0.0, 0.0};
    start_record.reached = true;

    std::priority_queue<QueueItem, std::vector<QueueItem>, QueueGreater> queue(
        QueueGreater{metric});
    queue.push({start_record.cost, start});
    PathNodeIndex reached_target = graph.node_count();

    while (!queue.empty()) {
        const QueueItem current = queue.top();
        queue.pop();
        const Record& current_record = records[static_cast<std::size_t>(current.node)];
        if (!costs_equal(current.cost, current_record.cost)) {
            continue;
        }
        if (is_target[static_cast<std::size_t>(current.node)]) {
            reached_target = current.node;
            break;
        }

        for (const PathEdge& edge : graph.neighbors(current.node)) {
            PathCost candidate = {
                std::max(current.cost.maximum_energy_kjmol, edge.maximum_energy_kjmol),
                current.cost.integrated_energy_kjmol_angstrom
                    + edge.integrated_energy_kjmol_angstrom,
                current.cost.path_length_angstrom + edge.cartesian_length_angstrom,
                current.cost.curvature_proxy
                    + direction_curvature(current_record.incoming_offset, edge.offset),
            };
            Record& target_record = records[static_cast<std::size_t>(edge.target)];
            if (!target_record.reached
                || cost_less(candidate, target_record.cost, metric)) {
                target_record.cost = candidate;
                target_record.predecessor = current.node;
                target_record.image_delta = edge.image_delta;
                target_record.incoming_offset = edge.offset;
                target_record.reached = true;
                target_record.has_predecessor = true;
                queue.push({candidate, edge.target});
            }
        }
    }

    if (reached_target == graph.node_count()) {
        return {};
    }

    DiscretePath path;
    path.found = true;
    path.cost = records[static_cast<std::size_t>(reached_target)].cost;
    std::vector<PeriodicImage> reverse_deltas;
    PathNodeIndex node = reached_target;
    path.nodes.push_back(node);
    while (node != start) {
        const Record& record = records[static_cast<std::size_t>(node)];
        if (!record.has_predecessor) {
            throw std::logic_error("broken minimax predecessor chain");
        }
        reverse_deltas.push_back(record.image_delta);
        node = record.predecessor;
        path.nodes.push_back(node);
    }
    std::reverse(path.nodes.begin(), path.nodes.end());
    std::reverse(reverse_deltas.begin(), reverse_deltas.end());
    path.images.resize(path.nodes.size());
    for (std::size_t index = 1; index < path.images.size(); ++index) {
        path.images[index] = add(path.images[index - 1], reverse_deltas[index - 1]);
    }
    return path;
}

DiscretePath minimax_search_periodic(
    const PathGraph& graph,
    PathNodeIndex start,
    PathNodeIndex target,
    const PeriodicSearchConstraint& constraint,
    PathMetric metric) {
    if (start >= graph.node_count() || target >= graph.node_count()) {
        throw std::invalid_argument("periodic path endpoint is outside the graph");
    }
    if (constraint.image_extent < 0
        || !inside_extent(constraint.required_target_image, constraint.image_extent)) {
        throw std::invalid_argument("required image is outside the configured search extent");
    }
    const std::size_t count = static_cast<std::size_t>(graph.node_count());
    if ((!constraint.forbidden_nodes.empty() && constraint.forbidden_nodes.size() != count)
        || (!constraint.required_region.empty() && constraint.required_region.size() != count)) {
        throw std::invalid_argument("periodic path mask size does not match graph node count");
    }
    auto forbidden = [&](PathNodeIndex node) {
        return !constraint.forbidden_nodes.empty()
            && constraint.forbidden_nodes[static_cast<std::size_t>(node)] != 0;
    };
    auto in_required_region = [&](PathNodeIndex node) {
        return !constraint.required_region.empty()
            && constraint.required_region[static_cast<std::size_t>(node)] != 0;
    };
    if (!graph.node_accessible(start) || !graph.node_accessible(target)
        || forbidden(start) || forbidden(target)) {
        return {};
    }

    const auto start_coordinate = graph.decode(start);
    const PeriodicState start_state{
        start, {}, in_required_region(start)};
    PeriodicRecord start_record;
    start_record.cost = {
        graph.grid().energy_at(start_coordinate[0], start_coordinate[1], start_coordinate[2]),
        0.0, 0.0, 0.0};

    std::unordered_map<PeriodicState, PeriodicRecord, PeriodicStateHash> records;
    records.emplace(start_state, start_record);
    std::priority_queue<PeriodicQueueItem,
                        std::vector<PeriodicQueueItem>,
                        PeriodicQueueGreater> queue(PeriodicQueueGreater{metric});
    queue.push({start_record.cost, start_state});
    PeriodicState reached_state;
    bool found = false;

    while (!queue.empty()) {
        const PeriodicQueueItem current = queue.top();
        queue.pop();
        const auto record_iterator = records.find(current.state);
        if (record_iterator == records.end()
            || !costs_equal(current.cost, record_iterator->second.cost)) {
            continue;
        }
        const PeriodicRecord& current_record = record_iterator->second;
        if (current.state.node == target
            && equal(current.state.image, constraint.required_target_image)
            && (!constraint.require_region_passage || current.state.passed_region)) {
            reached_state = current.state;
            found = true;
            break;
        }

        for (const PathEdge& edge : graph.neighbors(current.state.node)) {
            if (forbidden(edge.target)) {
                continue;
            }
            const PeriodicImage next_image = add(current.state.image, edge.image_delta);
            if (!inside_extent(next_image, constraint.image_extent)) {
                continue;
            }
            const PeriodicState next_state{
                edge.target,
                next_image,
                current.state.passed_region || in_required_region(edge.target),
            };
            const PathCost candidate = {
                std::max(current.cost.maximum_energy_kjmol, edge.maximum_energy_kjmol),
                current.cost.integrated_energy_kjmol_angstrom
                    + edge.integrated_energy_kjmol_angstrom,
                current.cost.path_length_angstrom + edge.cartesian_length_angstrom,
                current.cost.curvature_proxy
                    + direction_curvature(current_record.incoming_offset, edge.offset),
            };
            auto next_iterator = records.find(next_state);
            if (next_iterator == records.end()
                || cost_less(candidate, next_iterator->second.cost, metric)) {
                PeriodicRecord next_record;
                next_record.cost = candidate;
                next_record.predecessor = current.state;
                next_record.incoming_offset = edge.offset;
                next_record.has_predecessor = true;
                records[next_state] = next_record;
                queue.push({candidate, next_state});
            }
        }
    }

    if (!found) {
        return {};
    }

    DiscretePath path;
    path.found = true;
    path.cost = records.at(reached_state).cost;
    PeriodicState state = reached_state;
    while (true) {
        path.nodes.push_back(state.node);
        path.images.push_back(state.image);
        if (state == start_state) {
            break;
        }
        const PeriodicRecord& record = records.at(state);
        if (!record.has_predecessor) {
            throw std::logic_error("broken periodic minimax predecessor chain");
        }
        state = record.predecessor;
    }
    std::reverse(path.nodes.begin(), path.nodes.end());
    std::reverse(path.images.begin(), path.images.end());
    return path;
}
