#include "minimax_search.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <queue>
#include <stdexcept>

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
