#include "path_quality.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <queue>
#include <stdexcept>
#include <utility>

namespace {

double norm(const Vector3d& value) {
    return std::sqrt(value.x * value.x + value.y * value.y + value.z * value.z);
}

double dot(const Vector3d& left, const Vector3d& right) {
    return left.x * right.x + left.y * right.y + left.z * right.z;
}

std::vector<std::array<int, 3>> offsets26() {
    std::vector<std::array<int, 3>> result;
    result.reserve(26);
    for (int z = -1; z <= 1; ++z) {
        for (int y = -1; y <= 1; ++y) {
            for (int x = -1; x <= 1; ++x) {
                if (x != 0 || y != 0 || z != 0) result.push_back({x, y, z});
            }
        }
    }
    return result;
}

double segment_distance(const Vector3d& p0, const Vector3d& p1,
                        const Vector3d& q0, const Vector3d& q1) {
    const Vector3d u = p1 - p0;
    const Vector3d v = q1 - q0;
    const Vector3d w = p0 - q0;
    const double a = dot(u, u);
    const double b = dot(u, v);
    const double c = dot(v, v);
    const double d = dot(u, w);
    const double e = dot(v, w);
    const double denominator = a * c - b * b;
    constexpr double epsilon = 1.0e-15;
    if (a <= epsilon && c <= epsilon) return norm(p0 - q0);
    if (a <= epsilon) {
        const double t = std::clamp(e / c, 0.0, 1.0);
        return norm(p0 - (q0 + v * t));
    }
    if (c <= epsilon) {
        const double s = std::clamp(-d / a, 0.0, 1.0);
        return norm((p0 + u * s) - q0);
    }
    double s_numerator = 0.0;
    double s_denominator = denominator;
    double t_numerator = 0.0;
    double t_denominator = denominator;
    if (denominator < epsilon) {
        s_numerator = 0.0;
        s_denominator = 1.0;
        t_numerator = e;
        t_denominator = c;
    } else {
        s_numerator = b * e - c * d;
        t_numerator = a * e - b * d;
        if (s_numerator < 0.0) {
            s_numerator = 0.0;
            t_numerator = e;
            t_denominator = c;
        } else if (s_numerator > s_denominator) {
            s_numerator = s_denominator;
            t_numerator = e + b;
            t_denominator = c;
        }
    }
    if (t_numerator < 0.0) {
        t_numerator = 0.0;
        if (-d < 0.0) {
            s_numerator = 0.0;
        } else if (-d > a) {
            s_numerator = s_denominator;
        } else {
            s_numerator = -d;
            s_denominator = a;
        }
    } else if (t_numerator > t_denominator) {
        t_numerator = t_denominator;
        if (-d + b < 0.0) {
            s_numerator = 0.0;
        } else if (-d + b > a) {
            s_numerator = s_denominator;
        } else {
            s_numerator = -d + b;
            s_denominator = a;
        }
    }
    const double s = std::abs(s_numerator) < epsilon ? 0.0
                   : s_numerator / s_denominator;
    const double t = std::abs(t_numerator) < epsilon ? 0.0
                   : t_numerator / t_denominator;
    return norm(w + u * s - v * t);
}

}  // namespace

HardMaskClearanceField compute_hard_mask_clearance(const PathGraph& graph) {
    const std::size_t count = static_cast<std::size_t>(graph.node_count());
    HardMaskClearanceField result;
    result.node_clearance_angstrom.assign(
        count, std::numeric_limits<double>::infinity());
    std::vector<std::uint8_t> accessible(count, 0);
    for (std::size_t node = 0; node < count; ++node) {
        accessible[node] = graph.node_accessible(static_cast<PathNodeIndex>(node)) ? 1 : 0;
        result.has_hard_mask = result.has_hard_mask || accessible[node] == 0;
    }
    if (!result.has_hard_mask) return result;

    using QueueItem = std::pair<double, PathNodeIndex>;
    std::priority_queue<QueueItem, std::vector<QueueItem>, std::greater<QueueItem>> queue;
    const auto offsets = offsets26();
    const auto& geometry = graph.grid().geometry();
    for (std::size_t node = 0; node < count; ++node) {
        if (accessible[node] == 0) continue;
        const auto coordinate = graph.decode(static_cast<PathNodeIndex>(node));
        for (const auto& offset : offsets) {
            const PathNodeIndex neighbor = graph.encode(
                coordinate[0] + offset[0], coordinate[1] + offset[1],
                coordinate[2] + offset[2]);
            if (accessible[static_cast<std::size_t>(neighbor)] != 0) continue;
            const Vector3d displacement = geometry.voxel_vectors_angstrom[0] * offset[0]
                                        + geometry.voxel_vectors_angstrom[1] * offset[1]
                                        + geometry.voxel_vectors_angstrom[2] * offset[2];
            result.node_clearance_angstrom[node] = std::min(
                result.node_clearance_angstrom[node], 0.5 * norm(displacement));
        }
        if (std::isfinite(result.node_clearance_angstrom[node])) {
            queue.push({result.node_clearance_angstrom[node],
                        static_cast<PathNodeIndex>(node)});
        }
    }
    while (!queue.empty()) {
        const auto [distance, node] = queue.top();
        queue.pop();
        if (distance != result.node_clearance_angstrom[static_cast<std::size_t>(node)]) {
            continue;
        }
        const auto coordinate = graph.decode(node);
        for (const auto& offset : offsets) {
            const PathNodeIndex neighbor = graph.encode(
                coordinate[0] + offset[0], coordinate[1] + offset[1],
                coordinate[2] + offset[2]);
            if (accessible[static_cast<std::size_t>(neighbor)] == 0) continue;
            const Vector3d displacement = geometry.voxel_vectors_angstrom[0] * offset[0]
                                        + geometry.voxel_vectors_angstrom[1] * offset[1]
                                        + geometry.voxel_vectors_angstrom[2] * offset[2];
            const double candidate = distance + norm(displacement);
            double& current = result.node_clearance_angstrom[static_cast<std::size_t>(neighbor)];
            if (candidate < current) {
                current = candidate;
                queue.push({candidate, neighbor});
            }
        }
    }
    return result;
}

bool polyline_has_self_intersection(const std::vector<Vector3d>& points,
                                    double tolerance_angstrom) {
    if (tolerance_angstrom < 0.0 || !std::isfinite(tolerance_angstrom)) {
        throw std::invalid_argument("self-intersection tolerance must be finite and nonnegative");
    }
    for (std::size_t first = 0; first + 1 < points.size(); ++first) {
        for (std::size_t second = first + 2; second + 1 < points.size(); ++second) {
            if (segment_distance(points[first], points[first + 1],
                                 points[second], points[second + 1])
                <= tolerance_angstrom) {
                return true;
            }
        }
    }
    return false;
}
