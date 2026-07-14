#include "path_resampling.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace {

double distance(const Vector3d& left, const Vector3d& right) {
    const Vector3d delta = left - right;
    return std::sqrt(delta.x * delta.x + delta.y * delta.y + delta.z * delta.z);
}

}  // namespace

std::vector<ArcLengthSample> resample_polyline_equal_arc(
    const std::vector<Vector3d>& points,
    int frame_count) {
    if (points.size() < 2) {
        throw std::invalid_argument("path resampling requires at least two points");
    }
    if (frame_count < 2) {
        throw std::invalid_argument("path resampling requires at least two frames");
    }
    std::vector<double> cumulative(points.size(), 0.0);
    for (std::size_t index = 1; index < points.size(); ++index) {
        const double length = distance(points[index], points[index - 1]);
        if (!(length > 0.0) || !std::isfinite(length)) {
            throw std::invalid_argument("path resampling rejects zero or invalid segments");
        }
        cumulative[index] = cumulative[index - 1] + length;
        if (!std::isfinite(cumulative[index])) {
            throw std::invalid_argument("path arc length is not finite");
        }
    }
    const double total = cumulative.back();
    std::vector<ArcLengthSample> samples;
    samples.reserve(static_cast<std::size_t>(frame_count));
    std::size_t segment = 0;
    for (int frame = 0; frame < frame_count; ++frame) {
        const double progress = static_cast<double>(frame) / (frame_count - 1);
        const double target = frame + 1 == frame_count ? total : progress * total;
        while (segment + 2 < cumulative.size() && cumulative[segment + 1] < target) {
            ++segment;
        }
        const double segment_length = cumulative[segment + 1] - cumulative[segment];
        const double fraction = frame == 0 ? 0.0
            : frame + 1 == frame_count ? 1.0
            : (target - cumulative[segment]) / segment_length;
        samples.push_back({
            points[segment] * (1.0 - fraction) + points[segment + 1] * fraction,
            target, progress, segment, fraction});
    }
    samples.front().cartesian = points.front();
    samples.back().cartesian = points.back();
    return samples;
}

double adjacent_distance_coefficient_of_variation(
    const std::vector<ArcLengthSample>& samples) {
    if (samples.size() < 2) return 0.0;
    std::vector<double> distances;
    distances.reserve(samples.size() - 1);
    for (std::size_t index = 1; index < samples.size(); ++index) {
        distances.push_back(distance(samples[index].cartesian,
                                     samples[index - 1].cartesian));
    }
    const double mean = std::accumulate(distances.begin(), distances.end(), 0.0)
                      / static_cast<double>(distances.size());
    if (!(mean > 0.0)) return 0.0;
    double sum_squared = 0.0;
    for (const double value : distances) {
        const double delta = value - mean;
        sum_squared += delta * delta;
    }
    return std::sqrt(sum_squared / static_cast<double>(distances.size())) / mean;
}

std::vector<ArcLengthSample> resample_polyline_with_anchors(
    const std::vector<Vector3d>& points,
    std::vector<std::size_t> anchor_indices,
    int minimum_frame_count,
    int maximum_frame_count,
    double maximum_distance_cv) {
    if (points.size() < 2 || minimum_frame_count < 2
        || maximum_frame_count < minimum_frame_count
        || !(maximum_distance_cv > 0.0) || !std::isfinite(maximum_distance_cv)) {
        throw std::invalid_argument("invalid anchored path-resampling request");
    }
    anchor_indices.push_back(0);
    anchor_indices.push_back(points.size() - 1);
    std::sort(anchor_indices.begin(), anchor_indices.end());
    anchor_indices.erase(std::unique(anchor_indices.begin(), anchor_indices.end()),
                         anchor_indices.end());
    if (anchor_indices.back() >= points.size()) {
        throw std::invalid_argument("path-resampling anchor is outside the polyline");
    }
    if (anchor_indices.size() > static_cast<std::size_t>(maximum_frame_count)) {
        throw std::invalid_argument("path has more mandatory anchors than the frame limit");
    }
    std::vector<double> cumulative(points.size(), 0.0);
    for (std::size_t index = 1; index < points.size(); ++index) {
        const double length = distance(points[index], points[index - 1]);
        if (!(length > 0.0) || !std::isfinite(length)) {
            throw std::invalid_argument("path resampling rejects zero or invalid segments");
        }
        cumulative[index] = cumulative[index - 1] + length;
        if (!std::isfinite(cumulative[index])) {
            throw std::invalid_argument("path arc length is not finite");
        }
    }
    std::vector<double> interval_lengths(anchor_indices.size() - 1, 0.0);
    for (std::size_t interval = 0; interval < interval_lengths.size(); ++interval) {
        interval_lengths[interval] = cumulative[anchor_indices[interval + 1]]
                                   - cumulative[anchor_indices[interval]];
    }
    const int initial_segments = std::max(
        minimum_frame_count - 1, static_cast<int>(interval_lengths.size()));
    for (int segment_count = initial_segments;
         segment_count < maximum_frame_count; ++segment_count) {
        std::vector<int> allocation(interval_lengths.size(), 1);
        for (int assigned = static_cast<int>(allocation.size());
             assigned < segment_count; ++assigned) {
            std::size_t split = 0;
            for (std::size_t interval = 1; interval < allocation.size(); ++interval) {
                if (interval_lengths[interval] / allocation[interval]
                    > interval_lengths[split] / allocation[split]) split = interval;
            }
            ++allocation[split];
        }
        std::vector<ArcLengthSample> samples;
        samples.reserve(static_cast<std::size_t>(segment_count + 1));
        samples.push_back({points.front(), 0.0, 0.0, 0, 0.0});
        for (std::size_t interval = 0; interval < allocation.size(); ++interval) {
            const double start_arc = cumulative[anchor_indices[interval]];
            for (int step = 1; step <= allocation[interval]; ++step) {
                const double target = step == allocation[interval]
                    ? cumulative[anchor_indices[interval + 1]]
                    : start_arc + interval_lengths[interval]
                        * static_cast<double>(step) / allocation[interval];
                auto upper = std::upper_bound(cumulative.begin(), cumulative.end(), target);
                std::size_t source_segment = upper == cumulative.begin() ? 0
                    : static_cast<std::size_t>(upper - cumulative.begin() - 1);
                source_segment = std::min(source_segment, points.size() - 2);
                const double local_length = cumulative[source_segment + 1]
                                          - cumulative[source_segment];
                const double fraction = target == cumulative.back() ? 1.0
                    : (target - cumulative[source_segment]) / local_length;
                samples.push_back({
                    points[source_segment] * (1.0 - fraction)
                        + points[source_segment + 1] * fraction,
                    target, target / cumulative.back(), source_segment, fraction});
            }
        }
        samples.front().cartesian = points.front();
        samples.back().cartesian = points.back();
        if (adjacent_distance_coefficient_of_variation(samples)
            < maximum_distance_cv) return samples;
    }
    throw std::runtime_error(
        "anchored path frame spacing remains nonuniform at the frame limit");
}
