#include "path_resampling.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <vector>

namespace {

void require(bool condition) {
    if (!condition) std::abort();
}

bool close(double left, double right, double tolerance = 1.0e-12) {
    return std::abs(left - right) <= tolerance;
}

}  // namespace

int main() {
    const std::vector<Vector3d> bent = {
        {0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}, {2.0, 2.0, 0.0}};
    const auto samples = resample_polyline_equal_arc(bent, 5);
    require(samples.size() == 5);
    require(close(samples.front().cartesian.x, 0.0));
    require(close(samples.back().cartesian.x, 2.0));
    require(close(samples.back().cartesian.y, 2.0));
    require(close(samples[2].cartesian.x, 2.0));
    require(close(samples[2].cartesian.y, 0.0));
    require(close(samples[3].arc_length_angstrom, 3.0));
    require(close(samples[3].normalized_progress, 0.75));
    require(close(adjacent_distance_coefficient_of_variation(samples), 0.0));

    const auto anchored = resample_polyline_with_anchors(bent, {1}, 20);
    require(anchored.size() >= 20);
    require(adjacent_distance_coefficient_of_variation(anchored) < 0.05);
    require(std::any_of(anchored.begin(), anchored.end(), [](const ArcLengthSample& sample) {
        return close(sample.cartesian.x, 2.0) && close(sample.cartesian.y, 0.0);
    }));

    bool rejected = false;
    try {
        (void)resample_polyline_equal_arc({{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}, 20);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    require(rejected);
    return 0;
}
