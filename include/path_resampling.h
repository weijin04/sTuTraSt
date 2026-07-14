#ifndef TUTRAST_PATH_RESAMPLING_H
#define TUTRAST_PATH_RESAMPLING_H

#include "grid_geometry.h"

#include <cstddef>
#include <vector>

struct ArcLengthSample {
    Vector3d cartesian;
    double arc_length_angstrom = 0.0;
    double normalized_progress = 0.0;
    std::size_t source_segment = 0;
    double segment_fraction = 0.0;
};

std::vector<ArcLengthSample> resample_polyline_equal_arc(
    const std::vector<Vector3d>& points,
    int frame_count);

std::vector<ArcLengthSample> resample_polyline_with_anchors(
    const std::vector<Vector3d>& points,
    std::vector<std::size_t> anchor_indices,
    int minimum_frame_count,
    int maximum_frame_count = 200,
    double maximum_distance_cv = 0.05);

double adjacent_distance_coefficient_of_variation(
    const std::vector<ArcLengthSample>& samples);

#endif
