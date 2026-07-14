#ifndef TUTRAST_PATH_QUALITY_H
#define TUTRAST_PATH_QUALITY_H

#include "path_graph.h"

#include <vector>

struct HardMaskClearanceField {
    std::vector<double> node_clearance_angstrom;
    bool has_hard_mask = false;
};

// Computes a periodic 26-neighbor distance transform from accessible node
// centers to the nearest hard-mask interface. Values are conservative
// centerline distances on the voxel graph, not framework van der Waals radii.
HardMaskClearanceField compute_hard_mask_clearance(const PathGraph& graph);

bool polyline_has_self_intersection(const std::vector<Vector3d>& points,
                                    double tolerance_angstrom);

#endif
