#ifndef TUTRAST_FRAMEWORK_IO_H
#define TUTRAST_FRAMEWORK_IO_H

#include "grid_geometry.h"

#include <cstddef>
#include <string>
#include <vector>

struct FrameworkAtom {
    std::size_t index = 0;  // one-based MD/PLUMED atom index
    std::string label;
    std::string element;
    Vector3d fractional;
};

struct FrameworkStructure {
    Matrix3d cell_matrix_angstrom = {};
    std::vector<FrameworkAtom> atoms;
};

FrameworkStructure read_framework_cif(const std::string& path);

// Accepts a comma/whitespace-separated one-based list with inclusive ranges,
// or a file containing the same syntax and # comments.
std::vector<std::size_t> read_atom_selection(const std::string& specification,
                                             std::size_t atom_count);

bool selection_is_noncollinear(const FrameworkStructure& structure,
                               const std::vector<std::size_t>& selection,
                               double tolerance_angstrom = 1.0e-8);

void require_matching_cell_metric(const Matrix3d& framework_cell,
                                  const Matrix3d& grid_cell,
                                  double relative_tolerance = 1.0e-5);

#endif
