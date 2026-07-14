#ifndef TUTRAST_PLUMED_EXPORT_H
#define TUTRAST_PLUMED_EXPORT_H

#include "framework_io.h"

#include <cstddef>
#include <string>
#include <vector>

struct PlumedPathFrame {
    Vector3d wrapped_fractional;
};

struct PlumedExportOptions {
    std::string framework_cif;
    std::string alignment_selection;
    std::string displacement_selection;
    std::string output_prefix;
    std::string probe_label;
    double path_lambda = 500.0;
    double suggested_z_upper = 0.25;
};

struct PlumedExportResult {
    std::size_t framework_atom_count = 0;
    std::size_t guest_atom_index = 0;
    std::string guest_atom_label;
    std::vector<std::size_t> alignment_atoms;
    std::string alignment_policy;
    std::vector<std::size_t> displacement_atoms;
    double z_upper = 0.0;
    double minimum_framework_center_distance_angstrom = 0.0;
    std::string reference_pdb;
    std::string plumed_input;
};

PlumedExportResult export_plumed_path(
    const GridGeometry& grid_geometry,
    const std::vector<PlumedPathFrame>& frames,
    const PlumedExportOptions& options);

#endif
