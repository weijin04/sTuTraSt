#include "plumed_export.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>

namespace {

double norm(const Vector3d& value) {
    return std::sqrt(value.x * value.x + value.y * value.y + value.z * value.z);
}

Vector3d column(const Matrix3d& matrix, int index) {
    return {matrix[0][index], matrix[1][index], matrix[2][index]};
}

double angle(const Vector3d& left, const Vector3d& right) {
    constexpr double pi = 3.14159265358979323846;
    const double cosine = (left.x * right.x + left.y * right.y + left.z * right.z)
                        / (norm(left) * norm(right));
    return std::acos(std::clamp(cosine, -1.0, 1.0)) * 180.0 / pi;
}

std::set<std::size_t> as_set(const std::vector<std::size_t>& values) {
    return {values.begin(), values.end()};
}

std::string atom_name(const FrameworkAtom& atom) {
    if (atom.label.size() <= 4) return atom.label;
    return atom.label.substr(0, 4);
}

std::string unique_guest_name(const FrameworkStructure& structure,
                              const std::string& probe) {
    std::set<std::string> used;
    for (const auto& atom : structure.atoms) used.insert(atom_name(atom));
    std::string candidate = ("G" + probe).substr(0, 4);
    if (!used.count(candidate)) return candidate;
    for (int suffix = 1; suffix <= 999; ++suffix) {
        std::ostringstream name;
        name << 'G' << std::setw(3) << std::setfill('0') << suffix;
        if (!used.count(name.str())) return name.str();
    }
    throw std::runtime_error("cannot construct a unique guest PDB atom name");
}

void write_cryst1(std::ostream& output, const Matrix3d& cell) {
    const Vector3d a = column(cell, 0);
    const Vector3d b = column(cell, 1);
    const Vector3d c = column(cell, 2);
    output << "CRYST1" << std::fixed << std::setprecision(3)
           << std::setw(9) << norm(a) << std::setw(9) << norm(b)
           << std::setw(9) << norm(c) << std::setw(7) << angle(b, c)
           << std::setw(7) << angle(a, c) << std::setw(7) << angle(a, b)
           << " P 1           1\n";
}

void write_atom(std::ostream& output, std::size_t serial,
                const std::string& name, const std::string& element,
                const Vector3d& cartesian, double alignment_weight,
                double displacement_weight, bool guest) {
    if (serial > 99999) throw std::runtime_error("PDB atom serial exceeds 99999");
    output << (guest ? "HETATM" : "ATOM  ") << std::right << std::setw(5) << serial << ' '
           << std::left << std::setw(4) << name.substr(0, 4) << std::right
           << ' ' << (guest ? "GST" : "FRM") << " A" << std::setw(4)
           << (guest ? 2 : 1) << "    " << std::fixed << std::setprecision(3)
           << std::setw(8) << cartesian.x << std::setw(8) << cartesian.y
           << std::setw(8) << cartesian.z << std::setw(6) << std::setprecision(2)
           << alignment_weight << std::setw(6) << displacement_weight
           << "          " << std::setw(2) << element.substr(0, 2) << '\n';
}

void write_model(std::ostream& output, std::size_t model,
                 const FrameworkStructure& structure,
                 const GridGeometry& geometry,
                 const PlumedPathFrame& frame,
                 const std::set<std::size_t>& alignment,
                 const std::set<std::size_t>& displacement,
                 const std::string& probe,
                 const std::string& guest_name) {
    output << "MODEL     " << std::setw(4) << model << '\n';
    write_cryst1(output, geometry.cell_matrix_angstrom);
    output << "REMARK OCCUPANCY=alignment_weight BETA=displacement_weight\n";
    for (const auto& atom : structure.atoms) {
        write_atom(output, atom.index, atom_name(atom), atom.element,
                   geometry.fractional_to_cartesian(atom.fractional),
                   alignment.count(atom.index) ? 1.0 : 0.0,
                   displacement.count(atom.index) ? 1.0 : 0.0, false);
    }
    write_atom(output, structure.atoms.size() + 1, guest_name, probe,
               geometry.fractional_to_cartesian(frame.wrapped_fractional),
               0.0, 1.0, true);
    output << "TER\nENDMDL\n";
}

}  // namespace

PlumedExportResult export_plumed_path(
    const GridGeometry& geometry,
    const std::vector<PlumedPathFrame>& frames,
    const PlumedExportOptions& options) {
    if (frames.size() < 2 || options.framework_cif.empty()
        || options.output_prefix.empty() || options.probe_label.empty()
        || !std::isfinite(options.path_lambda) || options.path_lambda <= 0.0
        || !std::isfinite(options.suggested_z_upper)
        || options.suggested_z_upper <= 0.0) {
        throw std::invalid_argument("invalid PLUMED path export request");
    }
    const FrameworkStructure structure = read_framework_cif(options.framework_cif);
    if (structure.atoms.size() >= 99999) {
        throw std::runtime_error("framework is too large for standard PDB atom serials");
    }
    require_matching_cell_metric(
        structure.cell_matrix_angstrom, geometry.cell_matrix_angstrom);
    std::vector<std::size_t> alignment = options.alignment_selection.empty()
        ? std::vector<std::size_t>{}
        : read_atom_selection(options.alignment_selection, structure.atoms.size());
    if (alignment.empty()) {
        for (const auto& atom : structure.atoms) {
            if (atom.element != "H") alignment.push_back(atom.index);
        }
    }
    if (!selection_is_noncollinear(structure, alignment)) {
        throw std::runtime_error(
            "PATHMSD alignment requires at least three non-collinear framework atoms");
    }
    const std::vector<std::size_t> displacement
        = read_atom_selection(options.displacement_selection, structure.atoms.size());
    const auto alignment_set = as_set(alignment);
    const auto displacement_set = as_set(displacement);

    PlumedExportResult result;
    result.framework_atom_count = structure.atoms.size();
    result.guest_atom_index = structure.atoms.size() + 1;
    result.guest_atom_label = unique_guest_name(structure, options.probe_label);
    result.alignment_atoms = alignment;
    result.alignment_policy = options.alignment_selection.empty()
        ? "all_non_hydrogen_framework_atoms" : "explicit_selection";
    result.displacement_atoms = displacement;
    result.z_upper = options.suggested_z_upper;
    result.minimum_framework_center_distance_angstrom
        = std::numeric_limits<double>::infinity();
    const GridGeometry cell_geometry = GridGeometry::create(
        {1, 1, 1}, {}, {column(geometry.cell_matrix_angstrom, 0),
                         column(geometry.cell_matrix_angstrom, 1),
                         column(geometry.cell_matrix_angstrom, 2)}, 1);
    for (const auto& frame : frames) {
        for (const auto& atom : structure.atoms) {
            const Vector3d difference = frame.wrapped_fractional - atom.fractional;
            const auto image = cell_geometry.nearest_grid_point(difference);
            const Vector3d minimum_image = {
                difference.x - image[0], difference.y - image[1],
                difference.z - image[2]};
            result.minimum_framework_center_distance_angstrom = std::min(
                result.minimum_framework_center_distance_angstrom,
                norm(cell_geometry.fractional_to_cartesian(minimum_image)));
        }
    }
    result.reference_pdb = options.output_prefix + "_path_multimodel.pdb";
    result.plumed_input = options.output_prefix + "_plumed_path.dat";
    {
        std::ofstream output(result.reference_pdb);
        if (!output) throw std::runtime_error("cannot write PLUMED reference PDB");
        for (std::size_t index = 0; index < frames.size(); ++index) {
            write_model(output, index + 1, structure, geometry, frames[index],
                        alignment_set, displacement_set, options.probe_label,
                        result.guest_atom_label);
        }
        output << "END\n";
    }
    const std::filesystem::path frame_directory
        = options.output_prefix + "_path_frames";
    std::filesystem::create_directories(frame_directory);
    for (std::size_t index = 0; index < frames.size(); ++index) {
        std::ostringstream name;
        name << "frame_" << std::setw(4) << std::setfill('0') << index + 1 << ".pdb";
        std::ofstream output(frame_directory / name.str());
        if (!output) throw std::runtime_error("cannot write per-frame PLUMED PDB");
        write_model(output, 1, structure, geometry, frames[index],
                    alignment_set, displacement_set, options.probe_label,
                    result.guest_atom_label);
        output << "END\n";
    }
    {
        std::ofstream output(result.plumed_input);
        if (!output) throw std::runtime_error("cannot write PLUMED input template");
        const std::string reference_name
            = std::filesystem::path(result.reference_pdb).filename().string();
        output << "# Generated for PLUMED 2.10 PATHMSD; edit force constants for your MD units.\n"
               << "# PDB OCCUPANCY is the alignment weight; BETA is displacement weight.\n"
               << "# Framework alignment atoms: ";
        for (std::size_t index = 0; index < alignment.size(); ++index) {
            if (index != 0) output << ',';
            output << alignment[index];
        }
        output << "\n# Displacement atoms: guest " << result.guest_atom_index;
        for (const auto atom : displacement) output << ',' << atom;
        output << "\n# PATHMSD PBC rebuilding is enabled (NOPBC is intentionally absent).\n"
               << "pathcv: PATHMSD REFERENCE=" << reference_name
               << " LAMBDA=" << options.path_lambda << "\n"
               << "zwall: UPPER_WALLS ARG=pathcv.zzz AT=" << result.z_upper
               << " KAPPA=1000.0 EXP=2 EPS=1 OFFSET=0\n"
               << "# Umbrella template; copy per window and choose AT/KAPPA:\n"
               << "# swindow: RESTRAINT ARG=pathcv.sss AT=0.5 KAPPA=1000.0\n"
               << "PRINT ARG=pathcv.sss,pathcv.zzz,zwall.bias STRIDE=100 FILE=COLVAR_PATH\n";
    }
    return result;
}
