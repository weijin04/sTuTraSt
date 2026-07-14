#include "plumed_export.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>

namespace { void require(bool value) { if (!value) std::abort(); } }

int main(int argc, char** argv) {
    require(argc == 3);
    const GridGeometry geometry = GridGeometry::create(
        {4, 4, 4}, {}, {{{1.0, 0.0, 0.0},
                         {0.0, 1.0, 0.0},
                         {0.0, 0.0, 1.0}}}, 1);
    const std::string prefix = std::string(argv[2]) + "/plumed_smoke";
    std::filesystem::create_directories(argv[2]);
    const auto result = export_plumed_path(
        geometry, {{{0.9, 0.25, 0.25}}, {{0.1, 0.25, 0.25}}},
        {argv[1], "1-4", "2", prefix, "Kr", 400.0, 0.16});
    require(result.framework_atom_count == 4);
    require(result.guest_atom_index == 5);
    require(result.guest_atom_label == "GKr");
    require(result.alignment_atoms.size() == 4);
    require(result.alignment_policy == "explicit_selection");
    require(result.displacement_atoms == std::vector<std::size_t>{2});
    require(result.minimum_framework_center_distance_angstrom > 0.0);
    std::ifstream pdb(result.reference_pdb);
    std::ostringstream pdb_text;
    pdb_text << pdb.rdbuf();
    require(pdb_text.str().find("OCCUPANCY=alignment_weight") != std::string::npos);
    require(pdb_text.str().find("HETATM    5 GKr") != std::string::npos);
    std::ifstream plumed(result.plumed_input);
    std::ostringstream plumed_text;
    plumed_text << plumed.rdbuf();
    require(plumed_text.str().find("PATHMSD REFERENCE=plumed_smoke_path_multimodel.pdb")
            != std::string::npos);
    require(plumed_text.str().find("LAMBDA=400") != std::string::npos);
    require(plumed_text.str().find("ARG=pathcv.sss,pathcv.zzz,zwall.bias")
            != std::string::npos);
    return 0;
}
