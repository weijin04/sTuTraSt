#include "framework_io.h"

#include <cmath>
#include <cstdlib>

namespace { void require(bool value) { if (!value) std::abort(); } }

int main(int argc, char** argv) {
    require(argc == 2);
    const auto structure = read_framework_cif(argv[1]);
    require(structure.atoms.size() == 4);
    require(structure.atoms[1].label == "O1");
    require(structure.atoms[1].element == "O");
    require(std::abs(structure.cell_matrix_angstrom[0][0] - 4.0) < 1.0e-12);
    const auto selected = read_atom_selection("1,2-4,2", structure.atoms.size());
    require(selected.size() == 4);
    require(selection_is_noncollinear(structure, selected));
    require(!selection_is_noncollinear(structure, {1, 2}));
    require_matching_cell_metric(structure.cell_matrix_angstrom,
                                 structure.cell_matrix_angstrom);
    return 0;
}
