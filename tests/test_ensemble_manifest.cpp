#include "ensemble_manifest.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>

namespace {

void require(bool condition) {
    if (!condition) std::abort();
}

}  // namespace

int main(int argc, char** argv) {
    require(argc == 2);
    const std::filesystem::path root(argv[1]);
    std::filesystem::remove_all(root);
    std::filesystem::create_directories(root);
    std::ofstream(root / "conf 1.cif") << "data_test\n";
    std::ofstream(root / "grid1.cube") << "grid\n";
    std::ofstream(root / "conf2.cif") << "data_test\n";
    std::ofstream(root / "grid2.cube") << "grid\n";
    std::ofstream(root / "unused.cif") << "data_test\n";
    std::ofstream(root / "unused.cube") << "grid\n";
    std::ofstream manifest(root / "manifest.csv");
    manifest << "conformer_id,structure_file,grid_file,weight,temperature\n"
             << "conf_001,\"conf 1.cif\",grid1.cube,2,298\n"
             << "conf_002,conf2.cif,grid2.cube,1,298\n"
             << "unused,unused.cif,unused.cube,0,298\n";
    manifest.close();
    const EnsembleManifest parsed = read_ensemble_manifest(
        (root / "manifest.csv").string(), true);
    require(parsed.rows.size() == 2);
    require(parsed.zero_weight_conformer_ids.size() == 1);
    require(parsed.warnings.size() == 1);
    require(parsed.weights_normalized);
    require(std::abs(parsed.rows[0].effective_weight - 2.0 / 3.0) < 1.0e-14);
    require(std::abs(parsed.rows[1].effective_weight - 1.0 / 3.0) < 1.0e-14);
    require(std::filesystem::path(parsed.rows[0].structure_file).is_absolute());
    return 0;
}
