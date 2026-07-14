#include "ensemble_analysis.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>

namespace {

void require(bool condition) {
    if (!condition) std::abort();
}

void write_network(const std::filesystem::path& root, const std::string& name, double rate) {
    std::ofstream(root / (name + "_states.csv"))
        << "state_id,frac_x,frac_y,frac_z,free_energy_kjmol,equilibrium_probability\n"
        << "s0,0,0,0,0,1\n";
    std::ofstream(root / (name + "_edges.csv"))
        << "edge_id,from_state,to_state,rate_per_s,image_a,image_b,image_c,kappa\n"
        << "plus,s0,s0," << rate << ",1,0,0,1\n"
        << "minus,s0,s0," << rate << ",-1,0,0,1\n";
}

}  // namespace

int main(int argc, char** argv) {
    require(argc == 2);
    const std::filesystem::path root(argv[1]);
    std::filesystem::remove_all(root);
    std::filesystem::create_directories(root);
    for (const std::string id : {"a", "b"}) {
        std::ofstream(root / (id + ".cif")) << "data_test\n";
        std::ofstream(root / (id + ".cube")) << "grid\n";
    }
    std::ofstream(root / "cell.dat") << "10 0 0\n0 10 0\n0 0 10\n";
    write_network(root, "a", 1.0);
    write_network(root, "b", 3.0);
    std::ofstream manifest_file(root / "manifest.csv");
    manifest_file << "conformer_id,structure_file,grid_file,weight,temperature,"
                     "network_states_file,network_edges_file,cell_file\n"
                  << "a,a.cif,a.cube,0.25,300,a_states.csv,a_edges.csv,cell.dat\n"
                  << "b,b.cif,b.cube,0.75,300,b_states.csv,b_edges.csv,cell.dat\n";
    manifest_file.close();
    const EnsembleManifest manifest = read_ensemble_manifest(
        (root / "manifest.csv").string(), false);
    const EnsembleDiffusionResult result = analyze_ensemble_networks(manifest, "Kr");
    require(result.conformers.size() == 2);
    require(result.temperatures.size() == 1);
    require(result.temperatures[0].fast_switching_computed);
    require(std::abs(result.conformers[0].diffusion.tensor_m2_per_s[0][0] - 1.0e-18) < 1.0e-28);
    require(std::abs(result.conformers[1].diffusion.tensor_m2_per_s[0][0] - 3.0e-18) < 1.0e-28);
    require(std::abs(result.temperatures[0].slow_weighted_tensor_m2_per_s[0][0]
                     - 2.5e-18) < 1.0e-28);
    require(std::abs(result.temperatures[0].fast_switching.tensor_m2_per_s[0][0]
                     - 2.5e-18) < 1.0e-28);
    write_ensemble_diffusion_outputs((root / "result").string(), result);
    require(std::filesystem::is_regular_file(root / "result_conformer_diffusion.csv"));
    require(std::filesystem::is_regular_file(root / "result_ensemble_diffusion.json"));
    return 0;
}
