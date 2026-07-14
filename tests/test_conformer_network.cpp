#include "conformer_network.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>

namespace {

void require(bool condition) {
    if (!condition) std::abort();
}

ConformerDiffusionResult conformer(const std::string& id, double weight, double guest_rate) {
    ConformerDiffusionResult result;
    result.manifest.conformer_id = id;
    result.manifest.temperature_K = 300.0;
    result.manifest.effective_weight = weight;
    result.states = {{"s0", {}, 0.0, 1.0}};
    result.edges = {
        {"plus", 0, 0, guest_rate, {1,0,0}, 1.0},
        {"minus", 0, 0, guest_rate, {-1,0,0}, 1.0},
    };
    result.cell_angstrom = {{{10,0,0},{0,10,0},{0,0,10}}};
    return result;
}

}  // namespace

int main(int argc, char** argv) {
    require(argc == 2);
    const std::filesystem::path root(argv[1]);
    std::filesystem::remove_all(root);
    std::filesystem::create_directories(root);
    EnsembleDiffusionResult ensemble;
    ensemble.probe = "Kr";
    ensemble.conformers = {conformer("a", 0.25, 1.0), conformer("b", 0.75, 3.0)};
    std::ofstream(root / "switch.csv")
        << "edge_id,from_conformer,to_conformer,temperature,rate_per_s\n"
        << "ab,a,b,300,3\n"
        << "ba,b,a,300,1\n";
    std::ofstream(root / "mapping.csv")
        << "from_conformer,to_conformer,from_state,to_state\n"
        << "a,b,s0,s0\n"
        << "b,a,s0,s0\n";
    const auto results = solve_joint_conformer_networks(
        ensemble, (root / "switch.csv").string(), (root / "mapping.csv").string());
    require(results.size() == 1);
    require(results[0].computed);
    require(results[0].state_count == 2);
    require(std::abs(results[0].diffusion.tensor_m2_per_s[0][0] - 2.5e-18) < 1.0e-28);
    require(results[0].diffusion.detailed_balance.within_tolerance);
    write_joint_conformer_outputs((root / "result").string(), results);
    require(std::filesystem::is_regular_file(root / "result_joint_conformer_diffusion.json"));
    require(std::filesystem::is_regular_file(root / "result_joint_network_states.csv"));
    std::ofstream(root / "bad_mapping.csv")
        << "from_conformer,to_conformer,from_state,to_state\n"
        << "a,b,s0,s0\n";
    bool rejected = false;
    try {
        (void)solve_joint_conformer_networks(
            ensemble, (root / "switch.csv").string(), (root / "bad_mapping.csv").string());
    } catch (const std::runtime_error&) {
        rejected = true;
    }
    require(rejected);
    return 0;
}
