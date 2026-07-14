#include "ensemble_topology.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <vector>

namespace {

void require(bool condition) {
    if (!condition) std::abort();
}

EnsemblePathTopology path(const std::string& id, double weight,
                          std::vector<Vector3d> points, Vector3d ts, double rate) {
    EnsemblePathTopology value;
    value.conformer_id = id;
    value.probe = "Kr";
    value.temperature_K = 300.0;
    value.conformer_weight = weight;
    value.process_id = 1;
    value.from_basin = 1;
    value.to_basin = 2;
    value.ts_group = 1;
    value.crossing = {1, 0, 0};
    value.rate_per_s = rate;
    value.barrier_kjmol = 5.0 + rate;
    value.barrier_s = 0.5;
    value.length_angstrom = 10.0;
    value.ts_relative_centroid_angstrom = ts;
    value.relative_path_angstrom = std::move(points);
    return value;
}

}  // namespace

int main(int argc, char** argv) {
    require(argc == 2);
    const EnsemblePathTopology straight
        = path("similar-a", 0.5, {{0,0,0},{5,0,0},{10,0,0}}, {5,0,0}, 1.0);
    EnsemblePathTopology near
        = path("similar-b", 0.5, {{0,0,0},{5,0.1,0},{10,0,0}}, {5,0.1,0}, 1.0);
    near.probe = "Xe";
    const EnsemblePathTopology distinct
        = path("distinct", 0.5, {{0,0,0},{5,3,0},{10,0,0}}, {5,3,0}, 1.0);
    require(compare_path_topologies(straight, near).same_topology);
    const PathTopologySimilarity dissimilar
        = compare_path_topologies(straight, distinct);
    require(!dissimilar.same_topology);
    require(dissimilar.compatible_connection);
    require(dissimilar.hausdorff_angstrom > dissimilar.shape_threshold_angstrom);

    const EnsembleTopologyResult result = cluster_ensemble_path_topologies({
        path("a", 0.3, {{0,0,0},{5,0,0},{10,0,0}}, {5,0,0}, 1.0),
        path("b", 0.3, {{0,0,0},{5,0.1,0},{10,0,0}}, {5,0.1,0}, 2.0),
        path("c", 0.4, {{0,0,0},{5,3,0},{10,0,0}}, {5,3,0}, 4.0),
    }, {{300.0, 3}}, {{300.0, 1.0}});
    require(result.clusters.size() == 2);
    require(result.clusters[0].path_indices.size() == 2);
    require(result.clusters[1].path_indices.size() == 1);
    require(std::abs(result.clusters[0].weighted_probability - 0.6) < 1.0e-14);
    require(std::abs(result.clusters[0].rate_mean_per_s - 1.5) < 1.0e-14);
    require(result.assignments[1].hausdorff_angstrom > 0.0);
    require(result.assignments[1].overlap_fraction >= 0.7);

    const std::filesystem::path csv(argv[1]);
    std::ofstream file(csv);
    file << "cart_x,cart_y,cart_z,image_a,image_b,image_c,arc_length,s_normalized,"
            "energy_interpolated,region_label,basin_id,ts_group_id\n"
         << "0,0,0,0,0,0,0,0,1,basin,1,0\n"
         << "5,0,0,0,0,0,5,0.5,6,TS,0,2\n"
         << "10,0,0,1,0,0,10,1,2,basin,2,0\n";
    file.close();
    LegacyPathProcess process;
    process.row_id = 7;
    process.from_basin_id = 1;
    process.to_basin_id = 2;
    process.ts_group_id = 2;
    process.crossing = {1, 0, 0};
    process.rate_per_s = 3.0;
    const EnsemblePathTopology parsed = read_ensemble_path_topology(
        csv.string(), "conf", "Kr", 300.0, 1.0, process);
    require(parsed.relative_path_angstrom.size() == 3);
    require(parsed.barrier_kjmol == 6.0);
    require(parsed.barrier_s == 0.5);
    require(parsed.ts_relative_centroid_angstrom.x == 5.0);
    const EnsemblePathTopology alternative = read_ensemble_path_topology(
        csv.string(), "conf", "Kr", 300.0, 1.0, process, 2);
    require(alternative.candidate_rank == 2);
    require(!alternative.rate_available);
    require(std::isnan(alternative.rate_per_s));
    return 0;
}
