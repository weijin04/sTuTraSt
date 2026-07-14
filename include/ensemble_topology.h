#ifndef TUTRAST_ENSEMBLE_TOPOLOGY_H
#define TUTRAST_ENSEMBLE_TOPOLOGY_H

#include "grid_geometry.h"
#include "path_io.h"

#include <cstddef>
#include <map>
#include <string>
#include <vector>

struct EnsemblePathTopology {
    std::string conformer_id;
    std::string probe;
    double temperature_K = 0.0;
    double conformer_weight = 0.0;
    int process_id = 0;
    int candidate_rank = 1;
    int from_basin = 0;
    int to_basin = 0;
    int ts_group = 0;
    PeriodicImage crossing;
    double rate_per_s = 0.0;
    bool rate_available = true;
    double barrier_kjmol = 0.0;
    double barrier_s = 0.0;
    double length_angstrom = 0.0;
    Vector3d ts_relative_centroid_angstrom;
    std::vector<Vector3d> relative_path_angstrom;
};

struct TopologyAssignment {
    std::size_t path_index = 0;
    std::size_t cluster_id = 0;
    double hausdorff_angstrom = 0.0;
    double overlap_fraction = 1.0;
    double ts_distance_angstrom = 0.0;
    double relative_length_difference = 0.0;
    double barrier_position_difference = 0.0;
};

struct EnsembleTopologyCluster {
    std::size_t cluster_id = 0;
    std::vector<std::size_t> path_indices;
    double conformer_fraction = 0.0;
    double weighted_probability = 0.0;
    double open_probability = 0.0;
    double barrier_mean_kjmol = 0.0;
    double barrier_low_kjmol = 0.0;
    double barrier_high_kjmol = 0.0;
    double rate_mean_per_s = 0.0;
    double rate_low_per_s = 0.0;
    double rate_high_per_s = 0.0;
};

struct EnsembleTopologyResult {
    std::vector<EnsemblePathTopology> paths;
    std::vector<TopologyAssignment> assignments;
    std::vector<EnsembleTopologyCluster> clusters;
};

struct PathTopologySimilarity {
    bool compatible_connection = false;
    bool same_topology = false;
    double shape_threshold_angstrom = 0.0;
    double hausdorff_angstrom = 0.0;
    double overlap_fraction = 0.0;
    double ts_distance_angstrom = 0.0;
    double relative_length_difference = 0.0;
    double barrier_position_difference = 0.0;
};

PathTopologySimilarity compare_path_topologies(
    const EnsemblePathTopology& left,
    const EnsemblePathTopology& right);

EnsemblePathTopology read_ensemble_path_topology(
    const std::string& path_csv,
    const std::string& conformer_id,
    const std::string& probe,
    double temperature_K,
    double conformer_weight,
    const LegacyPathProcess& process,
    int candidate_rank = 1);

EnsembleTopologyResult cluster_ensemble_path_topologies(
    std::vector<EnsemblePathTopology> paths,
    const std::map<double, std::size_t>& conformer_counts,
    const std::map<double, double>& conformer_weight_sums);

void write_ensemble_topology_outputs(const std::string& output_prefix,
                                     const EnsembleTopologyResult& result);

#endif
