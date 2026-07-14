#ifndef TUTRAST_CONFORMER_NETWORK_H
#define TUTRAST_CONFORMER_NETWORK_H

#include "ensemble_analysis.h"

#include <string>
#include <vector>

struct JointConformerDiffusionResult {
    double temperature_K = 0.0;
    std::size_t state_count = 0;
    std::size_t edge_count = 0;
    bool computed = false;
    std::vector<NetworkState> states;
    std::vector<NetworkEdge> edges;
    DiffusionTensorResult diffusion;
    std::vector<std::string> warnings;
};

std::vector<JointConformerDiffusionResult> solve_joint_conformer_networks(
    const EnsembleDiffusionResult& ensemble,
    const std::string& switching_rates_csv,
    const std::string& basin_mapping_csv);

void write_joint_conformer_outputs(
    const std::string& output_prefix,
    const std::vector<JointConformerDiffusionResult>& results);

#endif
