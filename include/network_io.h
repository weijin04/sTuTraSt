#ifndef TUTRAST_NETWORK_IO_H
#define TUTRAST_NETWORK_IO_H

#include "markov_diffusion.h"

#include <map>
#include <string>
#include <vector>

struct ParsedMarkovNetwork {
    std::vector<NetworkState> states;
    std::vector<NetworkEdge> edges;
    std::vector<double> input_rates_per_s;
};

ParsedMarkovNetwork read_markov_network_csv(const std::string& states_path,
                                             const std::string& edges_path);
Matrix3d read_cell_matrix(const std::string& path);
std::map<std::string, double> read_kappa_overrides(const std::string& path);

void write_diffusion_outputs(const std::string& output_prefix,
                             const ParsedMarkovNetwork& network,
                             const DiffusionTensorResult& result,
                             double temperature_K);

#endif
