#ifndef TUTRAST_LEGACY_NETWORK_EXPORT_H
#define TUTRAST_LEGACY_NETWORK_EXPORT_H

#include "cluster.h"
#include "grid_geometry.h"
#include "types.h"

#include <string>
#include <vector>

struct LegacyNetworkArtifacts {
    std::string states_path;
    std::string edges_path;
    std::string cell_path;
    std::string metadata_path;
};

LegacyNetworkArtifacts write_legacy_network_export(
    const std::string& output_prefix,
    double temperature_K,
    double legacy_kappa,
    const std::vector<Process>& processes,
    const ClusterManager& clusters,
    const GridGeometry& geometry,
    const std::string& input_path,
    const std::string& grid_path);

#endif
