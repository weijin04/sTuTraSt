#ifndef TUTRAST_ENSEMBLE_ANALYSIS_H
#define TUTRAST_ENSEMBLE_ANALYSIS_H

#include "ensemble_manifest.h"
#include "markov_diffusion.h"

#include <string>
#include <vector>

struct ConformerDiffusionResult {
    ConformerManifestRow manifest;
    DiffusionTensorResult diffusion;
    std::vector<NetworkState> states;
    std::vector<NetworkEdge> edges;
    Matrix3d cell_angstrom = {};
};

struct TemperatureEnsembleResult {
    double temperature_K = 0.0;
    double weight_sum = 0.0;
    std::array<std::array<double, 3>, 3> slow_weighted_tensor_m2_per_s = {};
    bool slow_weighted_summary_computed = false;
    bool fast_switching_computed = false;
    DiffusionTensorResult fast_switching;
    std::vector<std::string> warnings;
};

struct EnsembleDiffusionResult {
    std::string probe;
    std::vector<ConformerDiffusionResult> conformers;
    std::vector<TemperatureEnsembleResult> temperatures;
    std::vector<std::string> warnings;
    std::vector<std::string> zero_weight_conformer_ids;
};

EnsembleDiffusionResult analyze_ensemble_networks(const EnsembleManifest& manifest,
                                                  const std::string& probe);

void write_ensemble_diffusion_outputs(const std::string& output_prefix,
                                      const EnsembleDiffusionResult& result);

#endif
