#ifndef TUTRAST_SCIENTIFIC_VISUALIZATION_H
#define TUTRAST_SCIENTIFIC_VISUALIZATION_H

#include "direct_transport.h"
#include "kmc_validation.h"
#include "markov_diffusion.h"
#include "mixture_transport.h"
#include "upgrade_policy.h"

#include <string>
#include <vector>

struct PathVisualizationPoint {
    double cart_x_angstrom = 0.0;
    double cart_y_angstrom = 0.0;
    double cart_z_angstrom = 0.0;
    double normalized_progress = 0.0;
    double energy_kjmol = 0.0;
    double curvature_inverse_angstrom = 0.0;
    bool in_or_near_ts = false;
};

void write_path_visualization_svg(
    const std::string& path,
    const std::vector<PathVisualizationPoint>& points);

void write_diffusion_visualization_svg(
    const std::string& path,
    const DiffusionTensorResult& result);

void write_kmc_uncertainty_visualization_svg(
    const std::string& path,
    const DiffusionTensorResult& analytical,
    const KmcValidationResult& kmc);

void write_mixture_separation_visualization_svg(
    const std::string& path,
    const MixtureTransportResult& result);

void write_direct_transport_visualization_svg(
    const std::string& path,
    const DirectTransportResult& result);

void write_upgrade_visualization_svg(
    const std::string& path,
    const UpgradeDecision& decision);

#endif
