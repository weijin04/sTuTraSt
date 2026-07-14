#ifndef TUTRAST_MIXTURE_TRANSPORT_H
#define TUTRAST_MIXTURE_TRANSPORT_H

#include "upgrade_policy.h"

#include <optional>
#include <string>
#include <vector>

using DenseMatrix = std::vector<std::vector<double>>;

struct MixtureComponentState {
    std::string component_id;
    double feed_mole_fraction = 0.0;
    double adsorbed_mole_fraction = 0.0;
    double loading_mol_per_kg = 0.0;
    std::optional<double> loading_standard_error;
    std::optional<double> pure_loading_mol_per_kg;
};

struct MixtureStateInput {
    double temperature_K = 0.0;
    double pressure_Pa = 0.0;
    double adsorbent_bulk_density_kg_per_m3 = 0.0;
    std::vector<MixtureComponentState> components;
};

struct MatrixWithUncertainty {
    DenseMatrix values;
    DenseMatrix standard_errors;
};

struct MaxwellStefanFrictionInput {
    std::vector<double> framework_D_m2_per_s;
    std::vector<double> framework_D_standard_errors;
    DenseMatrix exchange_D_m2_per_s;
    DenseMatrix exchange_D_standard_errors;
};

enum class MixtureDrivingMode {
    ChemicalPotentialGradient,
    LogLoadingGradient,
};

struct MixtureDrivingInput {
    MixtureDrivingMode mode = MixtureDrivingMode::ChemicalPotentialGradient;
    std::vector<double> values;
};

struct OnsagerValidation {
    bool supplied = false;
    bool symmetric = false;
    bool positive_semidefinite = false;
    double maximum_symmetry_residual = 0.0;
    double minimum_eigenvalue = 0.0;
    double maximum_cross_correlation_fraction = 0.0;
    std::vector<double> eigenvalues;
};

struct MixtureThresholds {
    double strong_competition_suppression = 0.30;
    double pore_feed_composition_l1 = 0.20;
    double cross_friction_flux_fraction = 0.20;
    double selectivity_log_margin = 0.20;
    double matrix_relative_tolerance = 1.0e-10;
};

struct MixtureSelectivityResult {
    std::string numerator_component;
    std::string denominator_component;
    std::optional<double> alpha_adsorption;
    std::optional<double> alpha_diffusion_framework;
    std::optional<double> alpha_perm_estimated;
    std::optional<double> alpha_flux_MS;
    std::optional<double> alpha_flux_MS_standard_error;
    std::optional<double> alpha_flux_Onsager;
    std::optional<double> alpha_flux_Onsager_standard_error;
    std::string sign_stability = "undetermined";
};

struct MixtureTransportResult {
    std::vector<std::string> component_order;
    DenseMatrix thermodynamic_factor;
    DenseMatrix maxwell_stefan_friction_s_per_m2;
    std::vector<double> chemical_potential_gradient_J_per_mol_m;
    std::vector<double> flux_MS_mol_per_m2_s;
    std::vector<double> flux_MS_standard_error;
    std::vector<double> flux_framework_only_mol_per_m2_s;
    std::vector<double> flux_Onsager_mol_per_m2_s;
    std::vector<double> flux_Onsager_standard_error;
    OnsagerValidation onsager_validation;
    double maximum_competition_suppression = 0.0;
    double pore_feed_composition_l1 = 0.0;
    double cross_friction_flux_fraction = 0.0;
    MixtureSelectivityResult selectivity;
    UpgradeDecision upgrade;
    std::vector<std::string> assumptions;
    std::vector<std::string> warnings;
};

MixtureTransportResult analyze_mixture_transport(
    const MixtureStateInput& state,
    const MatrixWithUncertainty& thermodynamic_factor,
    const MaxwellStefanFrictionInput& friction,
    const MixtureDrivingInput& driving,
    const std::optional<MatrixWithUncertainty>& onsager,
    const std::string& selectivity_numerator,
    const std::string& selectivity_denominator,
    bool single_file_or_shared_bottleneck,
    const MixtureThresholds& thresholds = {});

#endif
