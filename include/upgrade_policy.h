#ifndef TUTRAST_UPGRADE_POLICY_H
#define TUTRAST_UPGRADE_POLICY_H

#include "platform_schema.h"

#include <string>
#include <vector>

struct UpgradeThresholds {
    double conformer_diffusion_ratio = 10.0;
    double high_occupancy_fraction = 0.5;
    double thermodynamic_factor_change = 0.5;
    double cross_correlation_fraction = 0.2;
};

struct UpgradeSignals {
    bool grid_not_converged = false;
    bool path_topology_sensitive = false;
    bool potential_models_disagree = false;
    bool path_near_hard_region = false;
    bool conformer_topology_changes = false;
    bool conformer_sign_flip = false;
    double conformer_diffusion_max_to_min = 1.0;
    bool guest_induced_opening = false;
    double occupancy_fraction = 0.0;
    double relative_thermodynamic_factor_change = 0.0;
    bool single_file_or_shared_bottleneck = false;
    bool strong_adsorption_competition = false;
    double cross_correlation_fraction = 0.0;
    bool pore_composition_differs_from_feed = false;
    bool final_ranking_or_experimental_decision = false;
    bool confidence_interval_crosses_decision = false;
};

struct UpgradeDecision {
    FidelityLevel current_level = FidelityLevel::L0Structure;
    FidelityLevel recommended_level = FidelityLevel::L0Structure;
    bool upgrade_required = false;
    bool same_level_refinement_required = false;
    std::vector<std::string> triggered_rules;
    std::string incremental_cost_category;
    std::string expected_resolution;
};

UpgradeDecision evaluate_upgrade(FidelityLevel current_level,
                                 const UpgradeSignals& signals,
                                 const UpgradeThresholds& thresholds = {});

#endif
