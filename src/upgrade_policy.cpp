#include "upgrade_policy.h"

#include <algorithm>
#include <utility>

namespace {

void recommend(UpgradeDecision& decision,
               FidelityLevel level,
               std::string rule) {
    if (static_cast<int>(level) > static_cast<int>(decision.recommended_level)) {
        decision.recommended_level = level;
    }
    decision.triggered_rules.push_back(std::move(rule));
}

}  // namespace

UpgradeDecision evaluate_upgrade(FidelityLevel current_level,
                                 const UpgradeSignals& signals,
                                 const UpgradeThresholds& thresholds) {
    UpgradeDecision decision;
    decision.current_level = current_level;
    decision.recommended_level = current_level;

    if (signals.grid_not_converged || signals.path_topology_sensitive
        || signals.potential_models_disagree || signals.path_near_hard_region) {
        decision.same_level_refinement_required = true;
        decision.triggered_rules.push_back("potential_or_path_refinement");
    }

    if (signals.conformer_topology_changes || signals.conformer_sign_flip
        || signals.guest_induced_opening
        || signals.conformer_diffusion_max_to_min > thresholds.conformer_diffusion_ratio) {
        recommend(decision, FidelityLevel::L2FlexibleEnsemble,
                  "explicit_flexible_conformer_analysis");
    }

    if (signals.occupancy_fraction > 0.0
        || signals.relative_thermodynamic_factor_change > 0.0) {
        recommend(decision, FidelityLevel::L3SingleComponentLoading,
                  "loading_and_adsorption_thermodynamics");
    }

    if (signals.strong_adsorption_competition
        || signals.pore_composition_differs_from_feed
        || signals.cross_correlation_fraction > 0.0) {
        recommend(decision, FidelityLevel::L4MixtureTransport,
                  "mixture_cross_transport");
    }

    if (signals.occupancy_fraction >= thresholds.high_occupancy_fraction
        || signals.single_file_or_shared_bottleneck
        || signals.relative_thermodynamic_factor_change
               >= thresholds.thermodynamic_factor_change
        || signals.cross_correlation_fraction >= thresholds.cross_correlation_fraction) {
        recommend(decision, FidelityLevel::L5EquilibriumMolecularDynamics,
                  "many_particle_correlation_validation");
    }

    if (signals.final_ranking_or_experimental_decision
        || signals.confidence_interval_crosses_decision
        || (signals.strong_adsorption_competition
            && signals.pore_composition_differs_from_feed)) {
        recommend(decision, FidelityLevel::L6DirectNonequilibriumFlux,
                  "direct_flux_decision_validation");
    }

    decision.upgrade_required =
        static_cast<int>(decision.recommended_level) > static_cast<int>(current_level);
    if (!decision.upgrade_required && !decision.same_level_refinement_required) {
        decision.incremental_cost_category = "none";
        decision.expected_resolution = "current fidelity is adequate for configured checks";
    } else if (decision.recommended_level <= FidelityLevel::L2FlexibleEnsemble) {
        decision.incremental_cost_category = "low_to_moderate";
        decision.expected_resolution = "path, potential-model, or conformer sensitivity";
    } else if (decision.recommended_level <= FidelityLevel::L4MixtureTransport) {
        decision.incremental_cost_category = "moderate";
        decision.expected_resolution = "loading, adsorption competition, and cross friction";
    } else {
        decision.incremental_cost_category = "high";
        decision.expected_resolution = "many-particle correlations or direct steady flux";
    }
    return decision;
}
