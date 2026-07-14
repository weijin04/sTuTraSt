#include "platform_schema.h"
#include "upgrade_policy.h"

#include <cstdlib>
#include <string>
#include <type_traits>

namespace {

void require(bool condition) {
    if (!condition) {
        std::abort();
    }
}

}  // namespace

int main() {
    static_assert(!std::is_same<InfiniteSelfDiffusionResult,
                                TransportDiffusionResult>::value,
                  "self and transport diffusion must remain distinct types");
    static_assert(!std::is_same<LoadingSelfDiffusionResult,
                                CollectiveDiffusionResult>::value,
                  "loading self and collective diffusion must remain distinct types");

    const ForceFieldIdentity force_field = uff_greathouse_force_field();
    require(force_field.force_field_id == "UFF+Greathouse");
    require(force_field.framework_overrides.size() == 2);
    require(force_field.framework_overrides[0].atom_type == "O_carb");
    require(force_field.framework_overrides[0].epsilon_over_k_K == 70.5);
    require(force_field.framework_overrides[0].sigma_angstrom == 3.11);
    require(force_field.framework_overrides[1].atom_type == "C");
    require(force_field.framework_overrides[1].epsilon_over_k_K == 47.0);
    require(force_field.framework_overrides[1].sigma_angstrom == 3.74);
    require(force_field.charge_version
            == "not_applicable-neutral-noble-gas-probe");
    require(force_field.electrostatics_method
            == "not_included-lennard-jones-grid-only");

    const auto missing = AvailableValue<double>::not_computed("GCMC not run");
    require(missing.valid());
    require(!missing.value.has_value());
    const auto zero = AvailableValue<double>::computed(0.0);
    require(zero.valid());
    require(zero.value.has_value() && *zero.value == 0.0);
    AvailableValue<double> invalid;
    invalid.status = AvailabilityStatus::Failed;
    invalid.reason.clear();
    require(!invalid.valid());
    const std::vector<AvailableValue<double>> availability_cases = {
        AvailableValue<double>::computed(1.25),
        AvailableValue<double>::not_computed("not requested"),
        AvailableValue<double>::not_applicable("wrong regime"),
        AvailableValue<double>::failed("solver \"failed\"\nwith detail"),
    };
    for (const auto& availability : availability_cases) {
        const AvailableValue<double> decoded = parse_available_double(
            serialize_available_double(availability));
        require(decoded.status == availability.status);
        require(decoded.value == availability.value);
        require(decoded.reason == availability.reason);
    }

    ResultKey key;
    key.structure_id = "MIP-203";
    key.gas_or_mixture_id = "Kr";
    key.conformer_id = "rigid-000";
    key.method_id = "periodic_markov_cell_problem";
    key.condition.temperature_K = 298.0;
    std::string error;
    require(validate_result_key(key, error));
    key.condition.feed_mole_fractions = {0.7, 0.4};
    require(!validate_result_key(key, error));
    require(error.find("sum to one") != std::string::npos);

    UpgradeSignals rigid;
    const UpgradeDecision no_upgrade = evaluate_upgrade(
        FidelityLevel::L1RigidInfiniteDilution, rigid);
    require(!no_upgrade.upgrade_required);

    UpgradeSignals flexible;
    flexible.conformer_sign_flip = true;
    const UpgradeDecision flexible_upgrade = evaluate_upgrade(
        FidelityLevel::L1RigidInfiniteDilution, flexible);
    require(flexible_upgrade.upgrade_required);
    require(flexible_upgrade.recommended_level == FidelityLevel::L2FlexibleEnsemble);

    UpgradeSignals mixture;
    mixture.occupancy_fraction = 0.8;
    mixture.strong_adsorption_competition = true;
    mixture.pore_composition_differs_from_feed = true;
    const UpgradeDecision direct_upgrade = evaluate_upgrade(
        FidelityLevel::L1RigidInfiniteDilution, mixture);
    require(direct_upgrade.recommended_level == FidelityLevel::L6DirectNonequilibriumFlux);
    require(direct_upgrade.incremental_cost_category == "high");

    UpgradeSignals refine;
    refine.grid_not_converged = true;
    const UpgradeDecision refinement = evaluate_upgrade(
        FidelityLevel::L1RigidInfiniteDilution, refine);
    require(!refinement.upgrade_required);
    require(refinement.same_level_refinement_required);

    return 0;
}
