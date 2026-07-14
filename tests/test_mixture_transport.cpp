#include "mixture_transport.h"

#include <cmath>
#include <cstdlib>
#include <optional>
#include <stdexcept>

namespace {

void require(bool condition) {
    if (!condition) std::abort();
}

MatrixWithUncertainty matrix(std::initializer_list<std::initializer_list<double>> rows) {
    MatrixWithUncertainty result;
    for (const auto& row : rows) result.values.emplace_back(row);
    result.standard_errors.assign(result.values.size(),
                                   std::vector<double>(result.values.size(), 0.0));
    return result;
}

MixtureStateInput weak_state() {
    MixtureStateInput state;
    state.temperature_K = 300.0;
    state.pressure_Pa = 1.0e5;
    state.adsorbent_bulk_density_kg_per_m3 = 1000.0;
    state.components = {
        {"A", 0.5, 0.5, 1.0, 0.01, 1.1},
        {"B", 0.5, 0.5, 1.0, 0.01, 1.1},
    };
    return state;
}

MaxwellStefanFrictionInput friction() {
    MaxwellStefanFrictionInput value;
    value.framework_D_m2_per_s = {1.0e-9, 0.5e-9};
    value.framework_D_standard_errors = {1.0e-11, 0.5e-11};
    value.exchange_D_m2_per_s = {{0.0, 2.0e-9}, {2.0e-9, 0.0}};
    value.exchange_D_standard_errors = {{0.0, 2.0e-11}, {2.0e-11, 0.0}};
    return value;
}

}  // namespace

int main() {
    MatrixWithUncertainty gamma = matrix({{1.0, 0.1}, {0.2, 1.1}});
    gamma.standard_errors = {{0.01, 0.01}, {0.01, 0.01}};
    MixtureDrivingInput driving;
    driving.mode = MixtureDrivingMode::LogLoadingGradient;
    driving.values = {-1.0, -0.5};
    MatrixWithUncertainty onsager
        = matrix({{2.0e-12, 0.1e-12}, {0.1e-12, 1.0e-12}});
    onsager.standard_errors = {{2.0e-14, 1.0e-15}, {1.0e-15, 1.0e-14}};
    const MixtureTransportResult weak = analyze_mixture_transport(
        weak_state(), gamma, friction(), driving, onsager,
        "A", "B", false);
    require(weak.component_order.size() == 2);
    require(weak.maxwell_stefan_friction_s_per_m2[0][1] < 0.0);
    require(std::abs(weak.maxwell_stefan_friction_s_per_m2[0][1]
                     - weak.maxwell_stefan_friction_s_per_m2[1][0]) < 1.0e-6);
    require(weak.flux_MS_mol_per_m2_s.size() == 2);
    require(weak.flux_MS_mol_per_m2_s[0] > 0.0);
    require(weak.flux_MS_mol_per_m2_s[1] > 0.0);
    require(weak.flux_MS_standard_error.size() == 2);
    require(weak.flux_MS_standard_error[0] > 0.0);
    require(weak.onsager_validation.symmetric);
    require(weak.onsager_validation.positive_semidefinite);
    require(weak.onsager_validation.maximum_cross_correlation_fraction < 0.2);
    require(weak.flux_Onsager_mol_per_m2_s.size() == 2);
    require(weak.flux_Onsager_standard_error.size() == 2);
    require(weak.flux_Onsager_standard_error[0] > 0.0);
    require(weak.selectivity.alpha_adsorption.has_value());
    require(weak.selectivity.alpha_flux_MS.has_value());
    require(weak.selectivity.alpha_flux_MS_standard_error.has_value());
    require(*weak.selectivity.alpha_flux_MS_standard_error > 0.0);
    require(weak.selectivity.alpha_flux_Onsager_standard_error.has_value());
    require(*weak.selectivity.alpha_flux_Onsager_standard_error > 0.0);
    require(!weak.upgrade.upgrade_required);

    MatrixWithUncertainty asymmetric = onsager;
    asymmetric.values[1][0] = -0.1e-12;
    const MixtureTransportResult invalid_onsager = analyze_mixture_transport(
        weak_state(), gamma, friction(), driving, asymmetric,
        "A", "B", false);
    require(!invalid_onsager.onsager_validation.symmetric);
    require(invalid_onsager.flux_Onsager_mol_per_m2_s.empty());

    MatrixWithUncertainty indefinite = onsager;
    indefinite.values = {{1.0e-12, 2.0e-12}, {2.0e-12, 1.0e-12}};
    const MixtureTransportResult invalid_psd = analyze_mixture_transport(
        weak_state(), gamma, friction(), driving, indefinite,
        "A", "B", false);
    require(invalid_psd.onsager_validation.symmetric);
    require(!invalid_psd.onsager_validation.positive_semidefinite);
    require(invalid_psd.flux_Onsager_mol_per_m2_s.empty());

    MixtureStateInput strong = weak_state();
    strong.components[0].adsorbed_mole_fraction = 0.2;
    strong.components[0].loading_mol_per_kg = 0.2;
    strong.components[0].pure_loading_mol_per_kg = 1.0;
    strong.components[1].adsorbed_mole_fraction = 0.8;
    strong.components[1].loading_mol_per_kg = 0.8;
    strong.components[1].pure_loading_mol_per_kg = 1.0;
    MixtureThresholds thresholds;
    thresholds.cross_friction_flux_fraction = 0.01;
    const MixtureTransportResult difficult = analyze_mixture_transport(
        strong, gamma, friction(), driving, std::nullopt,
        "A", "B", true, thresholds);
    require(difficult.maximum_competition_suppression >= 0.8 - 1.0e-12);
    require(difficult.pore_feed_composition_l1 > 0.5);
    require(difficult.upgrade.upgrade_required);
    require(difficult.upgrade.recommended_level
            == FidelityLevel::L6DirectNonequilibriumFlux);

    MaxwellStefanFrictionInput missing_exchange = friction();
    missing_exchange.exchange_D_m2_per_s[1][0] = 0.0;
    bool rejected = false;
    try {
        (void)analyze_mixture_transport(
            weak_state(), gamma, missing_exchange, driving, std::nullopt,
            "A", "B", false);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    require(rejected);
    return 0;
}
