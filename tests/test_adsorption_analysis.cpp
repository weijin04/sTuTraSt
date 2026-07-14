#include "adsorption_analysis.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>

namespace {

void require(bool condition) {
    if (!condition) std::abort();
}

bool near(double left, double right, double relative = 1.0e-10) {
    return std::abs(left - right)
        <= relative * std::max({1.0e-300, std::abs(left), std::abs(right)});
}

}  // namespace

int main(int argc, char** argv) {
    require(argc == 2);
    const AdsorptionImport imported = read_single_component_isotherm_csv(argv[1]);
    require(imported.points.size() == 4);
    require(imported.adapter_id == "tutrast.single_component_isotherm_csv/v1");

    LoadingCorrectionOptions options;
    options.model = LoadingCorrectionModel::AvailableSite;
    options.D_self_infinite_m2_per_s = 1.0e-9;
    options.D_self_infinite_standard_error = 1.0e-11;
    options.D_collective_m2_per_s = 2.0e-9;
    options.D_collective_standard_error = 2.0e-11;
    const AdsorptionAnalysisResult result =
        analyze_single_component_isotherm(imported, 300.0, options);
    require(result.Henry_mol_per_kg_Pa.has_value());
    require(near(*result.Henry_mol_per_kg_Pa, 9.900990099009901e-5));
    require(result.points.size() == 4);
    for (const auto& point : result.points) {
        require(point.thermodynamic_factor.has_value());
        require(*point.thermodynamic_factor > 1.0);
        require(point.D_self_loading_m2_per_s.has_value());
        require(point.D_collective_m2_per_s.has_value());
        require(point.D_collective_standard_error.has_value());
        require(point.D_transport_m2_per_s.has_value());
        require(near(*point.D_transport_m2_per_s,
                     *point.thermodynamic_factor * 2.0e-9));
    }
    require(near(*result.points[2].D_self_loading_m2_per_s, 5.0e-10));

    LoadingCorrectionOptions barrier = options;
    barrier.model = LoadingCorrectionModel::ExponentialBarrier;
    barrier.barrier_coefficient_kJ_per_mol = 2.0;
    const auto barrier_result = analyze_single_component_isotherm(imported, 300.0, barrier);
    require(*barrier_result.points.back().D_self_loading_m2_per_s
            < *result.points.front().D_self_loading_m2_per_s);

    LoadingCorrectionOptions lattice_gas = barrier;
    lattice_gas.model = LoadingCorrectionModel::LatticeGasMeanField;
    const auto lattice_result = analyze_single_component_isotherm(
        imported, 300.0, lattice_gas);
    require(*lattice_result.points[2].D_self_loading_m2_per_s
            < *barrier_result.points[2].D_self_loading_m2_per_s);
    require(near(*lattice_result.points[2].D_self_loading_m2_per_s,
                 0.5 * *barrier_result.points[2].D_self_loading_m2_per_s));

    LoadingCorrectionOptions self_only;
    self_only.model = LoadingCorrectionModel::AvailableSite;
    self_only.D_self_infinite_m2_per_s = 1.0e-9;
    const auto self_only_result =
        analyze_single_component_isotherm(imported, 300.0, self_only);
    require(self_only_result.points[1].D_self_loading_m2_per_s.has_value());
    require(!self_only_result.points[1].D_collective_m2_per_s.has_value());
    require(!self_only_result.points[1].D_transport_m2_per_s.has_value());

    AdsorptionImport invalid = imported;
    invalid.points[2].pressure_Pa = invalid.points[1].pressure_Pa;
    bool rejected = false;
    try {
        (void)analyze_single_component_isotherm(invalid, 300.0, options);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    require(rejected);

    LoadingCorrectionOptions missing;
    missing.model = LoadingCorrectionModel::AvailableSite;
    rejected = false;
    try {
        (void)analyze_single_component_isotherm(imported, 300.0, missing);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    require(rejected);
    return 0;
}
