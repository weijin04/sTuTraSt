#include "adsorption_analysis.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>

namespace {

void require(bool condition) {
    if (!condition) std::abort();
}

bool contains(const std::vector<std::string>& values, const std::string& target) {
    return std::find(values.begin(), values.end(), target) != values.end();
}

double nist_reference(double pressure_MPa) {
    constexpr double a = 4.2040;
    constexpr double b = 0.0818;
    constexpr double c = -0.0132;
    constexpr double d = 1.4400;
    constexpr double e = 1.0700;
    const double numerator = a * pressure_MPa
                           + b * pressure_MPa * pressure_MPa
                           + c * pressure_MPa * pressure_MPa * pressure_MPa;
    return numerator / std::pow(e + std::pow(pressure_MPa, d), 1.0 / d);
}

}  // namespace

int main(int argc, char** argv) {
    require(argc == 2);
    AdsorptionImport imported = read_single_component_isotherm_csv(argv[1]);
    imported.loading_basis = AdsorptionLoadingBasis::SurfaceExcess;
    require(imported.points.size() == 11);
    double maximum_error = 0.0;
    for (const auto& point : imported.points) {
        const double expected = nist_reference(point.pressure_Pa / 1.0e6);
        maximum_error = std::max(maximum_error,
                                 std::abs(point.loading_mol_per_kg - expected));
    }
    require(maximum_error < 2.0e-15);

    const AdsorptionAnalysisResult result =
        analyze_single_component_isotherm(imported, 298.15);
    require(result.loading_basis == AdsorptionLoadingBasis::SurfaceExcess);
    require(contains(result.warnings, "loading_decreases_with_pressure"));
    require(contains(result.warnings,
                     "thermodynamic_factor_requires_absolute_loading_or_an_explicit_conversion"));
    require(contains(result.warnings,
                     "Henry_coefficient_requires_absolute_loading_or_an_explicit_conversion"));
    require(!result.Henry_mol_per_kg_Pa.has_value());
    for (const auto& point : result.points) {
        require(!point.thermodynamic_factor.has_value());
        require(!point.D_transport_m2_per_s.has_value());
    }
    return 0;
}
