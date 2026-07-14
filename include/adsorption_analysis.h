#ifndef TUTRAST_ADSORPTION_ANALYSIS_H
#define TUTRAST_ADSORPTION_ANALYSIS_H

#include <optional>
#include <string>
#include <vector>

enum class LoadingCorrectionModel {
    None,
    AvailableSite,
    ExponentialBarrier,
    LatticeGasMeanField,
};

enum class AdsorptionLoadingBasis {
    Absolute,
    SurfaceExcess,
    Net,
    Unknown,
};

struct AdsorptionPointInput {
    double pressure_Pa = 0.0;
    double fugacity_Pa = 0.0;
    double loading_mol_per_kg = 0.0;
    std::optional<double> loading_standard_error;
    std::optional<double> heat_kJ_per_mol;
    std::optional<double> occupancy_fraction;
};

struct AdsorptionImport {
    std::string adapter_id = "tutrast.single_component_isotherm_csv/v1";
    AdsorptionLoadingBasis loading_basis = AdsorptionLoadingBasis::Absolute;
    std::vector<AdsorptionPointInput> points;
};

struct LoadingCorrectionOptions {
    LoadingCorrectionModel model = LoadingCorrectionModel::None;
    std::optional<double> D_self_infinite_m2_per_s;
    std::optional<double> D_self_infinite_standard_error;
    std::optional<double> D_collective_m2_per_s;
    std::optional<double> D_collective_standard_error;
    double barrier_coefficient_kJ_per_mol = 0.0;
};

struct AdsorptionPointResult {
    AdsorptionPointInput input;
    std::optional<double> thermodynamic_factor;
    std::optional<double> thermodynamic_factor_standard_error;
    std::optional<double> D_self_loading_m2_per_s;
    std::optional<double> D_self_loading_standard_error;
    std::optional<double> D_collective_m2_per_s;
    std::optional<double> D_collective_standard_error;
    std::optional<double> D_transport_m2_per_s;
    std::optional<double> D_transport_standard_error;
};

struct AdsorptionAnalysisResult {
    std::string adapter_id;
    AdsorptionLoadingBasis loading_basis = AdsorptionLoadingBasis::Unknown;
    double temperature_K = 0.0;
    std::optional<double> Henry_mol_per_kg_Pa;
    std::optional<double> Henry_standard_error;
    std::vector<AdsorptionPointResult> points;
    std::vector<std::string> assumptions;
    std::vector<std::string> warnings;
};

AdsorptionImport read_single_component_isotherm_csv(const std::string& path);

AdsorptionAnalysisResult analyze_single_component_isotherm(
    const AdsorptionImport& imported,
    double temperature_K,
    const LoadingCorrectionOptions& correction = {});

std::string loading_correction_model_name(LoadingCorrectionModel model);
LoadingCorrectionModel parse_loading_correction_model(const std::string& name);
std::string adsorption_loading_basis_name(AdsorptionLoadingBasis basis);
AdsorptionLoadingBasis parse_adsorption_loading_basis(const std::string& name);

#endif
