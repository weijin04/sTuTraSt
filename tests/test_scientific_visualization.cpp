#include "scientific_visualization.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

std::string read_all(const std::filesystem::path& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("missing visualization " + path.string());
    std::ostringstream content;
    content << input.rdbuf();
    return content.str();
}

void require_svg(const std::filesystem::path& path, const std::string& marker) {
    const std::string content = read_all(path);
    require(content.find("<svg") != std::string::npos, "missing SVG root");
    require(content.find("<metadata>") != std::string::npos, "missing unit metadata");
    require(content.find(marker) != std::string::npos, "missing visualization marker");
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::runtime_error("test output directory required");
        const std::filesystem::path root = argv[1];
        std::filesystem::remove_all(root);
        std::filesystem::create_directories(root);

        write_path_visualization_svg((root / "path.svg").string(), {
            {0.0, 0.0, 0.0, 0.0, -1.0, 0.0, false},
            {1.0, 1.0, 0.5, 0.5, 2.0, 0.4, true},
            {2.0, 0.0, 1.0, 1.0, 0.0, 0.2, false}});
        require_svg(root / "path.svg", "selected TS region");

        DiffusionTensorResult diffusion;
        diffusion.tensor_m2_per_s[0][0] = 2.0e-18;
        diffusion.principal_values_m2_per_s = {2.0e-18, 1.0e-19, 0.0};
        diffusion.principal_directions = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
        diffusion.effective_dimension = 2;
        diffusion.winding_rank = 2;
        diffusion.converged = true;
        write_diffusion_visualization_svg((root / "diffusion.svg").string(), diffusion);
        require_svg(root / "diffusion.svg", "D_self_infinite");

        KmcValidationResult kmc;
        kmc.tensor_m2_per_s.value[0][0] = 2.1e-18;
        kmc.tensor_m2_per_s.confidence_low[0][0] = 1.8e-18;
        kmc.tensor_m2_per_s.confidence_high[0][0] = 2.4e-18;
        kmc.total_msd_fit_r_squared = 0.999;
        kmc.completed_runs = 128;
        kmc.converged = true;
        write_kmc_uncertainty_visualization_svg(
            (root / "uncertainty.svg").string(), diffusion, kmc);
        require_svg(root / "uncertainty.svg", "95% confidence");

        MixtureTransportResult mixture;
        mixture.component_order = {"A&B", "B"};
        mixture.flux_MS_mol_per_m2_s = {2.0, 1.0};
        mixture.flux_framework_only_mol_per_m2_s = {1.8, 1.1};
        mixture.flux_MS_standard_error = {0.1, 0.1};
        mixture.selectivity.alpha_flux_MS = 2.0;
        mixture.selectivity.sign_stability = "stable";
        write_mixture_separation_visualization_svg(
            (root / "mixture.svg").string(), mixture);
        require_svg(root / "mixture.svg", "A&amp;B");

        DirectTransportResult direct;
        direct.component_order = {"A", "B"};
        direct.report_condition_index = 0;
        NemdConditionAggregate condition;
        condition.flux_mol_per_m2_s = {2.0, 1.0};
        condition.flux_ci95_lower = {1.8, 0.8};
        condition.flux_ci95_upper = {2.2, 1.2};
        direct.conditions.push_back(condition);
        direct.D_transport_m2_per_s = DirectMatrix{{1.0, 0.2}, {0.1, 0.8}};
        direct.alpha_flux = 2.0;
        direct.status = "converged";
        write_direct_transport_visualization_svg((root / "direct.svg").string(), direct);
        require_svg(root / "direct.svg", "D_transport matrix");

        UpgradeDecision upgrade;
        upgrade.current_level = FidelityLevel::L4MixtureTransport;
        upgrade.recommended_level = FidelityLevel::L6DirectNonequilibriumFlux;
        upgrade.upgrade_required = true;
        upgrade.triggered_rules = {"cross < decision threshold"};
        upgrade.incremental_cost_category = "high";
        upgrade.expected_resolution = "direct flux";
        write_upgrade_visualization_svg((root / "upgrade.svg").string(), upgrade);
        require_svg(root / "upgrade.svg", "cross &lt; decision threshold");
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
