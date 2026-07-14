#include "convergence_analysis.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {

void require(bool condition) {
    if (!condition) std::abort();
}

ConvergenceSample sample(const std::string& setting,
                         const std::string& probe,
                         double barrier,
                         double rate,
                         double diffusion) {
    ConvergenceSample value;
    value.setting_id = setting;
    value.probe = probe;
    value.grid_spacing_angstrom = setting == "fine" ? 0.1 : 0.2;
    value.energy_step_kjmol = 0.01;
    value.energy_cutoff_kjmol = 50.0;
    value.neighbors = 26;
    value.smoothing_tolerance_kjmol = 0.1;
    value.interpolation_method = "trilinear";
    value.potential_model_version = "pes-v1";
    value.breakthrough_energy_kjmol = barrier - 0.5;
    value.barrier_kjmol = barrier;
    value.rate_per_s = rate;
    for (int axis = 0; axis < 3; ++axis) {
        value.diffusion_tensor_m2_per_s[axis][axis] = diffusion;
    }
    value.path_topology_id = "channel-a";
    value.force_field_id = "UFF+Greathouse/uff-greathouse-v1";
    value.charge_version = "q-v1";
    return value;
}

}  // namespace

int main(int argc, char** argv) {
    require(argc == 2);
    ConvergenceThresholds thresholds;
    thresholds.breakthrough_absolute_kjmol = 0.2;
    thresholds.barrier_absolute_kjmol = 0.2;
    thresholds.rate_relative = 0.1;
    thresholds.diffusion_tensor_relative = 0.1;
    std::vector<ConvergenceSample> samples = {
        sample("coarse", "Kr", 5.0, 100.0, 2.0e-12),
        sample("fine", "Kr", 5.1, 102.0, 2.05e-12),
        sample("coarse", "Xe", 6.0, 50.0, 1.0e-12),
        sample("fine", "Xe", 6.1, 49.0, 1.02e-12),
    };
    const ConvergenceResult stable = analyze_convergence(samples, thresholds);
    require(stable.probes.size() == 2);
    require(stable.all_converged);
    require(stable.sign_stability_Kr_vs_Xe == "stable");
    require(stable.paired_Kr_Xe_settings == 2);

    samples[1].diffusion_tensor_m2_per_s[0][0] = 0.5e-12;
    samples[1].diffusion_tensor_m2_per_s[1][1] = 0.5e-12;
    samples[1].diffusion_tensor_m2_per_s[2][2] = 0.5e-12;
    const ConvergenceResult sensitive = analyze_convergence(samples, thresholds);
    require(!sensitive.all_converged);
    require(sensitive.sign_stability_Kr_vs_Xe == "parameter_sensitive");
    samples[1].charge_version = "q-v2";
    samples[3].charge_version = "q-v2";
    const ConvergenceResult model_dependent = analyze_convergence(samples, thresholds);
    require(model_dependent.sign_stability_Kr_vs_Xe == "model_dependent");

    const std::filesystem::path root(argv[1]);
    std::filesystem::remove_all(root);
    std::filesystem::create_directories(root);
    const std::filesystem::path manifest = root / "manifest.csv";
    std::ofstream file(manifest);
    file << "setting_id,probe,grid_spacing_angstrom,energy_step_kjmol,energy_cutoff_kjmol,"
            "neighbors,smooth_tolerance_kjmol,interpolation_method,potential_model_version,"
            "BT_kjmol,barrier_kjmol,rate_per_s,"
            "D_xx,D_xy,D_xz,D_yx,D_yy,D_yz,D_zx,D_zy,D_zz,path_topology_id,"
            "force_field_id,charge_version\n"
         << "coarse,Kr,0.2,0.01,50,26,0.1,trilinear,pes-v1,4.5,5,100,2e-12,0,0,0,2e-12,0,0,0,2e-12,"
            "channel-a,UFF+Greathouse/uff-greathouse-v1,q-v1\n"
         << "fine,Kr,0.1,0.01,50,26,0.1,trilinear,pes-v1,4.6,5.1,102,2.05e-12,0,0,0,2.05e-12,0,0,0,"
            "2.05e-12,channel-a,UFF+Greathouse/uff-greathouse-v1,q-v1\n";
    file.close();
    const std::vector<ConvergenceSample> parsed = read_convergence_manifest(manifest.string());
    require(parsed.size() == 2);
    const ConvergenceResult parsed_result = analyze_convergence(parsed, thresholds);
    const std::string prefix = (root / "result").string();
    write_convergence_outputs(prefix, manifest.string(), parsed_result, thresholds);
    require(std::filesystem::exists(prefix + "_convergence_report.json"));
    require(std::filesystem::exists(prefix + "_convergence_samples.csv"));
    return 0;
}
