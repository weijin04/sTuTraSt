#include "direct_transport.h"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

namespace {

void require_impl(bool condition, int line) {
    if (!condition) {
        std::cerr << "direct transport test failed at line " << line << '\n';
        std::exit(1);
    }
}

#define require(condition) require_impl((condition), __LINE__)

std::vector<NemdRunInput> make_runs(bool nonsteady_report = false) {
    const DirectMatrix transport = {{1.0e-10, 2.0e-11},
                                    {1.0e-11, 8.0e-11}};
    std::vector<NemdRunInput> runs;
    for (const std::string drive : {"drive_A", "drive_B"}) {
        for (double scale : {1.0, 2.0}) {
            for (double length : {20.0, 40.0}) {
                for (int repeat = 0; repeat < 2; ++repeat) {
                    NemdRunInput run;
                    run.run_id = drive + "_s" + std::to_string(static_cast<int>(scale))
                               + "_l" + std::to_string(static_cast<int>(length))
                               + "_r" + std::to_string(repeat);
                    run.drive_id = drive;
                    run.drive_scale = scale;
                    run.system_length_angstrom = length;
                    run.membrane_thickness_angstrom = 100.0;
                    run.report_condition = drive == "drive_A" && scale == 1.0
                                        && length == 40.0;
                    run.framework_mode = "rigid";
                    run.seed = 1000 + runs.size();
                    std::vector<double> gradient = drive == "drive_A"
                        ? std::vector<double>{-1000.0 * scale, -100.0 * scale}
                        : std::vector<double>{-200.0 * scale, -1000.0 * scale};
                    std::vector<double> flux(2, 0.0);
                    for (std::size_t row = 0; row < 2; ++row) {
                        for (std::size_t column = 0; column < 2; ++column) {
                            flux[row] -= transport[row][column] * gradient[column];
                        }
                    }
                    const double repeat_factor = repeat == 0 ? 0.99 : 1.01;
                    for (int frame = 0; frame < 20; ++frame) {
                        for (std::size_t component = 0; component < 2; ++component) {
                            double value = flux[component] * repeat_factor;
                            if (nonsteady_report && run.report_condition && repeat == 0
                                && frame >= 10) {
                                value *= 1.0 + 0.03 * (frame - 10);
                            }
                            const double feed_concentration = 1000.0;
                            const double thickness_m = run.membrane_thickness_angstrom * 1.0e-10;
                            run.samples.push_back({
                                static_cast<double>(frame),
                                component == 0 ? "A" : "B",
                                value, value,
                                feed_concentration,
                                feed_concentration + gradient[component] * thickness_m,
                                1.0e-18 * (component + 1)});
                        }
                    }
                    runs.push_back(run);
                }
            }
        }
    }
    return runs;
}

}  // namespace

int main() {
    const DirectTransportResult result = analyze_nemd_runs(
        make_runs(), {"A", "B"}, {0.5, 0.5}, "A", "B");
    require(result.status == "converged");
    require(result.runs.size() == 16);
    require(result.conditions.size() == 8);
    require(result.validation.linear_response_checked);
    require(result.validation.linear_response_passed);
    require(result.validation.minimum_linear_response_r_squared > 0.999999);
    require(result.validation.finite_size_checked);
    require(result.validation.finite_size_passed);
    require(result.validation.maximum_finite_size_relative_difference < 1.0e-12);
    require(result.alpha_flux.has_value());
    require(result.alpha_flux_standard_error.has_value());
    require(*result.alpha_flux_standard_error > 0.0);
    require(result.alpha_flux_ci95_lower.has_value());
    require(result.alpha_flux_ci95_upper.has_value());
    require(*result.alpha_flux_ci95_lower < *result.alpha_flux);
    require(*result.alpha_flux_ci95_upper > *result.alpha_flux);
    require(std::abs(*result.alpha_flux - 5.666666666666667) < 1.0e-10);
    require(result.D_transport_m2_per_s.has_value());
    require(std::abs((*result.D_transport_m2_per_s)[0][0] - 1.0e-10) < 1.0e-16);
    require(std::abs((*result.D_transport_m2_per_s)[0][1] - 2.0e-11) < 1.0e-16);
    require(std::abs((*result.D_transport_m2_per_s)[1][0] - 1.0e-11) < 1.0e-16);
    require(std::abs((*result.D_transport_m2_per_s)[1][1] - 8.0e-11) < 1.0e-16);

    const DirectTransportResult nonsteady = analyze_nemd_runs(
        make_runs(true), {"A", "B"}, {0.5, 0.5}, "A", "B");
    require(nonsteady.status == "unconverged");
    require(!nonsteady.alpha_flux.has_value());

    std::vector<NemdRunInput> nonconservative_runs = make_runs();
    for (auto& run : nonconservative_runs) {
        if (!run.report_condition) continue;
        for (auto& sample : run.samples) sample.flux_feed_mol_per_m2_s *= 1.20;
    }
    const DirectTransportResult nonconservative = analyze_nemd_runs(
        nonconservative_runs, {"A", "B"}, {0.5, 0.5}, "A", "B");
    require(nonconservative.status == "unconverged");
    require(!nonconservative.alpha_flux.has_value());

    std::vector<NemdRunInput> nonlinear_runs = make_runs();
    for (auto& run : nonlinear_runs) {
        if (run.drive_scale != 2.0) continue;
        for (auto& sample : run.samples) {
            sample.flux_feed_mol_per_m2_s *= 0.40;
            sample.flux_permeate_mol_per_m2_s *= 0.40;
        }
    }
    const DirectTransportResult nonlinear = analyze_nemd_runs(
        nonlinear_runs, {"A", "B"}, {0.5, 0.5}, "A", "B");
    require(!nonlinear.validation.linear_response_passed);
    require(nonlinear.status == "unconverged");

    std::vector<NemdRunInput> finite_size_runs = make_runs();
    for (auto& run : finite_size_runs) {
        if (run.system_length_angstrom != 20.0) continue;
        for (auto& sample : run.samples) {
            sample.flux_feed_mol_per_m2_s *= 0.70;
            sample.flux_permeate_mol_per_m2_s *= 0.70;
        }
    }
    const DirectTransportResult finite_size = analyze_nemd_runs(
        finite_size_runs, {"A", "B"}, {0.5, 0.5}, "A", "B");
    require(!finite_size.validation.finite_size_passed);
    require(finite_size.status == "unconverged");
    return 0;
}
