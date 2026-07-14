#include "convergence_command.h"

#include "convergence_analysis.h"

#include <cmath>
#include <filesystem>
#include <ostream>
#include <stdexcept>
#include <string>

namespace {

double number(const std::string& text, const std::string& option) {
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value) || value < 0.0) {
        throw std::invalid_argument(option + " requires a nonnegative finite number");
    }
    return value;
}

struct Options {
    std::string manifest;
    std::string output_prefix = "convergence";
    ConvergenceThresholds thresholds;
};

Options parse_options(int argc, char** argv) {
    Options options;
    for (int index = 2; index < argc; ++index) {
        const std::string option = argv[index];
        auto value = [&]() -> std::string {
            if (++index >= argc) throw std::invalid_argument(option + " requires a value");
            return argv[index];
        };
        if (option == "--manifest") options.manifest = value();
        else if (option == "--output-prefix") options.output_prefix = value();
        else if (option == "--BT-abs-tol") {
            options.thresholds.breakthrough_absolute_kjmol = number(value(), option);
        } else if (option == "--barrier-abs-tol") {
            options.thresholds.barrier_absolute_kjmol = number(value(), option);
        } else if (option == "--rate-relative-tol") {
            options.thresholds.rate_relative = number(value(), option);
        } else if (option == "--diffusion-relative-tol") {
            options.thresholds.diffusion_tensor_relative = number(value(), option);
        } else {
            throw std::invalid_argument("unknown convergence option: " + option);
        }
    }
    if (options.manifest.empty() || options.output_prefix.empty()) {
        throw std::invalid_argument("convergence requires --manifest and nonempty --output-prefix");
    }
    return options;
}

}  // namespace

int run_convergence_command(int argc, char** argv,
                            std::ostream& out, std::ostream& err) {
    try {
        const Options options = parse_options(argc, argv);
        const std::filesystem::path parent
            = std::filesystem::path(options.output_prefix).parent_path();
        if (!parent.empty()) std::filesystem::create_directories(parent);
        ConvergenceResult result = analyze_convergence(
            read_convergence_manifest(options.manifest), options.thresholds);
        write_convergence_outputs(
            options.output_prefix, options.manifest, result, options.thresholds);
        out << "Convergence samples=" << result.samples.size()
            << ", probes=" << result.probes.size()
            << ", all_converged=" << (result.all_converged ? "true" : "false")
            << ", Kr/Xe_sign=" << result.sign_stability_Kr_vs_Xe << '\n';
        for (const auto& probe : result.probes) {
            for (const std::string& warning : probe.warnings) {
                out << "Warning: probe=" << probe.probe << ' ' << warning << '\n';
            }
        }
        return 0;
    } catch (const std::exception& error) {
        err << "Error: " << error.what() << '\n';
        return 2;
    }
}
