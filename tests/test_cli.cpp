#include "cli.h"
#include "legacy_analyze.h"

#include <cstdlib>
#include <initializer_list>
#include <sstream>
#include <string>
#include <vector>

int run_legacy_analyze() {
    return 37;
}

int run_legacy_analyze(const std::string& path) {
    return path.empty() ? 37 : 36;
}

int run_legacy_analyze(const LegacyAnalyzeOptions& options) {
    if (options.transmission_coefficient != 0.5) return 49;
    if (!options.basin_labels_path.empty() && !options.network_output_prefix.empty()) return 35;
    if (!options.network_output_prefix.empty()) return 34;
    return options.basin_labels_path.empty() ? 37 : 36;
}

int run_diffusion_command(int, char**, std::ostream&, std::ostream&) {
    return 38;
}

int run_path_command(int argc, char**, std::ostream&, std::ostream& err) {
    if (argc == 2) {
        err << "Error: missing path inputs. No files were written.\n";
        return 2;
    }
    return 39;
}

int run_pes_grid_command(int, char**, std::ostream&, std::ostream&) {
    return 48;
}

int run_ensemble_command(int, char**, std::ostream&, std::ostream&) {
    return 40;
}

int run_convergence_command(int, char**, std::ostream&, std::ostream&) {
    return 41;
}

int run_probe_comparison_command(int, char**, std::ostream&, std::ostream&) {
    return 42;
}

int run_adsorption_command(int, char**, std::ostream&, std::ostream&) {
    return 43;
}

int run_adsorption_batch_command(int, char**, std::ostream&, std::ostream&) {
    return 44;
}

int run_mixture_command(int, char**, std::ostream&, std::ostream&) {
    return 45;
}

int run_direct_transport_command(int, char**, std::ostream&, std::ostream&) {
    return 46;
}

int run_workflow_command(int, char**, std::ostream&, std::ostream&) {
    return 47;
}

namespace {

void require(bool condition) {
    if (!condition) {
        std::abort();
    }
}

int dispatch(std::initializer_list<const char*> arguments,
             std::string& standard_output,
             std::string& standard_error) {
    std::vector<char*> argv;
    argv.reserve(arguments.size());
    for (const char* argument : arguments) {
        argv.push_back(const_cast<char*>(argument));
    }
    std::ostringstream out;
    std::ostringstream err;
    const int status = dispatch_command_line(
        static_cast<int>(argv.size()), argv.data(), out, err);
    standard_output = out.str();
    standard_error = err.str();
    return status;
}

}  // namespace

int main() {
    std::string out;
    std::string err;

    require(dispatch({"tutrast"}, out, err) == 37);
    require(out.empty());
    require(err.empty());

    require(dispatch({"tutrast", "mixture", "--help"}, out, err) == 0);
    require(out.find("--thermodynamic-factor") != std::string::npos);
    require(out.find("--cross-friction-threshold") != std::string::npos);
    require(err.empty());

    require(dispatch({"tutrast", "direct-transport", "--help"}, out, err) == 0);
    require(out.find("--maximum-conservation-residual") != std::string::npos);
    require(out.find("--minimum-linear-r2") != std::string::npos);
    require(err.empty());

    require(dispatch({"tutrast", "workflow", "--help"}, out, err) == 0);
    require(out.find("--cache-dir") != std::string::npos);
    require(out.find("--fail-fast") != std::string::npos);
    require(err.empty());

    require(dispatch({"tutrast", "adsorption-batch", "--help"}, out, err) == 0);
    require(out.find("--manifest") != std::string::npos);
    require(err.empty());

    require(dispatch({"tutrast", "analyze", "--export-basin-labels", "labels.csv"},
                     out, err) == 36);
    require(out.empty());
    require(err.empty());

    require(dispatch({"tutrast", "analyze", "--export-network-prefix", "network"},
                     out, err) == 34);
    require(out.empty());
    require(err.empty());

    require(dispatch({"tutrast", "analyze", "--export-network-prefix", "network",
                      "--export-basin-labels", "labels.csv"}, out, err) == 35);
    require(out.empty());
    require(err.empty());

    require(dispatch({"tutrast", "analyze", "--transmission-coefficient", "0.217"},
                     out, err) == 49);
    require(out.empty());
    require(err.empty());

    require(dispatch({"tutrast", "analyze", "--transmission-coefficient", "0"},
                     out, err) == 2);
    require(err.find("finite value in (0, 1]") != std::string::npos);

    require(dispatch({"tutrast", "analyze", "--transmission-coefficient", "nan"},
                     out, err) == 2);

    require(dispatch({"tutrast", "--help"}, out, err) == 0);
    require(out.find("tutrast path") != std::string::npos);
    require(err.empty());

    require(dispatch({"tutrast", "path", "--help"}, out, err) == 0);
    require(out.find("--hard-mask-energy") != std::string::npos);
    require(out.find("--path-lambda") != std::string::npos);
    require(err.empty());

    require(dispatch({"tutrast", "pes-grid", "--help"}, out, err) == 0);
    require(out.find("UFF+Greathouse") != std::string::npos);
    require(out.find("--cell_preexpand") != std::string::npos);
    require(err.empty());

    require(dispatch({"tutrast", "pes-grid", "framework.cif", "Kr.cube"},
                     out, err) == 48);

    require(dispatch({"tutrast", "ensemble", "--help"}, out, err) == 0);
    require(out.find("--normalize-weights") != std::string::npos);
    require(err.empty());

    require(dispatch({"tutrast", "convergence", "--help"}, out, err) == 0);
    require(out.find("--barrier-abs-tol") != std::string::npos);
    require(err.empty());

    require(dispatch({"tutrast", "compare-probes", "--help"}, out, err) == 0);
    require(out.find("--kr-path") != std::string::npos);
    require(err.empty());

    require(dispatch({"tutrast", "adsorption", "--help"}, out, err) == 0);
    require(out.find("--loading-model") != std::string::npos);
    require(out.find("--D-collective") != std::string::npos);
    require(err.empty());

    require(dispatch({"tutrast", "unknown"}, out, err) == 2);
    require(out.empty());
    require(err.find("unknown command") != std::string::npos);

    require(dispatch({"tutrast", "path"}, out, err) == 2);
    require(out.empty());
    require(err.find("No files were written") != std::string::npos);

    return 0;
}
