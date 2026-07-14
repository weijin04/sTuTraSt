#include "cli.h"

#include "legacy_analyze.h"
#include "diffusion_command.h"
#include "ensemble_command.h"
#include "path_command.h"
#include "pes_grid_command.h"
#include "convergence_command.h"
#include "probe_comparison_command.h"
#include "adsorption_command.h"
#include "adsorption_batch_command.h"
#include "mixture_command.h"
#include "direct_transport_command.h"
#include "workflow_command.h"

#include <ostream>
#include <cmath>
#include <exception>
#include <string>
#include <string_view>

namespace {

constexpr std::string_view kVersion = "2.0.0-dev";

void print_global_help(std::ostream& out) {
    out << "sTuTraSt " << kVersion << "\n"
        << "Usage:\n"
        << "  tutrast                         Run the legacy analysis workflow\n"
        << "  tutrast analyze                 Run the legacy analysis workflow\n"
        << "  tutrast pes-grid [options]      Generate a UFF+Greathouse potential grid\n"
        << "  tutrast path [options]          Extract periodic curved paths\n"
        << "  tutrast diffusion [options]     Solve a periodic Markov network\n"
        << "  tutrast ensemble [options]      Analyze flexible conformers\n"
        << "  tutrast convergence [options]   Aggregate numerical convergence\n\n"
        << "  tutrast compare-probes [options] Compare independent Kr/Xe paths\n\n"
        << "  tutrast adsorption [options]     Import a single-component isotherm\n\n"
        << "  tutrast adsorption-batch [options] Run temperature/pressure/loading scans\n\n"
        << "  tutrast mixture [options]        Solve mixture MS/Onsager transport\n\n"
        << "  tutrast direct-transport [options] Import and validate NEMD time series\n\n"
        << "  tutrast workflow [options]       Run cached multi-stage manifests\n\n"
        << "Commands:\n"
        << "  analyze      Basin, transition-state, tunnel, rate and legacy kMC analysis\n"
        << "  pes-grid     CIF-to-cube UFF+Greathouse potential generation\n"
        << "  path         TS-constrained periodic minimax path extraction\n"
        << "  diffusion    Deterministic diffusion tensor and optional kMC validation\n"
        << "  ensemble     Independent conformer analysis and switching limits\n"
        << "  convergence  Multi-setting barrier/rate/tensor convergence audit\n\n"
        << "  compare-probes  Kr/Xe path topology and barrier comparison\n\n"
        << "  adsorption   Isotherm, thermodynamic factor, and loading corrections\n\n"
        << "  adsorption-batch  Failure-isolated single-component scan manifest\n\n"
        << "  mixture      Mixture GCMC state, cross friction, flux, and selectivity\n\n"
        << "  direct-transport  Repeated-run NEMD flux and transport matrix\n\n"
        << "  workflow      Failure-isolated cached multi-fidelity task manifest\n\n"
        << "Run 'tutrast <command> --help' for command-specific options.\n";
}

void print_analyze_help(std::ostream& out) {
    out << "Usage: tutrast analyze [options]\n\n"
        << "  --export-basin-labels <basin_labels.csv>\n"
        << "  --export-network-prefix <path>   Export a normalized network per temperature\n"
        << "  --transmission-coefficient <0..1> Default: historical 0.5\n\n"
        << "Runs the compatibility analysis using input.param and grid.cube in the\n"
        << "current directory. Optional V2 sidecars do not alter legacy files.\n";
}

void print_path_help(std::ostream& out) {
    out << "Usage: tutrast path [options]\n\n"
        << "Required input selectors:\n"
        << "  --grid <grid.cube>\n"
        << "  --basis <basis.dat>\n"
        << "  --ts <TS_data.out>\n"
        << "  --processes <processes_T.dat>\n"
        << "  --basin-labels <basin_labels.csv> Optional ordered-region audit sidecar\n"
        << "  --ts-group <id> | --from-basin <id> --to-basin <id> | --all-processes\n\n"
        << "Search and validation:\n"
        << "  --neighbors <6|18|26>            Default: 26\n"
        << "  --metric <minimax|lexicographic> Default: minimax\n"
        << "  --bidirectional                    Join two basin-to-TS searches at one TS voxel\n"
        << "  --edge-cache <none|all>           Reuse validated implicit edges; default: none\n"
        << "  --k-paths <1..64>                 Distinct validated paths; default: 1\n"
        << "  --energy-cutoff <value>\n"
        << "  --hard-mask-energy <value>\n"
        << "  --edge-sampling-spacing <angstrom>\n"
        << "  --energy-unit <kJ/mol|kcal/mol|Ry|eV|Hartree|K>\n"
        << "  --index-origin <0|1>              Default: 0 (current C++ outputs)\n"
        << "  --force-field-id <id>             Default: UFF+Greathouse/uff-greathouse-v1\n"
        << "  --charge-version <id>             Default: neutral noble-gas, not applicable\n"
        << "  --electrostatics-method <id>      Default: LJ-only neutral noble-gas grid\n"
        << "  --coarse-factor <1..64>          Default: 1 (disabled)\n"
        << "  --refine-radius <angstrom>       Default: auto from factor/voxel\n"
        << "  --smooth <none|energy-aware-spline>\n"
        << "  --smooth-tolerance <kJ/mol>\n"
        << "  --frames <20..200>                 Default: 32; may grow for path safety\n\n"
        << "Framework-aware export:\n"
        << "  --framework <framework.cif>\n"
        << "  --probe <Xe|Kr|custom>\n"
        << "  --probe-label <string>\n"
        << "  --align-selection <file-or-indices>\n"
        << "  --displace-selection <file-or-indices>\n"
        << "  --path-lambda <inverse-angstrom-squared>  Default: 500\n"
        << "  --z-upper <angstrom-squared>             Default: auto\n"
        << "  --output-prefix <path>\n";
}

void print_pes_grid_help(std::ostream& out) {
    out << "Usage: tutrast pes-grid <structure.cif> <output.cube> [options]\n\n"
        << "  --probe <Kr|Xe|custom-label>     Probe must exist in force-field files\n"
        << "  --spacing <angstrom>             Default: 0.15\n"
        << "  --cutoff <angstrom>              Default: 12.8\n"
        << "  --n_jobs <integer>               OpenMP threads; default: 4\n"
        << "  --chunk_size <integer>           Retained adapter metadata\n"
        << "  --cell_preexpand <off|auto>      Default: off\n"
        << "  --force-field-id <id>            Provenance label; default UFF+Greathouse preset\n"
        << "  --base-model <name>              Provenance label; default UFF\n\n"
        << "Reads pseudo_atoms.def and force_field_mixing_rules.def beside the CIF,\n"
        << "enforces UFF+Greathouse O_carb/C overrides and Lorentz-Berthelot mixing,\n"
        << "and writes <output.cube>.json provenance.\n";
}

void print_diffusion_help(std::ostream& out) {
    out << "Usage: tutrast diffusion [options]\n\n"
        << "  --states <network_states.csv>\n"
        << "  --edges <network_edges.csv>\n"
        << "  --cell <cell.dat>                 Nine row-major values in angstrom\n"
        << "  --temperature <K>\n"
        << "  --detailed-balance-tol <value>\n"
        << "  --kappa-global <value>\n"
        << "  --kappa-file <edge_kappa.csv>\n"
        << "  --validate-with-kmc\n"
        << "  --kmc-runs <integer>             Default: 128 independent runs\n"
        << "  --kmc-events <integer>           Default: 20000 expected events/run\n"
        << "  --kmc-samples <integer>          Default: 24 logarithmic time samples\n"
        << "  --kmc-bootstrap <integer>        Default: 1000 resamples\n"
        << "  --kmc-seed <integer>             Default: 5489\n"
        << "  --kmc-threads <integer>          Stable independent OpenMP streams\n"
        << "  --kmc-fit-start <fraction>       Default: automatic diffusive interval\n"
        << "  --kmc-relative-tol <fraction>    Default: 0.35\n"
        << "  --kmc-full-trajectories          Optional; online statistics are default\n"
        << "  --output-prefix <path>\n";
}

void print_ensemble_help(std::ostream& out) {
    out << "Usage: tutrast ensemble [options]\n\n"
        << "  --manifest <manifest.csv>\n"
        << "  --probe <Kr|Xe>\n"
        << "  --all-processes\n"
        << "  --k-paths <1..64>\n"
        << "  --threads <integer>               Parallel conformer path tasks; default: 1\n"
        << "  --normalize-weights\n"
        << "  --topology-cluster\n"
        << "  --switching-rates <conformer_rates.csv>\n"
        << "  --basin-mapping <basin_mapping.csv>\n"
        << "  --output-prefix <path>\n";
}

void print_convergence_help(std::ostream& out) {
    out << "Usage: tutrast convergence [options]\n\n"
        << "  --manifest <convergence.csv>\n"
        << "  --BT-abs-tol <kJ/mol>            Default: 0.5\n"
        << "  --barrier-abs-tol <kJ/mol>       Default: 0.5\n"
        << "  --rate-relative-tol <fraction>   Default: 0.1\n"
        << "  --diffusion-relative-tol <fraction> Default: 0.1\n"
        << "  --output-prefix <path>\n";
}

void print_probe_comparison_help(std::ostream& out) {
    out << "Usage: tutrast compare-probes [options]\n\n"
        << "  --kr-path <Kr_path.csv>\n"
        << "  --kr-processes <Kr_processes_T.dat>\n"
        << "  --xe-path <Xe_path.csv>\n"
        << "  --xe-processes <Xe_processes_T.dat>\n"
        << "  --process-row <id>\n"
        << "  --temperature <K>\n"
        << "  --output-prefix <path>\n";
}

void print_adsorption_help(std::ostream& out) {
    out << "Usage: tutrast adsorption [options]\n\n"
        << "  --isotherm <isotherm.csv>        Versioned single-component CSV import\n"
        << "  --structure-id <id>\n"
        << "  --gas <gas-model-id>\n"
        << "  --source-program <name>\n"
        << "  --source-version <version>\n"
        << "  --source-kind <simulation|experiment|fitted|synthetic>\n"
        << "  --charge-version <id>\n"
        << "  --electrostatics-method <id>\n"
        << "  --loading-basis <absolute|surface-excess|net>\n"
        << "  --temperature <K>\n"
        << "  --loading-model <none|available-site|exponential-barrier|lattice-gas-mean-field>\n"
        << "  --D-self-infinite <m2/s>         Required by a loading model\n"
        << "  --D-self-infinite-se <m2/s>\n"
        << "  --barrier-coefficient <kJ/mol>   Occupancy-linear barrier increment\n"
        << "  --D-collective <m2/s>            Enables D_transport = Gamma D_collective\n"
        << "  --D-collective-se <m2/s>\n"
        << "  --output-prefix <path>\n";
}

void print_adsorption_batch_help(std::ostream& out) {
    out << "Usage: tutrast adsorption-batch [options]\n\n"
        << "  --manifest <adsorption_jobs.csv>\n"
        << "  --output-prefix <path>           Per-job outputs plus combined scan\n";
}

void print_mixture_help(std::ostream& out) {
    out << "Usage: tutrast mixture [options]\n\n"
        << "  --state <mixture_state.csv>\n"
        << "  --thermodynamic-factor <gamma.csv>\n"
        << "  --friction <maxwell_stefan.csv>\n"
        << "  --driving <driving.csv>\n"
        << "  --onsager <onsager.csv>          Optional independent linear response\n"
        << "  --temperature <K>\n"
        << "  --pressure <Pa>\n"
        << "  --adsorbent-density <kg/m3>\n"
        << "  --source-program <name> --source-version <version>\n"
        << "  --source-kind <simulation|experiment|fitted|synthetic>\n"
        << "  --charge-version <id>\n"
        << "  --electrostatics-method <id>\n"
        << "  --selectivity <numerator/denominator>\n"
        << "  --single-file                    Trigger correlated-transport upgrade\n"
        << "  --strong-competition-threshold <fraction>\n"
        << "  --composition-l1-threshold <fraction>\n"
        << "  --cross-friction-threshold <fraction>\n"
        << "  --selectivity-log-margin <value>\n"
        << "  --output-prefix <path>\n";
}

void print_direct_transport_help(std::ostream& out) {
    out << "Usage: tutrast direct-transport [options]\n\n"
        << "  --manifest <nemd_runs.csv>\n"
        << "  --series <nemd_timeseries.csv>\n"
        << "  --components <A:xA,B:xB,...>\n"
        << "  --selectivity <numerator/denominator>\n"
        << "  --temperature <K>\n"
        << "  --feed-pressure <Pa> --permeate-pressure <Pa>\n"
        << "  --direction <x|y|z|vector-label>\n"
        << "  --source-program <name> --source-version <version>\n"
        << "  --source-kind <simulation|synthetic>\n"
        << "  --charge-version <id> --electrostatics-method <id>\n"
        << "  --steady-tail-fraction <0..1>\n"
        << "  --maximum-flux-drift <fraction>\n"
        << "  --maximum-mass-drift <fraction>\n"
        << "  --maximum-conservation-residual <fraction>\n"
        << "  --minimum-linear-r2 <value>\n"
        << "  --maximum-finite-size-difference <fraction>\n"
        << "  --minimum-repeats <integer>\n"
        << "  --output-prefix <path>\n";
}

void print_workflow_help(std::ostream& out) {
    out << "Usage: tutrast workflow [options]\n\n"
        << "  --manifest <workflow_tasks.csv>\n"
        << "  --cache-dir <path>\n"
        << "  --output-prefix <path>\n"
        << "  --jobs <1..256>                 Dependency-aware task concurrency; default: 1\n"
        << "  --fail-fast                     Stop after first failed task\n";
}

bool is_help(std::string_view value) {
    return value == "-h" || value == "--help";
}

}  // namespace

int dispatch_command_line(int argc, char** argv, std::ostream& out, std::ostream& err) {
    if (argc == 1) {
        return run_legacy_analyze();
    }

    const std::string_view command(argv[1]);
    if (is_help(command)) {
        if (argc != 2) {
            err << "Error: global help accepts no additional arguments.\n";
            return 2;
        }
        print_global_help(out);
        return 0;
    }
    if (command == "--version") {
        if (argc != 2) {
            err << "Error: --version accepts no additional arguments.\n";
            return 2;
        }
        out << "sTuTraSt " << kVersion << "\n";
        return 0;
    }

    if (command == "analyze") {
        if (argc == 3 && is_help(argv[2])) {
            print_analyze_help(out);
            return 0;
        }
        if (argc == 2) return run_legacy_analyze();
        LegacyAnalyzeOptions options;
        bool basin_labels_set = false;
        bool network_prefix_set = false;
        bool transmission_coefficient_set = false;
        for (int index = 2; index < argc; ++index) {
            const std::string_view option(argv[index]);
            if (++index >= argc || std::string_view(argv[index]).empty()) {
                err << "Error: " << option << " requires a non-empty value.\n";
                return 2;
            }
            if (option == "--export-basin-labels" && !basin_labels_set) {
                options.basin_labels_path = argv[index];
                basin_labels_set = true;
            } else if (option == "--export-network-prefix" && !network_prefix_set) {
                options.network_output_prefix = argv[index];
                network_prefix_set = true;
            } else if (option == "--transmission-coefficient"
                       && !transmission_coefficient_set) {
                const std::string value(argv[index]);
                std::size_t consumed = 0;
                try {
                    options.transmission_coefficient = std::stod(value, &consumed);
                } catch (const std::exception&) {
                    consumed = 0;
                }
                if (consumed != value.size()
                    || !std::isfinite(options.transmission_coefficient)
                    || options.transmission_coefficient <= 0.0
                    || options.transmission_coefficient > 1.0) {
                    err << "Error: --transmission-coefficient requires a finite value in (0, 1].\n";
                    return 2;
                }
                transmission_coefficient_set = true;
            } else {
                err << "Error: unknown or repeated analyze option: " << option << ".\n";
                return 2;
            }
        }
        return run_legacy_analyze(options);
    }
    if (command == "path") {
        if (argc == 3 && is_help(argv[2])) {
            print_path_help(out);
            return 0;
        }
        return run_path_command(argc, argv, out, err);
    }
    if (command == "pes-grid") {
        if (argc == 3 && is_help(argv[2])) {
            print_pes_grid_help(out);
            return 0;
        }
        return run_pes_grid_command(argc, argv, out, err);
    }
    if (command == "diffusion") {
        if (argc == 3 && is_help(argv[2])) {
            print_diffusion_help(out);
            return 0;
        }
        return run_diffusion_command(argc, argv, out, err);
    }
    if (command == "ensemble") {
        if (argc == 3 && is_help(argv[2])) {
            print_ensemble_help(out);
            return 0;
        }
        return run_ensemble_command(argc, argv, out, err);
    }
    if (command == "convergence") {
        if (argc == 3 && is_help(argv[2])) {
            print_convergence_help(out);
            return 0;
        }
        return run_convergence_command(argc, argv, out, err);
    }
    if (command == "compare-probes") {
        if (argc == 3 && is_help(argv[2])) {
            print_probe_comparison_help(out);
            return 0;
        }
        return run_probe_comparison_command(argc, argv, out, err);
    }
    if (command == "adsorption") {
        if (argc == 3 && is_help(argv[2])) {
            print_adsorption_help(out);
            return 0;
        }
        return run_adsorption_command(argc, argv, out, err);
    }
    if (command == "adsorption-batch") {
        if (argc == 3 && is_help(argv[2])) {
            print_adsorption_batch_help(out);
            return 0;
        }
        return run_adsorption_batch_command(argc, argv, out, err);
    }
    if (command == "mixture") {
        if (argc == 3 && is_help(argv[2])) {
            print_mixture_help(out);
            return 0;
        }
        return run_mixture_command(argc, argv, out, err);
    }
    if (command == "direct-transport") {
        if (argc == 3 && is_help(argv[2])) {
            print_direct_transport_help(out);
            return 0;
        }
        return run_direct_transport_command(argc, argv, out, err);
    }
    if (command == "workflow") {
        if (argc == 3 && is_help(argv[2])) {
            print_workflow_help(out);
            return 0;
        }
        return run_workflow_command(argc, argv, out, err);
    }

    err << "Error: unknown command '" << command
        << "'. Expected analyze, path, diffusion, ensemble, convergence, compare-probes, adsorption, adsorption-batch, mixture, direct-transport, or workflow.\n";
    return 2;
}
