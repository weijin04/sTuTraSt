#include "input_parser.h"
#include "cube_parser.h"
#include "grid.h"
#include "cluster.h"
#include "transition_state.h"
#include "tunnel.h"
#include "output_writer.h"
#include "kmc.h"
#include "pbc.h"
#include "matrix_utils.h"
#include "legacy_analyze.h"
#include "basin_labels.h"
#include "legacy_network_export.h"

#include <iostream>
#include <fstream>
#include <memory>
#include <chrono>
#include <cmath>
#include <algorithm>
#include <set>
#include <map>
#include <cstdlib>
#include <exception>
#include <iomanip>

namespace {

bool is_verbose_logging_enabled() {
    static const bool enabled = []() {
        const char* value = std::getenv("TUTRAST_VERBOSE");
        return value != nullptr && std::string(value) == "1";
    }();
    return enabled;
}

}  // namespace

int run_legacy_analyze() {
    return run_legacy_analyze(LegacyAnalyzeOptions{});
}

int run_legacy_analyze(const std::string& basin_labels_path) {
    LegacyAnalyzeOptions options;
    options.basin_labels_path = basin_labels_path;
    return run_legacy_analyze(options);
}

int run_legacy_analyze(const LegacyAnalyzeOptions& options) {
    if (!std::isfinite(options.transmission_coefficient)
        || options.transmission_coefficient <= 0.0
        || options.transmission_coefficient > 1.0) {
        std::cerr << "Error: transmission coefficient must be finite and in (0, 1].\n";
        return 1;
    }
    std::cout << "============================================" << '\n';
    std::cout << "TuTraSt - C++ Implementation" << '\n';
    std::cout << "Tunnel and Transition State Search Algorithm" << '\n';
    std::cout << "============================================\n" << '\n';
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    // Parse input parameters
    std::cout << "Reading input parameters..." << '\n';
    InputParams params = InputParser::parse("input.param");
    
    std::cout << "Parameters:" << '\n';
    std::cout << "  Energy unit: " << params.energy_unit << '\n';
    std::cout << "  Temperatures: ";
    for (double T : params.temperatures) {
        std::cout << T << " ";
    }
    std::cout << "K" << '\n';
    std::cout << "  Energy step: " << params.energy_step << " kJ/mol" << '\n';
    std::cout << "  Energy cutoff: " << params.energy_cutoff << " kJ/mol" << '\n';
    
    // Parse cube file
    std::cout << "\nReading grid.cube..." << '\n';
    std::array<int, 3> ngrid;
    std::array<double, 3> grid_size;
    std::vector<std::vector<double>> pot_data;
    GridGeometry grid_geometry;
    
    if (!CubeParser::parse(
            "grid.cube", params.energy_unit, ngrid, grid_size, pot_data, &grid_geometry)) {
        std::cerr << "Error: Failed to parse grid.cube" << std::endl;
        return 1;
    }
    
    // Initialize grid
    std::cout << "\nInitializing grid..." << '\n';
    auto grid = std::make_shared<Grid>(ngrid);
    grid->initialize(pot_data, params.energy_step, params.energy_cutoff);
    
    // Initialize managers
    auto cluster_mgr = std::make_shared<ClusterManager>(grid);
    auto ts_mgr = std::make_shared<TransitionStateManager>(grid);
    auto tunnel_mgr = std::make_shared<TunnelManager>(grid, cluster_mgr, ts_mgr);

    auto maybe_dump_ts_list = [](const std::string& filename, const std::vector<TSPoint>& ts_list) {
        const char* flag = std::getenv("TUTRAST_DEBUG_DUMP_TS_LIST");
        if (!flag || std::string(flag) != "1") return;
        std::ofstream f(filename);
        if (!f.is_open()) return;
        f << std::scientific << std::setprecision(15);
        // MATLAB TS_list_all (pre-organize, pre-reindex) is 10 columns:
        // x y z level energy cluster1 cluster2 crossi crossj crossk
        // Write MATLAB-style 1-based coordinates to compare directly against restart2.mat.
        for (const auto& ts : ts_list) {
            f << (ts.x + 1) << " "
              << (ts.y + 1) << " "
              << (ts.z + 1) << " "
              << ts.level << " "
              << ts.energy << " "
              << ts.cluster1_id << " "
              << ts.cluster2_id << " "
              << ts.cross_i << " "
              << ts.cross_j << " "
              << ts.cross_k << "\n";
        }
    };
    auto maybe_dump_minid_c = [&]() {
        const char* flag = std::getenv("TUTRAST_DEBUG_DUMP_MINIDC");
        if (!flag || std::string(flag) != "1") return;
        std::ofstream fL("debug_minID_L_precompact_flat.txt");
        if (fL.is_open()) {
            for (int z = 0; z < grid->nz(); z++) {
                for (int y = 0; y < grid->ny(); y++) {
                    for (int x = 0; x < grid->nx(); x++) {
                        fL << grid->minID_L(x, y, z) << "\n";
                    }
                }
            }
        }
        std::ofstream f("debug_minID_C_precompact_flat.txt");
        if (!f.is_open()) return;
        for (int z = 0; z < grid->nz(); z++) {
            for (int y = 0; y < grid->ny(); y++) {
                for (int x = 0; x < grid->nx(); x++) {
                    f << grid->minID_C(x, y, z) << "\n";
                }
            }
        }
        std::ofstream fl("debug_level_matrix_flat.txt");
        if (!fl.is_open()) return;
        for (int z = 0; z < grid->nz(); z++) {
            for (int y = 0; y < grid->ny(); y++) {
                for (int x = 0; x < grid->nx(); x++) {
                    fl << grid->level_at(x, y, z) << "\n";
                }
            }
        }
    };
    
    // Main algorithm: Cluster growth and TS detection
    std::cout << "\n============================================" << '\n';
    std::cout << "Starting TS search..." << '\n';
    std::cout << "============================================\n" << '\n';
    
    int level_stop = static_cast<int>(std::ceil(params.energy_cutoff / params.energy_step));
    std::vector<TSPoint> ts_list_all;
    std::vector<double> E_volume;
    std::vector<int> tunnel_cluster;
    std::vector<std::array<int,3>> tunnel_cluster_dim;
    std::array<double, 3> BT = {0.0, 0.0, 0.0};  // Breakthrough energies
    std::vector<std::array<int,3>> tunnel_directions;  // Independent tunnel directions (RREF result)
    const bool verbose = is_verbose_logging_enabled();
    
    // Phase 4: Precompute cumulative volume per level to avoid O(N_grid) scan at every level
    std::vector<long long> cum_volume(grid->max_level() + 2, 0);
    {
        for (int z = 0; z < grid->nz(); z++)
            for (int y = 0; y < grid->ny(); y++)
                for (int x = 0; x < grid->nx(); x++)
                    cum_volume[grid->level_at(x, y, z)]++;
        for (int l = 1; l < (int)cum_volume.size(); l++)
            cum_volume[l] += cum_volume[l - 1];
    }

    for (int level = grid->min_level(); level <= std::min(level_stop, grid->max_level()); level++) {
        // Use precomputed cumulative histogram instead of O(N_grid) scan
        int volume = (level < (int)cum_volume.size()) ? static_cast<int>(cum_volume[level]) : static_cast<int>(cum_volume.back());
        E_volume.push_back(volume);
        
        double energy = level / grid->level_scale();
        if (verbose) {
            std::cout << "Level " << level << " (" << energy << " kJ/mol)";
            std::cout << ", Volume: " << volume << '\n';
        }
        
        std::vector<TSPoint> ts_list;
        std::vector<std::array<int,3>> tunnel_list;
        
        // Grow existing clusters (only for levels > min_level)
        // Matches Octave: if level>level_min
        if (level > grid->min_level()) {
            cluster_mgr->grow_clusters(level, ts_list, tunnel_list, tunnel_cluster, 
                                       tunnel_cluster_dim, params.energy_step, &ts_list_all);
        }
        
        // Initiate new clusters (for all levels)
        cluster_mgr->initiate_clusters(level);
        
        // Debug: Count valid clusters (id != 0) at this level
        if (verbose) {
            int valid_cluster_count = 0;
            for (const auto& c : cluster_mgr->clusters()) {
                if (c.id != 0) {
                    valid_cluster_count++;
                }
            }
            std::cout << "  Valid clusters after level " << level << ": "
                      << valid_cluster_count << '\n';
        }
        
        // Add TS points to global list
        ts_list_all.insert(ts_list_all.end(), ts_list.begin(), ts_list.end());
        
        // Check for breakthrough using reduced row echelon form (RREF)
        // This matches the Octave implementation: echelon=rref(abs(tunnel_list))
        if (!tunnel_list.empty()) {
            // Debug: show tunnel_list size before RREF (for early levels)
            const int DEBUG_MAX_LEVEL = 15;
            if (verbose && level <= DEBUG_MAX_LEVEL) {
                std::cout << "  tunnel_list has " << tunnel_list.size() << " entries before RREF" << '\n';
            }
            
            // Compute RREF to find independent tunnel directions
            auto echelon = MatrixUtils::rref(tunnel_list);
            
            if (!echelon.empty()) {
                // Update tunnel_directions with independent vectors
                tunnel_directions = echelon;
                
                if (verbose) {
                    std::cout << "  Breakthrough in " << echelon.size()
                              << " independent direction(s): " << '\n';
                    for (const auto& dir : echelon) {
                        std::cout << "    [" << dir[0] << ", " << dir[1]
                                  << ", " << dir[2] << "]" << '\n';
                    }
                }
                
                // Check each axis for breakthrough
                // Matches Octave: if BT(abc)==0 && sum(list.tunnel_directions(:,abc))>0
                bool has_breakthrough = false;
                for (int d = 0; d < 3; d++) {
                    int sum = 0;
                    for (const auto& dir : tunnel_directions) {
                        sum += dir[d];
                    }
                    
                    if (BT[d] == 0.0 && sum > 0) {
                        // MATLAB: BT(abc)=level*energy_step
                        BT[d] = level * params.energy_step;
                        has_breakthrough = true;
                    }
                }
                
                if (has_breakthrough) {
                    std::cout << "  >>> Breakthrough detected at level " << level 
                             << " (" << energy << " kJ/mol)" << '\n';
                }
            }
        }
        
        if (verbose && (level % 10 == 0 || !tunnel_list.empty())) {
            std::cout << "  Clusters: " << cluster_mgr->num_clusters() 
                     << ", TS points: " << ts_list_all.size() << '\n';
        }
    }
    
    std::cout << "\n============================================" << '\n';
    std::cout << "TS search complete" << '\n';
    std::cout << "============================================\n" << '\n';
    
    std::cout << "Total clusters: " << cluster_mgr->num_clusters() << '\n';
    std::cout << "Total TS points: " << ts_list_all.size() << '\n';
    maybe_dump_ts_list("debug_ts_list_all_precompact.dat", ts_list_all);
    maybe_dump_minid_c();
    
    // Compact clusters: filter out merged clusters (id==0) and renumber sequentially
    // This matches MATLAB's cluster filtering step
    std::map<int, int> cluster_id_mapping = cluster_mgr->compact_clusters(ts_list_all);
    maybe_dump_ts_list("debug_ts_list_all_postcompact.dat", ts_list_all);

    // Update tunnel_cluster IDs to match compacted cluster IDs
    for (auto& tc : tunnel_cluster) {
        if (cluster_id_mapping.count(tc)) {
            tc = cluster_id_mapping[tc];
        }
    }
    
    std::vector<Process> processes;
    // MATLAB compatibility: only build TS/tunnel/process structures if breakthrough exists.
    if (!tunnel_directions.empty()) {
        // Organize transition states
        std::cout << "\nOrganizing transition states..." << '\n';
        ts_mgr->organize_ts_groups(ts_list_all);
        std::cout << "TS groups: " << ts_mgr->ts_groups().size() << '\n';
        
        // Organize tunnels
        std::cout << "\nOrganizing tunnels..." << '\n';
        tunnel_mgr->organize_tunnels(tunnel_cluster, tunnel_cluster_dim);
        
        // Generate processes
        std::cout << "\nGenerating processes..." << '\n';
        tunnel_mgr->generate_processes(processes);
    } else {
        std::cout << "\nNo breakthrough directions found; skipping TS/tunnel/process generation." << '\n';
    }

    if (!options.basin_labels_path.empty()) {
        try {
            write_basin_labels(
                options.basin_labels_path, "grid.cube", *grid, *cluster_mgr, *ts_mgr);
            std::cout << "Wrote V2 basin labels " << options.basin_labels_path << '\n';
        } catch (const std::exception& error) {
            std::cerr << "Error: " << error.what() << '\n';
            return 1;
        }
    }
    
    // Calculate rates for each temperature
    std::cout << "\n============================================" << '\n';
    std::cout << "Calculating transition rates..." << '\n';
    std::cout << "============================================\n" << '\n';
    
    auto output_writer = std::make_shared<OutputWriter>(cluster_mgr, tunnel_mgr, ts_mgr, params.energy_step);
    
    // Calculate average voxel size (in Angstroms)
    // grid_size is the voxel spacing; ave_grid_size = mean(grid_size) matches MATLAB
    double ave_grid_size = (grid_size[0] + grid_size[1] + grid_size[2]) / 3.0;
    std::cout << "  Average grid size (voxel): " << ave_grid_size << " Angstroms" << '\n';
    
    for (double T : params.temperatures) {
        std::cout << "\nTemperature: " << T << " K" << '\n';
        
        double RT = R_GAS * T;  // J/(mol·K) * K = J/mol
        double beta = 1.0 / RT;  // mol/J
        const double kappa = options.transmission_coefficient;
        double prefactor = kappa * std::sqrt(1.0 / (beta * 2.0 * M_PI * params.particle_mass));
        
        // Calculate rates for each process using Boltzmann partition functions
        // Following MATLAB: k = prefactor * Bsum_TS / (Bsum_cluster * ave_grid_size * 1e-10)
        for (auto& proc : processes) {
            const auto& ts_groups = ts_mgr->ts_groups();
            if (proc.tsgroup_id < 0 || proc.tsgroup_id >= static_cast<int>(ts_groups.size())) {
                continue;
            }

            const auto& ts_group = ts_groups[proc.tsgroup_id];
            // Use from_cluster_orig not from_basis (which gets modified to basis index)
            const Cluster& from_cluster = cluster_mgr->get_cluster(proc.from_cluster_orig);

            // Calculate Boltzmann sum for TS group
            // Using factor of 1000 to convert kJ/mol to J/mol for exponential
            double Bsum_TS = 0.0;
            for (const auto& ts_pt : ts_group.points) {
                double dE_TS = ts_pt.energy - from_cluster.min_energy;
                Bsum_TS += std::exp(-1000.0 * beta * dE_TS);
            }

            // Calculate Boltzmann sum for cluster states
            // MATLAB removes TS-marked points (info(:,6)==1) from finC before partition function
            // Then adds Bsum_TS back. ts_flag is per-cluster-point, matching MATLAB's info(:,6).
            double Bsum_cluster = 0.0;
            for (const auto& pt : from_cluster.points) {
                if (pt.ts_flag != 0) continue;
                double E_pt = grid->energy_at(pt.x, pt.y, pt.z);
                double dE_cluster = E_pt - from_cluster.min_energy;
                Bsum_cluster += std::exp(-1000.0 * beta * dE_cluster);
            }

            // Add TS contribution to cluster partition function
            Bsum_cluster += Bsum_TS;

            // Calculate rate constant
            proc.rate = prefactor * Bsum_TS / (Bsum_cluster * ave_grid_size * 1e-10);
        }
        
        // Map cluster indices to basis site indices
        // In MATLAB: tunnel_cluster_list = unique(processes(:,1:2))
        // Only clusters involved in processes become basis sites
        std::set<int> unique_cluster_ids;
        for (const auto& proc : processes) {
            unique_cluster_ids.insert(proc.from_cluster_orig);
            unique_cluster_ids.insert(proc.to_cluster_orig);
        }
        
        // Create mapping from original cluster ID to basis index
        std::map<int, int> cluster_to_basis;
        int basis_idx = 0;  // 0-indexed for C++ (MATLAB is 1-indexed, but we need 0-based for arrays)
        for (int cluster_id : unique_cluster_ids) {
            cluster_to_basis[cluster_id] = basis_idx++;
        }
        
        // Update process basis indices
        for (auto& proc : processes) {
            proc.from_basis = cluster_to_basis[proc.from_cluster_orig];
            proc.to_basis = cluster_to_basis[proc.to_cluster_orig];
        }
        
        // Write outputs for this temperature (MATLAB writes processes only when non-empty).
        std::string T_str = std::to_string(static_cast<int>(T));
        if (!processes.empty()) {
            output_writer->write_processes("processes_" + T_str + ".dat", processes);
            if (!options.network_output_prefix.empty()) {
                try {
                    const auto artifacts = write_legacy_network_export(
                        options.network_output_prefix, T, kappa, processes,
                        *cluster_mgr, grid_geometry, "input.param", "grid.cube");
                    std::cout << "Wrote V2 network " << artifacts.states_path
                              << " and " << artifacts.edges_path << '\n';
                } catch (const std::exception& error) {
                    std::cerr << "Error: " << error.what() << '\n';
                    return 1;
                }
            }
        }
        
        // Match MATLAB fallback: if no processes, emit zero diffusion for each temperature.
        if (processes.empty()) {
            std::ofstream D_file("D_ave_" + T_str + ".dat");
            D_file << std::scientific;
            D_file << 0.0 << " " << 0.0 << " "
                   << 0.0 << " " << 0.0 << " "
                   << 0.0 << " " << 0.0 << '\n';
            D_file.close();
        } else if (params.run_kmc) {
            // Run kMC if requested
            std::cout << "\nRunning kMC simulations..." << '\n';
            
            // Extract basis sites from clusters involved in processes (MATLAB-compatible)
            std::vector<Coord3D> basis_sites;
            std::vector<int> basis_tunnel_ids;
            for (int cluster_id : unique_cluster_ids) {
                const Cluster& cluster = cluster_mgr->get_cluster(cluster_id);
                if (!cluster.points.empty()) {
                    // Find minimum energy point (same as output_writer does)
                    int min_idx = 0;
                    double min_e = std::numeric_limits<double>::max();
                    for (size_t i = 0; i < cluster.points.size(); i++) {
                        const auto& pt = cluster.points[i];
                        double e = cluster_mgr->grid()->energy_at(pt.x, pt.y, pt.z);
                        if (e < min_e) {
                            min_e = e;
                            min_idx = i;
                        }
                    }
                    const auto& min_pt = cluster.points[min_idx];
                    basis_sites.push_back(Coord3D(min_pt.x, min_pt.y, min_pt.z));
                    basis_tunnel_ids.push_back(cluster.tunnel_id);
                }
            }
            
            // Create KMC simulator with grid info and BT for proper fitting range
            KMC kmc(basis_sites, basis_tunnel_ids, processes, T, ngrid, grid_size,
                    params.per_tunnel, BT);
            
            // Run simulations
            auto D_ave = kmc.run_multiple(params.n_runs, params.n_steps, 
                                           params.n_particles, params.print_every, 
                                           "T" + T_str + "_");
            
            // Write diffusion coefficient: D_x err_x D_y err_y D_z err_z (6 values like MATLAB)
            std::ofstream D_file("D_ave_" + T_str + ".dat");
            D_file << std::scientific;
            D_file << D_ave[0] << " " << D_ave[1] << " " 
                   << D_ave[2] << " " << D_ave[3] << " "
                   << D_ave[4] << " " << D_ave[5] << '\n';
            D_file.close();
        }
    }
    
    // Write other output files
    std::cout << "\n============================================" << '\n';
    std::cout << "Writing output files..." << '\n';
    std::cout << "============================================\n" << '\n';
    
    if (!processes.empty()) {
        output_writer->write_basis("basis.dat", processes);
        output_writer->write_ts_data("TS_data.out");
    }
    output_writer->write_tunnel_info("tunnel_info.out");
    
    // Write breakthrough energies
    std::cout << "\nBreakthrough energies:" << '\n';
    std::cout << "  A direction: " << BT[0] << " kJ/mol" << '\n';
    std::cout << "  B direction: " << BT[1] << " kJ/mol" << '\n';
    std::cout << "  C direction: " << BT[2] << " kJ/mol" << '\n';
    output_writer->write_breakthrough("BT.dat", BT);
    
    if (!params.temperatures.empty() && !processes.empty()) {
        std::string T_str = std::to_string(static_cast<int>(params.temperatures[0]));
        output_writer->write_energy_volume("Evol_" + T_str + ".dat", E_volume);
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::seconds>(end_time - start_time);
    
    std::cout << "\n============================================" << '\n';
    std::cout << "Complete!" << '\n';
    std::cout << "Total time: " << duration.count() << " seconds" << '\n';
    std::cout << "============================================" << '\n';
    
    return 0;
}
