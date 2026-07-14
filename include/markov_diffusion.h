#ifndef TUTRAST_MARKOV_DIFFUSION_H
#define TUTRAST_MARKOV_DIFFUSION_H

#include "grid_geometry.h"

#include <array>
#include <cstddef>
#include <string>
#include <vector>

struct NetworkState {
    std::string id;
    Vector3d fractional_position;
    double free_energy_kjmol = 0.0;
    double equilibrium_probability = 0.0;
};

struct NetworkEdge {
    std::string id;
    std::size_t from = 0;
    std::size_t to = 0;
    double rate_per_s = 0.0;
    PeriodicImage crossing;
    double transmission_coefficient = 1.0;
};

struct DetailedBalanceEdgeResidual {
    std::string forward_edge_id;
    std::string reverse_edge_id;
    double logarithmic_residual = 0.0;
};

struct DetailedBalanceReport {
    std::vector<DetailedBalanceEdgeResidual> reversible_edges;
    std::vector<std::string> missing_reverse_edge_ids;
    double maximum_residual = 0.0;
    double mean_residual = 0.0;
    double tolerance = 0.0;
    bool within_tolerance = true;
};

struct SparseGenerator {
    std::vector<std::size_t> row_offsets;
    std::vector<std::size_t> column_indices;
    std::vector<double> values;
};

struct CommunicatingComponentResult {
    std::vector<std::string> state_ids;
    bool closed = false;
    double equilibrium_weight = 0.0;
    std::array<std::array<double, 3>, 3> tensor_m2_per_s = {};
    std::array<double, 3> principal_values_m2_per_s = {0.0, 0.0, 0.0};
    int effective_dimension = 0;
    bool converged = false;
    std::vector<std::string> warnings;
};

struct DiffusionTensorResult {
    std::array<std::array<double, 3>, 3> tensor_m2_per_s = {};
    std::array<double, 3> principal_values_m2_per_s = {0.0, 0.0, 0.0};
    std::array<std::array<double, 3>, 3> principal_directions = {};
    double isotropic_mean_m2_per_s = 0.0;
    double trace_m2_per_s = 0.0;
    double condition_number = 0.0;
    int effective_dimension = 0;
    int winding_rank = 0;
    std::vector<PeriodicImage> independent_windings;
    std::array<double, 3> stationary_drift_m_per_s = {0.0, 0.0, 0.0};
    double stationary_residual = 0.0;
    double generator_row_sum_residual = 0.0;
    std::array<double, 3> poisson_residuals = {0.0, 0.0, 0.0};
    bool connected = false;
    bool converged = false;
    DetailedBalanceReport detailed_balance;
    SparseGenerator generator;
    std::vector<CommunicatingComponentResult> components;
    std::vector<std::string> warnings;
};

struct MarkovDiffusionOptions {
    double detailed_balance_tolerance = 1.0e-8;
    double stationary_tolerance = 1.0e-10;
    double solver_tolerance = 1.0e-11;
    int solver_max_iterations = 10000;
    double eigenvalue_zero_tolerance = 1.0e-12;
    double eigenvalue_absolute_zero_m2_per_s = 1.0e-40;
};

// Infer the unique stationary distribution of an irreducible continuous-time
// jump network. The implementation uses sparse uniformization and never forms
// a dense rate matrix. It is intended for import/export paths whose rates are
// authoritative but whose equilibrium weights were not supplied separately.
std::vector<double> infer_stationary_distribution(
    std::size_t state_count,
    const std::vector<NetworkEdge>& edges,
    double tolerance = 1.0e-13,
    int maximum_iterations = 1000000);

DiffusionTensorResult solve_periodic_markov_diffusion(
    const std::vector<NetworkState>& states,
    const std::vector<NetworkEdge>& edges,
    const Matrix3d& cell_angstrom,
    const MarkovDiffusionOptions& options = {});

#endif
