#include "markov_diffusion.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <vector>

namespace {

void require(bool condition) {
    if (!condition) {
        std::abort();
    }
}

void require_close(double actual, double expected, double relative = 1.0e-10) {
    const double scale = std::max({std::abs(actual), std::abs(expected), 1.0e-300});
    require(std::abs(actual - expected) <= relative * scale);
}

Matrix3d diagonal_cell(double x, double y, double z) {
    return {{{x, 0.0, 0.0}, {0.0, y, 0.0}, {0.0, 0.0, z}}};
}

}  // namespace

int main() {
    {
        const std::vector<NetworkEdge> edges = {
            {"ab", 0, 1, 4.0, {}, 1.0},
            {"ba", 1, 0, 1.0, {}, 1.0},
        };
        const auto stationary = infer_stationary_distribution(2, edges);
        require_close(stationary[0], 0.2, 1.0e-11);
        require_close(stationary[1], 0.8, 1.0e-11);
    }

    {
        // Symmetric one-state periodic walk: D_x = k*a^2.
        const std::vector<NetworkState> states = {{"s0", {}, 0.0, 1.0}};
        const std::vector<NetworkEdge> edges = {
            {"plus", 0, 0, 2.0, {1, 0, 0}, 1.0},
            {"minus", 0, 0, 2.0, {-1, 0, 0}, 1.0},
        };
        const DiffusionTensorResult result = solve_periodic_markov_diffusion(
            states, edges, diagonal_cell(10.0, 20.0, 30.0));
        require(result.connected && result.converged);
        require_close(result.tensor_m2_per_s[0][0], 2.0e-18);
        require_close(result.tensor_m2_per_s[1][1], 0.0);
        require(result.effective_dimension == 1);
        require(result.winding_rank == 1);
        require(result.detailed_balance.within_tolerance);
    }

    {
        // Two skew directions retain a Cartesian off-diagonal term.
        const std::vector<NetworkState> states = {{"s0", {}, 0.0, 1.0}};
        const std::vector<NetworkEdge> edges = {
            {"a+", 0, 0, 1.0, {1, 0, 0}, 1.0},
            {"a-", 0, 0, 1.0, {-1, 0, 0}, 1.0},
            {"b+", 0, 0, 2.0, {0, 1, 0}, 1.0},
            {"b-", 0, 0, 2.0, {0, -1, 0}, 1.0},
        };
        const Matrix3d skew = {{{10.0, 5.0, 0.0},
                                {0.0, 10.0, 0.0},
                                {0.0, 0.0, 20.0}}};
        const DiffusionTensorResult result = solve_periodic_markov_diffusion(
            states, edges, skew);
        require_close(result.tensor_m2_per_s[0][0], 1.5e-18);
        require_close(result.tensor_m2_per_s[0][1], 1.0e-18);
        require_close(result.tensor_m2_per_s[1][1], 2.0e-18);
        require(result.effective_dimension == 2);
        require(result.winding_rank == 2);
    }

    {
        // Internal transitions without winding do not diffuse.
        const std::vector<NetworkState> states = {
            {"a", {0.0, 0.0, 0.0}, 0.0, 0.5},
            {"b", {0.25, 0.0, 0.0}, 0.0, 0.5},
        };
        const std::vector<NetworkEdge> edges = {
            {"ab", 0, 1, 3.0, {0, 0, 0}, 1.0},
            {"ba", 1, 0, 3.0, {0, 0, 0}, 1.0},
        };
        const DiffusionTensorResult result = solve_periodic_markov_diffusion(
            states, edges, diagonal_cell(10.0, 10.0, 10.0));
        require(result.connected && result.converged);
        require(std::abs(result.trace_m2_per_s) < 1.0e-40);
        require(result.effective_dimension == 0);
        require(result.winding_rank == 0);
    }

    {
        // Disconnected closed pore networks are reported independently, not averaged.
        const std::vector<NetworkState> states = {
            {"a", {}, 0.0, 0.25}, {"b", {}, 0.0, 0.75}};
        const std::vector<NetworkEdge> edges = {
            {"a+", 0, 0, 1.0, {1, 0, 0}, 1.0},
            {"a-", 0, 0, 1.0, {-1, 0, 0}, 1.0},
            {"b+", 1, 1, 2.0, {0, 1, 0}, 1.0},
            {"b-", 1, 1, 2.0, {0, -1, 0}, 1.0},
        };
        const DiffusionTensorResult result = solve_periodic_markov_diffusion(
            states, edges, diagonal_cell(10.0, 20.0, 30.0));
        require(!result.connected && !result.converged);
        require(result.components.size() == 2);
        require(result.components[0].closed && result.components[0].converged);
        require(result.components[1].closed && result.components[1].converged);
        require_close(result.components[0].equilibrium_weight, 0.25);
        require_close(result.components[0].tensor_m2_per_s[0][0], 1.0e-18);
        require_close(result.components[1].equilibrium_weight, 0.75);
        require_close(result.components[1].tensor_m2_per_s[1][1], 8.0e-18);
    }

    {
        const std::vector<NetworkState> states = {
            {"a", {}, 0.0, 0.5}, {"b", {}, 0.0, 0.5}};
        const std::vector<NetworkEdge> edges = {
            {"ab", 0, 1, 4.0, {0, 0, 0}, 1.0},
            {"ba", 1, 0, 1.0, {0, 0, 0}, 1.0},
        };
        const DiffusionTensorResult result = solve_periodic_markov_diffusion(
            states, edges, diagonal_cell(1.0, 1.0, 1.0));
        require(!result.converged);
        require(result.stationary_residual > 0.0);
    }

    return 0;
}
