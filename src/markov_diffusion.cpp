#include "markov_diffusion.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace {

using Vector = std::vector<double>;

Vector3d multiply(const Matrix3d& matrix, const Vector3d& vector) {
    return {
        matrix[0][0] * vector.x + matrix[0][1] * vector.y + matrix[0][2] * vector.z,
        matrix[1][0] * vector.x + matrix[1][1] * vector.y + matrix[1][2] * vector.z,
        matrix[2][0] * vector.x + matrix[2][1] * vector.y + matrix[2][2] * vector.z,
    };
}

double component(const Vector3d& vector, int axis) {
    return axis == 0 ? vector.x : axis == 1 ? vector.y : vector.z;
}

double dot(const Vector& left, const Vector& right) {
    return std::inner_product(left.begin(), left.end(), right.begin(), 0.0);
}

double norm(const Vector& vector) {
    return std::sqrt(dot(vector, vector));
}

struct GeneratorBuild {
    SparseGenerator csr;
    std::vector<std::map<std::size_t, double>> rows;
    double maximum_row_sum = 0.0;
};

GeneratorBuild build_generator(std::size_t state_count,
                               const std::vector<NetworkEdge>& edges) {
    GeneratorBuild result;
    result.rows.resize(state_count);
    for (const NetworkEdge& edge : edges) {
        result.rows[edge.from][edge.to] += edge.rate_per_s;
        result.rows[edge.from][edge.from] -= edge.rate_per_s;
    }
    result.csr.row_offsets.push_back(0);
    for (std::size_t row = 0; row < state_count; ++row) {
        double row_sum = 0.0;
        for (const auto& [column, value] : result.rows[row]) {
            if (value != 0.0) {
                result.csr.column_indices.push_back(column);
                result.csr.values.push_back(value);
            }
            row_sum += value;
        }
        result.maximum_row_sum = std::max(result.maximum_row_sum, std::abs(row_sum));
        result.csr.row_offsets.push_back(result.csr.values.size());
    }
    return result;
}

bool strongly_connected(std::size_t state_count,
                        const std::vector<NetworkEdge>& edges) {
    if (state_count <= 1) {
        return true;
    }
    std::vector<std::vector<std::size_t>> forward(state_count), reverse(state_count);
    for (const NetworkEdge& edge : edges) {
        if (edge.from == edge.to || edge.rate_per_s == 0.0) {
            continue;
        }
        forward[edge.from].push_back(edge.to);
        reverse[edge.to].push_back(edge.from);
    }
    auto reaches_all = [state_count](const std::vector<std::vector<std::size_t>>& adjacency) {
        std::vector<bool> visited(state_count, false);
        std::queue<std::size_t> queue;
        queue.push(0);
        visited[0] = true;
        while (!queue.empty()) {
            const std::size_t node = queue.front();
            queue.pop();
            for (std::size_t neighbor : adjacency[node]) {
                if (!visited[neighbor]) {
                    visited[neighbor] = true;
                    queue.push(neighbor);
                }
            }
        }
        return std::all_of(visited.begin(), visited.end(), [](bool value) { return value; });
    };
    return reaches_all(forward) && reaches_all(reverse);
}

std::vector<std::vector<std::size_t>> strongly_connected_components(
    std::size_t state_count, const std::vector<NetworkEdge>& edges) {
    std::vector<std::vector<std::size_t>> forward(state_count), reverse(state_count);
    for (const NetworkEdge& edge : edges) {
        if (edge.rate_per_s == 0.0) continue;
        forward[edge.from].push_back(edge.to);
        reverse[edge.to].push_back(edge.from);
    }
    std::vector<bool> visited(state_count, false);
    std::vector<std::size_t> order;
    order.reserve(state_count);
    auto visit_forward = [&](auto&& self, std::size_t node) -> void {
        visited[node] = true;
        for (std::size_t neighbor : forward[node]) {
            if (!visited[neighbor]) self(self, neighbor);
        }
        order.push_back(node);
    };
    for (std::size_t node = 0; node < state_count; ++node) {
        if (!visited[node]) visit_forward(visit_forward, node);
    }
    std::fill(visited.begin(), visited.end(), false);
    std::vector<std::vector<std::size_t>> components;
    auto visit_reverse = [&](auto&& self, std::size_t node,
                             std::vector<std::size_t>& component) -> void {
        visited[node] = true;
        component.push_back(node);
        for (std::size_t neighbor : reverse[node]) {
            if (!visited[neighbor]) self(self, neighbor, component);
        }
    };
    for (auto iterator = order.rbegin(); iterator != order.rend(); ++iterator) {
        if (visited[*iterator]) continue;
        components.emplace_back();
        visit_reverse(visit_reverse, *iterator, components.back());
        std::sort(components.back().begin(), components.back().end());
    }
    std::sort(components.begin(), components.end());
    return components;
}

std::vector<PeriodicImage> independent_periodic_windings(
    std::size_t state_count, const std::vector<NetworkEdge>& edges) {
    struct Step { std::size_t neighbor; PeriodicImage delta; };
    std::vector<std::vector<Step>> adjacency(state_count);
    for (const NetworkEdge& edge : edges) {
        if (edge.rate_per_s == 0.0) continue;
        adjacency[edge.from].push_back({edge.to, edge.crossing});
        adjacency[edge.to].push_back(
            {edge.from, {-edge.crossing.a, -edge.crossing.b, -edge.crossing.c}});
    }
    std::vector<bool> assigned(state_count, false);
    std::vector<PeriodicImage> image(state_count);
    for (std::size_t root = 0; root < state_count; ++root) {
        if (assigned[root]) continue;
        assigned[root] = true;
        std::queue<std::size_t> queue;
        queue.push(root);
        while (!queue.empty()) {
            const std::size_t node = queue.front();
            queue.pop();
            for (const Step& step : adjacency[node]) {
                if (assigned[step.neighbor]) continue;
                image[step.neighbor] = {
                    image[node].a + step.delta.a,
                    image[node].b + step.delta.b,
                    image[node].c + step.delta.c};
                assigned[step.neighbor] = true;
                queue.push(step.neighbor);
            }
        }
    }
    std::vector<std::array<double, 3>> basis;
    std::vector<PeriodicImage> independent;
    for (const NetworkEdge& edge : edges) {
        if (edge.rate_per_s == 0.0) continue;
        const PeriodicImage winding{
            image[edge.from].a + edge.crossing.a - image[edge.to].a,
            image[edge.from].b + edge.crossing.b - image[edge.to].b,
            image[edge.from].c + edge.crossing.c - image[edge.to].c};
        std::array<double, 3> vector = {
            static_cast<double>(winding.a),
            static_cast<double>(winding.b),
            static_cast<double>(winding.c)};
        for (const auto& pivot : basis) {
            int axis = 0;
            while (axis < 3 && std::abs(pivot[axis]) < 1.0e-12) ++axis;
            if (axis < 3) {
                const double factor = vector[axis] / pivot[axis];
                for (int column = axis; column < 3; ++column) {
                    vector[column] -= factor * pivot[column];
                }
            }
        }
        int pivot_axis = 0;
        while (pivot_axis < 3 && std::abs(vector[pivot_axis]) < 1.0e-12) ++pivot_axis;
        if (pivot_axis == 3) continue;
        const double scale = vector[pivot_axis];
        for (int column = pivot_axis; column < 3; ++column) vector[column] /= scale;
        basis.push_back(vector);
        independent.push_back(winding);
        if (basis.size() == 3) break;
    }
    return independent;
}

double stationary_residual(const SparseGenerator& generator,
                           const std::vector<NetworkState>& states) {
    Vector residual(states.size(), 0.0);
    double rate_scale = 0.0;
    for (std::size_t row = 0; row < states.size(); ++row) {
        double absolute_row_sum = 0.0;
        for (std::size_t offset = generator.row_offsets[row];
             offset < generator.row_offsets[row + 1]; ++offset) {
            residual[generator.column_indices[offset]]
                += states[row].equilibrium_probability * generator.values[offset];
            absolute_row_sum += std::abs(generator.values[offset]);
        }
        rate_scale = std::max(rate_scale, absolute_row_sum);
    }
    // Q carries s^-1, so an absolute residual makes the same probability
    // vector appear worse merely because every rate is scaled up. Report and
    // gate the dimensionless relative stationarity defect instead.
    return norm(residual) / std::max(rate_scale, std::numeric_limits<double>::min());
}

Vector reduced_multiply(const SparseGenerator& generator, const Vector& input) {
    const std::size_t state_count = generator.row_offsets.size() - 1;
    Vector output(state_count > 0 ? state_count - 1 : 0, 0.0);
    for (std::size_t row = 1; row < state_count; ++row) {
        double value = 0.0;
        for (std::size_t offset = generator.row_offsets[row];
             offset < generator.row_offsets[row + 1]; ++offset) {
            const std::size_t column = generator.column_indices[offset];
            if (column != 0) {
                value -= generator.values[offset] * input[column - 1];
            }
        }
        output[row - 1] = value;
    }
    return output;
}

std::pair<Vector, double> bicgstab(const SparseGenerator& generator,
                                   const Vector& right_hand_side,
                                   double tolerance,
                                   int maximum_iterations) {
    const std::size_t size = right_hand_side.size();
    if (size == 0) {
        return {{}, 0.0};
    }
    Vector solution(size, 0.0);
    Vector residual = right_hand_side;
    Vector shadow = residual;
    Vector direction(size, 0.0);
    Vector previous_direction(size, 0.0);
    Vector v(size, 0.0);
    double rho_previous = 1.0;
    double alpha = 1.0;
    double omega = 1.0;
    const double right_norm = std::max(norm(right_hand_side), 1.0);

    for (int iteration = 0; iteration < maximum_iterations; ++iteration) {
        const double rho = dot(shadow, residual);
        if (rho == 0.0) {
            break;
        }
        const double beta = (rho / rho_previous) * (alpha / omega);
        for (std::size_t index = 0; index < size; ++index) {
            direction[index] = residual[index]
                + beta * (previous_direction[index] - omega * v[index]);
        }
        v = reduced_multiply(generator, direction);
        const double denominator = dot(shadow, v);
        if (denominator == 0.0) {
            break;
        }
        alpha = rho / denominator;
        Vector s(size, 0.0);
        for (std::size_t index = 0; index < size; ++index) {
            s[index] = residual[index] - alpha * v[index];
        }
        if (norm(s) / right_norm <= tolerance) {
            for (std::size_t index = 0; index < size; ++index) {
                solution[index] += alpha * direction[index];
            }
            return {solution, norm(s) / right_norm};
        }
        const Vector t = reduced_multiply(generator, s);
        const double t_norm_squared = dot(t, t);
        if (t_norm_squared == 0.0) {
            break;
        }
        omega = dot(t, s) / t_norm_squared;
        for (std::size_t index = 0; index < size; ++index) {
            solution[index] += alpha * direction[index] + omega * s[index];
            residual[index] = s[index] - omega * t[index];
        }
        const double relative_residual = norm(residual) / right_norm;
        if (relative_residual <= tolerance) {
            return {solution, relative_residual};
        }
        if (std::abs(omega) < std::numeric_limits<double>::epsilon()) {
            break;
        }
        previous_direction = direction;
        rho_previous = rho;
    }
    const Vector final_residual = [&]() {
        Vector result = reduced_multiply(generator, solution);
        for (std::size_t index = 0; index < size; ++index) {
            result[index] -= right_hand_side[index];
        }
        return result;
    }();
    return {solution, norm(final_residual) / right_norm};
}

struct EdgeKey {
    std::size_t from;
    std::size_t to;
    int a;
    int b;
    int c;

    bool operator<(const EdgeKey& other) const {
        return std::tie(from, to, a, b, c)
             < std::tie(other.from, other.to, other.a, other.b, other.c);
    }
};

DetailedBalanceReport detailed_balance_report(
    const std::vector<NetworkState>& states,
    const std::vector<NetworkEdge>& edges,
    double tolerance) {
    std::map<EdgeKey, std::vector<std::size_t>> by_key;
    for (std::size_t index = 0; index < edges.size(); ++index) {
        const auto& edge = edges[index];
        by_key[{edge.from, edge.to, edge.crossing.a, edge.crossing.b, edge.crossing.c}]
            .push_back(index);
    }
    DetailedBalanceReport report;
    report.tolerance = tolerance;
    double residual_sum = 0.0;
    for (std::size_t index = 0; index < edges.size(); ++index) {
        const auto& edge = edges[index];
        const EdgeKey reverse_key{
            edge.to, edge.from, -edge.crossing.a, -edge.crossing.b, -edge.crossing.c};
        const auto reverse = by_key.find(reverse_key);
        if (reverse == by_key.end()) {
            report.missing_reverse_edge_ids.push_back(edge.id);
            continue;
        }
        const auto reverse_index = reverse->second.front();
        if (index > reverse_index) {
            continue;
        }
        const auto& reverse_edge = edges[reverse_index];
        const double forward_flux = states[edge.from].equilibrium_probability * edge.rate_per_s;
        const double reverse_flux = states[reverse_edge.from].equilibrium_probability
                                  * reverse_edge.rate_per_s;
        double residual = 0.0;
        if (forward_flux == 0.0 || reverse_flux == 0.0) {
            residual = forward_flux == reverse_flux
                ? 0.0 : std::numeric_limits<double>::infinity();
        } else {
            residual = std::abs(std::log(forward_flux / reverse_flux));
        }
        report.reversible_edges.push_back({edge.id, reverse_edge.id, residual});
        report.maximum_residual = std::max(report.maximum_residual, residual);
        residual_sum += residual;
    }
    if (!report.reversible_edges.empty()) {
        report.mean_residual = residual_sum / report.reversible_edges.size();
    }
    report.within_tolerance = report.missing_reverse_edge_ids.empty()
                           && report.maximum_residual <= tolerance;
    return report;
}

void jacobi_eigensystem(std::array<std::array<double, 3>, 3> matrix,
                        std::array<double, 3>& eigenvalues,
                        std::array<std::array<double, 3>, 3>& eigenvectors) {
    eigenvectors = {{{1.0, 0.0, 0.0},
                     {0.0, 1.0, 0.0},
                     {0.0, 0.0, 1.0}}};
    for (int iteration = 0; iteration < 50; ++iteration) {
        int p = 0;
        int q = 1;
        double largest = std::abs(matrix[p][q]);
        for (int i = 0; i < 3; ++i) {
            for (int j = i + 1; j < 3; ++j) {
                if (std::abs(matrix[i][j]) > largest) {
                    largest = std::abs(matrix[i][j]);
                    p = i;
                    q = j;
                }
            }
        }
        if (largest < 1.0e-18) {
            break;
        }
        const double angle = 0.5 * std::atan2(
            2.0 * matrix[p][q], matrix[q][q] - matrix[p][p]);
        const double cosine = std::cos(angle);
        const double sine = std::sin(angle);
        for (int k = 0; k < 3; ++k) {
            if (k == p || k == q) {
                continue;
            }
            const double mkp = matrix[k][p];
            const double mkq = matrix[k][q];
            matrix[k][p] = matrix[p][k] = cosine * mkp - sine * mkq;
            matrix[k][q] = matrix[q][k] = sine * mkp + cosine * mkq;
        }
        const double mpp = matrix[p][p];
        const double mqq = matrix[q][q];
        const double mpq = matrix[p][q];
        matrix[p][p] = cosine * cosine * mpp - 2.0 * sine * cosine * mpq
                     + sine * sine * mqq;
        matrix[q][q] = sine * sine * mpp + 2.0 * sine * cosine * mpq
                     + cosine * cosine * mqq;
        matrix[p][q] = matrix[q][p] = 0.0;
        for (int k = 0; k < 3; ++k) {
            const double vkp = eigenvectors[k][p];
            const double vkq = eigenvectors[k][q];
            eigenvectors[k][p] = cosine * vkp - sine * vkq;
            eigenvectors[k][q] = sine * vkp + cosine * vkq;
        }
    }
    eigenvalues = {matrix[0][0], matrix[1][1], matrix[2][2]};
    std::array<int, 3> order = {0, 1, 2};
    std::sort(order.begin(), order.end(), [&](int left, int right) {
        return eigenvalues[left] > eigenvalues[right];
    });
    const auto unsorted_values = eigenvalues;
    const auto unsorted_vectors = eigenvectors;
    for (int column = 0; column < 3; ++column) {
        eigenvalues[column] = unsorted_values[order[column]];
        for (int row = 0; row < 3; ++row) {
            eigenvectors[row][column] = unsorted_vectors[row][order[column]];
        }
    }
}

}  // namespace

std::vector<double> infer_stationary_distribution(
    std::size_t state_count,
    const std::vector<NetworkEdge>& edges,
    double tolerance,
    int maximum_iterations) {
    if (state_count == 0 || !std::isfinite(tolerance) || tolerance <= 0.0
        || maximum_iterations <= 0) {
        throw std::invalid_argument("stationary inference requires states, a positive tolerance and iterations");
    }
    for (const auto& edge : edges) {
        if (edge.from >= state_count || edge.to >= state_count
            || !std::isfinite(edge.rate_per_s) || edge.rate_per_s < 0.0) {
            throw std::invalid_argument("stationary inference received an invalid edge");
        }
    }
    if (state_count == 1) {
        return {1.0};
    }
    if (!strongly_connected(state_count, edges)) {
        throw std::invalid_argument(
            "stationary inference requires one irreducible communicating component");
    }

    std::vector<double> exit_rate(state_count, 0.0);
    for (const auto& edge : edges) {
        exit_rate[edge.from] += edge.rate_per_s;
    }
    const double maximum_exit = *std::max_element(exit_rate.begin(), exit_rate.end());
    if (!(maximum_exit > 0.0) || !std::isfinite(maximum_exit)) {
        throw std::invalid_argument("stationary inference requires a positive finite exit rate");
    }
    // A rate strictly larger than every exit rate gives every state a positive
    // self-transition, avoiding periodic power iteration.
    const double uniformization_rate = maximum_exit * 1.01;
    std::vector<double> probability(state_count, 1.0 / state_count);
    std::vector<double> next(state_count, 0.0);
    for (int iteration = 0; iteration < maximum_iterations; ++iteration) {
        std::fill(next.begin(), next.end(), 0.0);
        for (std::size_t state = 0; state < state_count; ++state) {
            next[state] += probability[state]
                         * (1.0 - exit_rate[state] / uniformization_rate);
        }
        for (const auto& edge : edges) {
            next[edge.to] += probability[edge.from]
                           * edge.rate_per_s / uniformization_rate;
        }
        const double sum = std::accumulate(next.begin(), next.end(), 0.0);
        if (!(sum > 0.0) || !std::isfinite(sum)) {
            throw std::runtime_error("stationary iteration produced invalid probabilities");
        }
        double change = 0.0;
        for (std::size_t state = 0; state < state_count; ++state) {
            next[state] /= sum;
            change += std::abs(next[state] - probability[state]);
        }
        probability.swap(next);
        if (change <= tolerance) {
            if (std::any_of(probability.begin(), probability.end(),
                            [](double value) { return !(value > 0.0) || !std::isfinite(value); })) {
                throw std::runtime_error("stationary iteration underflowed a state probability");
            }
            return probability;
        }
    }
    throw std::runtime_error("stationary distribution did not converge within the iteration limit");
}

DiffusionTensorResult solve_periodic_markov_diffusion(
    const std::vector<NetworkState>& states,
    const std::vector<NetworkEdge>& edges,
    const Matrix3d& cell_angstrom,
    const MarkovDiffusionOptions& options) {
    if (states.empty()) {
        throw std::invalid_argument("Markov network has no states");
    }
    double probability_sum = 0.0;
    for (const auto& state : states) {
        if (state.id.empty() || !std::isfinite(state.equilibrium_probability)
            || state.equilibrium_probability <= 0.0) {
            throw std::invalid_argument("state IDs and positive equilibrium probabilities are required");
        }
        probability_sum += state.equilibrium_probability;
    }
    if (std::abs(probability_sum - 1.0) > options.stationary_tolerance) {
        throw std::invalid_argument("equilibrium probabilities must sum to one");
    }
    for (const auto& edge : edges) {
        if (edge.id.empty() || edge.from >= states.size() || edge.to >= states.size()
            || !std::isfinite(edge.rate_per_s) || edge.rate_per_s < 0.0
            || !std::isfinite(edge.transmission_coefficient)
            || edge.transmission_coefficient < 0.0) {
            throw std::invalid_argument("network edge is invalid");
        }
    }

    DiffusionTensorResult result;
    const GeneratorBuild generator = build_generator(states.size(), edges);
    result.generator = generator.csr;
    result.generator_row_sum_residual = generator.maximum_row_sum;
    result.stationary_residual = stationary_residual(result.generator, states);
    result.connected = strongly_connected(states.size(), edges);
    result.detailed_balance = detailed_balance_report(
        states, edges, options.detailed_balance_tolerance);
    result.independent_windings = independent_periodic_windings(states.size(), edges);
    result.winding_rank = static_cast<int>(result.independent_windings.size());
    if (result.stationary_residual > options.stationary_tolerance) {
        result.warnings.push_back("provided equilibrium distribution is not stationary");
        return result;
    }
    if (!result.connected) {
        result.warnings.push_back(
            "network has multiple communicating components; no unique aggregate tensor was formed");
        const auto components = strongly_connected_components(states.size(), edges);
        for (const auto& component : components) {
            CommunicatingComponentResult report;
            std::vector<bool> member(states.size(), false);
            for (std::size_t state : component) {
                member[state] = true;
                report.state_ids.push_back(states[state].id);
                report.equilibrium_weight += states[state].equilibrium_probability;
            }
            report.closed = std::none_of(edges.begin(), edges.end(), [&](const NetworkEdge& edge) {
                return edge.rate_per_s > 0.0 && member[edge.from] && !member[edge.to];
            });
            if (!report.closed) {
                report.warnings.push_back("component is not closed and has no independent tensor");
                result.components.push_back(std::move(report));
                continue;
            }
            std::vector<std::size_t> local_index(states.size(), states.size());
            std::vector<NetworkState> local_states;
            local_states.reserve(component.size());
            for (std::size_t state : component) {
                local_index[state] = local_states.size();
                NetworkState local = states[state];
                local.equilibrium_probability /= report.equilibrium_weight;
                local_states.push_back(std::move(local));
            }
            std::vector<NetworkEdge> local_edges;
            for (const NetworkEdge& edge : edges) {
                if (!member[edge.from] || !member[edge.to]) continue;
                NetworkEdge local = edge;
                local.from = local_index[edge.from];
                local.to = local_index[edge.to];
                local_edges.push_back(std::move(local));
            }
            const DiffusionTensorResult local = solve_periodic_markov_diffusion(
                local_states, local_edges, cell_angstrom, options);
            report.tensor_m2_per_s = local.tensor_m2_per_s;
            report.principal_values_m2_per_s = local.principal_values_m2_per_s;
            report.effective_dimension = local.effective_dimension;
            report.converged = local.converged;
            report.warnings.insert(report.warnings.end(),
                                   local.warnings.begin(), local.warnings.end());
            result.components.push_back(std::move(report));
        }
        return result;
    }

    std::vector<Vector3d> displacements;
    displacements.reserve(edges.size());
    std::vector<Vector3d> local_drift(states.size());
    for (const auto& edge : edges) {
        const Vector3d fractional_jump{
            states[edge.to].fractional_position.x - states[edge.from].fractional_position.x
                + edge.crossing.a,
            states[edge.to].fractional_position.y - states[edge.from].fractional_position.y
                + edge.crossing.b,
            states[edge.to].fractional_position.z - states[edge.from].fractional_position.z
                + edge.crossing.c,
        };
        const Vector3d jump_angstrom = multiply(cell_angstrom, fractional_jump);
        const Vector3d jump_m = jump_angstrom * 1.0e-10;
        displacements.push_back(jump_m);
        local_drift[edge.from] = local_drift[edge.from] + jump_m * edge.rate_per_s;
    }
    Vector3d stationary_drift;
    for (std::size_t state = 0; state < states.size(); ++state) {
        stationary_drift = stationary_drift
            + local_drift[state] * states[state].equilibrium_probability;
    }
    result.stationary_drift_m_per_s = {
        stationary_drift.x, stationary_drift.y, stationary_drift.z};

    std::array<Vector, 3> correctors;
    for (int axis = 0; axis < 3; ++axis) {
        Vector right_hand_side(states.size() - 1, 0.0);
        for (std::size_t state = 1; state < states.size(); ++state) {
            right_hand_side[state - 1] = component(local_drift[state], axis)
                                         - component(stationary_drift, axis);
        }
        auto [reduced_solution, residual] = bicgstab(
            result.generator, right_hand_side,
            options.solver_tolerance, options.solver_max_iterations);
        result.poisson_residuals[axis] = residual;
        correctors[axis].assign(states.size(), 0.0);
        for (std::size_t state = 1; state < states.size(); ++state) {
            correctors[axis][state] = reduced_solution[state - 1];
        }
    }

    for (std::size_t edge_index = 0; edge_index < edges.size(); ++edge_index) {
        const auto& edge = edges[edge_index];
        std::array<double, 3> corrected_jump = {};
        for (int axis = 0; axis < 3; ++axis) {
            corrected_jump[axis] = component(displacements[edge_index], axis)
                + correctors[axis][edge.to] - correctors[axis][edge.from];
        }
        const double weight = 0.5 * states[edge.from].equilibrium_probability
                            * edge.rate_per_s;
        for (int row = 0; row < 3; ++row) {
            for (int column = 0; column < 3; ++column) {
                result.tensor_m2_per_s[row][column]
                    += weight * corrected_jump[row] * corrected_jump[column];
            }
        }
    }
    for (int row = 0; row < 3; ++row) {
        for (int column = row + 1; column < 3; ++column) {
            const double symmetric = 0.5 * (result.tensor_m2_per_s[row][column]
                                           + result.tensor_m2_per_s[column][row]);
            result.tensor_m2_per_s[row][column] = symmetric;
            result.tensor_m2_per_s[column][row] = symmetric;
        }
    }

    jacobi_eigensystem(result.tensor_m2_per_s,
                       result.principal_values_m2_per_s,
                       result.principal_directions);
    const double largest = std::max(0.0, result.principal_values_m2_per_s[0]);
    const double zero_threshold = std::max(
        options.eigenvalue_absolute_zero_m2_per_s,
        options.eigenvalue_zero_tolerance * std::max(largest, 1.0e-300));
    double smallest_positive = std::numeric_limits<double>::infinity();
    for (double& value : result.principal_values_m2_per_s) {
        if (value < 0.0 && std::abs(value) <= zero_threshold) {
            value = 0.0;
        }
        if (value > zero_threshold) {
            ++result.effective_dimension;
            smallest_positive = std::min(smallest_positive, value);
        }
    }
    result.trace_m2_per_s = result.tensor_m2_per_s[0][0]
                          + result.tensor_m2_per_s[1][1]
                          + result.tensor_m2_per_s[2][2];
    result.isotropic_mean_m2_per_s = result.trace_m2_per_s / 3.0;
    result.condition_number = result.effective_dimension > 0
        ? largest / smallest_positive
        : std::numeric_limits<double>::infinity();
    result.converged = std::all_of(
        result.poisson_residuals.begin(), result.poisson_residuals.end(),
        [&](double residual) { return residual <= options.solver_tolerance; });
    if (!result.detailed_balance.within_tolerance) {
        result.warnings.push_back("detailed-balance audit exceeds tolerance");
    }
    if (result.effective_dimension != result.winding_rank) {
        result.warnings.push_back(
            "diffusion eigenspace dimension differs from periodic winding rank");
    }
    return result;
}
