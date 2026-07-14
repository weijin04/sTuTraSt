#include "kmc_validation.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

using Tensor = std::array<std::array<double, 3>, 3>;

struct EventTable {
    std::vector<std::size_t> offsets;
    std::vector<std::size_t> targets;
    std::vector<double> rates;
    std::vector<double> cumulative;
    std::vector<Vector3d> jumps_m;
    std::vector<double> leaving_rates;
    std::vector<std::size_t> alias_offsets;
    std::vector<double> alias_probability;
    std::vector<std::size_t> alias_index;
};

struct RunResult {
    std::vector<Tensor> displacement_products;
    std::vector<KmcTrajectoryPoint> trajectory;
    std::size_t events = 0;
    double maximum_dwell_fraction = 0.0;
    bool trapped = false;
};

std::uint64_t splitmix64(std::uint64_t value) {
    value += 0x9e3779b97f4a7c15ULL;
    value = (value ^ (value >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27U)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31U);
}

double uniform_open(std::mt19937_64& rng) {
    constexpr double denominator = 9007199254740993.0; // 2^53 + 1
    const std::uint64_t bits = rng() >> 11U;
    return (static_cast<double>(bits) + 1.0) / denominator;
}

Vector3d matrix_vector(const Matrix3d& matrix, const Vector3d& vector) {
    return {
        matrix[0][0] * vector.x + matrix[0][1] * vector.y + matrix[0][2] * vector.z,
        matrix[1][0] * vector.x + matrix[1][1] * vector.y + matrix[1][2] * vector.z,
        matrix[2][0] * vector.x + matrix[2][1] * vector.y + matrix[2][2] * vector.z,
    };
}

Tensor outer_product(const Vector3d& value) {
    const std::array<double, 3> v = {value.x, value.y, value.z};
    Tensor result = {};
    for (int row = 0; row < 3; ++row) {
        for (int column = 0; column < 3; ++column) {
            result[row][column] = v[row] * v[column];
        }
    }
    return result;
}

EventTable build_event_table(const std::vector<NetworkState>& states,
                             const std::vector<NetworkEdge>& edges,
                             const Matrix3d& cell) {
    if (states.empty()) throw std::invalid_argument("KMC requires at least one state");
    EventTable table;
    table.offsets.assign(states.size() + 1, 0);
    for (const auto& edge : edges) {
        if (edge.from >= states.size() || edge.to >= states.size()
            || !std::isfinite(edge.rate_per_s) || edge.rate_per_s < 0.0) {
            throw std::invalid_argument("KMC network contains an invalid edge");
        }
        if (edge.rate_per_s > 0.0) ++table.offsets[edge.from + 1];
    }
    std::partial_sum(table.offsets.begin(), table.offsets.end(), table.offsets.begin());
    table.targets.resize(table.offsets.back());
    table.rates.resize(table.offsets.back());
    table.cumulative.resize(table.offsets.back());
    table.jumps_m.resize(table.offsets.back());
    std::vector<std::size_t> cursor = table.offsets;
    for (const auto& edge : edges) {
        if (edge.rate_per_s == 0.0) continue;
        const std::size_t index = cursor[edge.from]++;
        table.targets[index] = edge.to;
        table.rates[index] = edge.rate_per_s;
        const Vector3d fractional_jump = {
            states[edge.to].fractional_position.x - states[edge.from].fractional_position.x
                + edge.crossing.a,
            states[edge.to].fractional_position.y - states[edge.from].fractional_position.y
                + edge.crossing.b,
            states[edge.to].fractional_position.z - states[edge.from].fractional_position.z
                + edge.crossing.c,
        };
        table.jumps_m[index] = matrix_vector(cell, fractional_jump) * 1.0e-10;
    }
    table.leaving_rates.assign(states.size(), 0.0);
    table.alias_offsets.assign(states.size() + 1, 0);
    for (std::size_t state = 0; state < states.size(); ++state) {
        double sum = 0.0;
        for (std::size_t index = table.offsets[state]; index < table.offsets[state + 1]; ++index) {
            sum += table.rates[index];
            table.cumulative[index] = sum;
        }
        table.leaving_rates[state] = sum;
        const std::size_t degree = table.offsets[state + 1] - table.offsets[state];
        table.alias_offsets[state + 1] = table.alias_offsets[state] + (degree >= 16 ? degree : 0);
    }
    table.alias_probability.resize(table.alias_offsets.back());
    table.alias_index.resize(table.alias_offsets.back());
    for (std::size_t state = 0; state < states.size(); ++state) {
        const std::size_t begin = table.offsets[state];
        const std::size_t degree = table.offsets[state + 1] - begin;
        if (degree < 16) continue;
        const std::size_t alias_begin = table.alias_offsets[state];
        std::vector<double> scaled(degree);
        std::vector<std::size_t> small, large;
        for (std::size_t local = 0; local < degree; ++local) {
            scaled[local] = table.rates[begin + local] * degree / table.leaving_rates[state];
            (scaled[local] < 1.0 ? small : large).push_back(local);
        }
        while (!small.empty() && !large.empty()) {
            const std::size_t low = small.back(); small.pop_back();
            const std::size_t high = large.back(); large.pop_back();
            table.alias_probability[alias_begin + low] = scaled[low];
            table.alias_index[alias_begin + low] = high;
            scaled[high] = (scaled[high] + scaled[low]) - 1.0;
            (scaled[high] < 1.0 ? small : large).push_back(high);
        }
        for (const std::size_t local : large) {
            table.alias_probability[alias_begin + local] = 1.0;
            table.alias_index[alias_begin + local] = local;
        }
        for (const std::size_t local : small) {
            table.alias_probability[alias_begin + local] = 1.0;
            table.alias_index[alias_begin + local] = local;
        }
    }
    return table;
}

std::size_t sample_state(const std::vector<double>& cumulative, std::mt19937_64& rng) {
    const double value = uniform_open(rng) * cumulative.back();
    return static_cast<std::size_t>(std::lower_bound(cumulative.begin(), cumulative.end(), value)
                                    - cumulative.begin());
}

std::size_t sample_event(const EventTable& table, std::size_t state, std::mt19937_64& rng) {
    const std::size_t begin = table.offsets[state];
    const std::size_t degree = table.offsets[state + 1] - begin;
    if (degree >= 16) {
        const double column_draw = uniform_open(rng) * degree;
        const std::size_t local = std::min(static_cast<std::size_t>(column_draw), degree - 1);
        const std::size_t alias_begin = table.alias_offsets[state];
        const std::size_t selected = uniform_open(rng) < table.alias_probability[alias_begin + local]
            ? local : table.alias_index[alias_begin + local];
        return begin + selected;
    }
    const double value = uniform_open(rng) * table.leaving_rates[state];
    return static_cast<std::size_t>(std::lower_bound(
        table.cumulative.begin() + static_cast<std::ptrdiff_t>(begin),
        table.cumulative.begin() + static_cast<std::ptrdiff_t>(begin + degree), value)
        - table.cumulative.begin());
}

RunResult simulate_run(const EventTable& table,
                       const std::vector<double>& state_cumulative,
                       const std::vector<double>& sample_times,
                       std::size_t maximum_events,
                       std::uint64_t seed,
                       bool store_trajectory) {
    std::mt19937_64 rng(seed);
    RunResult result;
    result.displacement_products.resize(sample_times.size());
    std::size_t state = sample_state(state_cumulative, rng);
    Vector3d displacement;
    if (store_trajectory) result.trajectory.push_back({0.0, state, displacement});
    double time = 0.0;
    double maximum_dwell = 0.0;
    std::size_t sample = 0;
    while (sample < sample_times.size()) {
        const double leaving = table.leaving_rates[state];
        if (!(leaving > 0.0)) {
            result.trapped = true;
            const Tensor product = outer_product(displacement);
            while (sample < sample_times.size()) result.displacement_products[sample++] = product;
            break;
        }
        const double dwell = -std::log(uniform_open(rng)) / leaving;
        const double event_time = time + dwell;
        const Tensor product = outer_product(displacement);
        while (sample < sample_times.size() && sample_times[sample] < event_time) {
            result.displacement_products[sample++] = product;
        }
        if (sample == sample_times.size()) break;
        const std::size_t event = sample_event(table, state, rng);
        displacement = displacement + table.jumps_m[event];
        state = table.targets[event];
        time = event_time;
        maximum_dwell = std::max(maximum_dwell, dwell);
        ++result.events;
        if (store_trajectory) result.trajectory.push_back({time, state, displacement});
        if (result.events >= maximum_events) {
            result.trapped = true;
            const Tensor final_product = outer_product(displacement);
            while (sample < sample_times.size()) result.displacement_products[sample++] = final_product;
            break;
        }
    }
    result.maximum_dwell_fraction = sample_times.back() > 0.0
        ? maximum_dwell / sample_times.back() : 0.0;
    return result;
}

double percentile(std::vector<double> values, double probability) {
    if (values.empty()) return 0.0;
    std::sort(values.begin(), values.end());
    const double position = probability * (values.size() - 1);
    const std::size_t low = static_cast<std::size_t>(std::floor(position));
    const std::size_t high = static_cast<std::size_t>(std::ceil(position));
    const double fraction = position - low;
    return values[low] * (1.0 - fraction) + values[high] * fraction;
}

std::pair<double, double> linear_fit(const std::vector<double>& x,
                                     const std::vector<double>& y,
                                     std::size_t begin) {
    const std::size_t count = x.size() - begin;
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    for (std::size_t i = begin; i < x.size(); ++i) {
        sx += x[i]; sy += y[i]; sxx += x[i] * x[i]; sxy += x[i] * y[i];
    }
    const double denominator = count * sxx - sx * sx;
    const double slope = denominator == 0.0 ? 0.0 : (count * sxy - sx * sy) / denominator;
    const double intercept = (sy - slope * sx) / count;
    return {slope, intercept};
}

std::string output_path(const std::string& prefix, const std::string& suffix) {
    return prefix.empty() ? suffix : prefix + "_" + suffix;
}

}  // namespace

std::size_t estimate_kmc_validation_memory_bytes(const KmcValidationOptions& options) {
    return options.runs * options.time_samples * sizeof(Tensor)
        + options.runs * sizeof(RunResult)
        + (options.store_full_trajectories
            ? options.runs * (options.target_events_per_run + 1) * sizeof(KmcTrajectoryPoint) : 0);
}

KmcValidationResult validate_diffusion_with_kmc(
    const std::vector<NetworkState>& states,
    const std::vector<NetworkEdge>& edges,
    const Matrix3d& cell_angstrom,
    const DiffusionTensorResult& analytical,
    const KmcValidationOptions& options) {
    if (options.runs < 2 || options.target_events_per_run == 0 || options.time_samples < 4
        || options.bootstrap_samples == 0 || options.threads <= 0
        || !(options.fit_start_fraction >= 0.0 && options.fit_start_fraction < 1.0)
        || options.relative_tolerance < 0.0) {
        throw std::invalid_argument("invalid KMC validation options");
    }
    if (options.target_events_per_run > std::numeric_limits<std::size_t>::max() / 100) {
        throw std::invalid_argument("KMC event request is too large");
    }
    const EventTable table = build_event_table(states, edges, cell_angstrom);
    std::vector<double> probabilities(states.size());
    double probability_sum = 0.0;
    for (std::size_t i = 0; i < states.size(); ++i) {
        if (!std::isfinite(states[i].equilibrium_probability)
            || states[i].equilibrium_probability < 0.0) {
            throw std::invalid_argument("KMC equilibrium probabilities must be finite and nonnegative");
        }
        probability_sum += states[i].equilibrium_probability;
        probabilities[i] = probability_sum;
    }
    if (!(probability_sum > 0.0)) throw std::invalid_argument("KMC equilibrium weight is zero");
    double mean_leaving_rate = 0.0;
    for (std::size_t i = 0; i < states.size(); ++i) {
        const double probability = states[i].equilibrium_probability / probability_sum;
        mean_leaving_rate += probability * table.leaving_rates[i];
    }
    if (!(mean_leaving_rate > 0.0)) throw std::invalid_argument("KMC network has no active events");

    KmcValidationResult result;
    result.horizon_s = options.target_events_per_run / mean_leaving_rate;
    result.seed = options.seed;
    result.bootstrap_samples = options.bootstrap_samples;
    result.block_count = std::min<std::size_t>(8, options.runs);
    result.estimated_memory_bytes = estimate_kmc_validation_memory_bytes(options);
#ifdef _OPENMP
    result.threads_used = std::min<int>(options.threads, static_cast<int>(options.runs));
#else
    result.threads_used = 1;
#endif
    std::vector<double> sample_times(options.time_samples);
    const double first = result.horizon_s / static_cast<double>(options.target_events_per_run);
    for (std::size_t i = 0; i < sample_times.size(); ++i) {
        const double fraction = static_cast<double>(i) / (sample_times.size() - 1);
        sample_times[i] = first * std::pow(result.horizon_s / first, fraction);
    }
    std::vector<RunResult> runs(options.runs);
    const std::size_t maximum_events = options.target_events_per_run * 100;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(result.threads_used)
#endif
    for (long long run = 0; run < static_cast<long long>(options.runs); ++run) {
        runs[static_cast<std::size_t>(run)] = simulate_run(
            table, probabilities, sample_times, maximum_events,
            splitmix64(options.seed + static_cast<std::uint64_t>(run)),
            options.store_full_trajectories);
    }

    result.completed_runs = options.runs;
    if (options.store_full_trajectories) {
        result.trajectories.resize(options.runs);
        for (std::size_t run = 0; run < options.runs; ++run) {
            result.trajectories[run] = std::move(runs[run].trajectory);
        }
    }
    result.time_samples.resize(sample_times.size());
    std::size_t trapped_runs = 0;
    std::size_t long_dwell_runs = 0;
    for (std::size_t sample = 0; sample < sample_times.size(); ++sample) {
        auto& output = result.time_samples[sample];
        output.time_s = sample_times[sample];
        for (const auto& run : runs) {
            for (int row = 0; row < 3; ++row) for (int column = 0; column < 3; ++column) {
                output.mean_displacement_product_m2[row][column]
                    += run.displacement_products[sample][row][column] / options.runs;
            }
        }
        for (int row = 0; row < 3; ++row) for (int column = 0; column < 3; ++column) {
            output.apparent_tensor_m2_per_s[row][column]
                = output.mean_displacement_product_m2[row][column] / (2.0 * sample_times[sample]);
        }
    }
    for (const auto& run : runs) {
        result.total_events += run.events;
        trapped_runs += run.trapped ? 1 : 0;
        long_dwell_runs += run.maximum_dwell_fraction > 0.25 ? 1 : 0;
    }

    for (int row = 0; row < 3; ++row) for (int column = 0; column < 3; ++column) {
        result.tensor_m2_per_s.value[row][column]
            = result.time_samples.back().apparent_tensor_m2_per_s[row][column];
    }
    std::vector<double> total_msd(sample_times.size());
    for (std::size_t i = 0; i < sample_times.size(); ++i) {
        total_msd[i] = result.time_samples[i].mean_displacement_product_m2[0][0]
                     + result.time_samples[i].mean_displacement_product_m2[1][1]
                     + result.time_samples[i].mean_displacement_product_m2[2][2];
    }
    auto fit_r_squared = [&](std::size_t begin) {
        const auto fit = linear_fit(sample_times, total_msd, begin);
        double local_mean = 0.0;
        for (std::size_t i = begin; i < total_msd.size(); ++i) local_mean += total_msd[i];
        local_mean /= total_msd.size() - begin;
        double local_residual = 0.0, local_total = 0.0;
        for (std::size_t i = begin; i < total_msd.size(); ++i) {
            const double predicted = fit.second + fit.first * sample_times[i];
            local_residual += std::pow(total_msd[i] - predicted, 2);
            local_total += std::pow(total_msd[i] - local_mean, 2);
        }
        return local_total > 0.0 ? 1.0 - local_residual / local_total : 1.0;
    };
    std::size_t fit_begin = 0;
    if (options.fit_start_fraction > 0.0) {
        fit_begin = static_cast<std::size_t>(
            std::floor(options.fit_start_fraction * (sample_times.size() - 1)));
    } else {
        fit_begin = sample_times.size() / 2;
        const std::size_t latest = sample_times.size() - 5;
        for (std::size_t candidate = 0; candidate <= latest; ++candidate) {
            const auto candidate_fit = linear_fit(sample_times, total_msd, candidate);
            if (candidate_fit.first >= 0.0 && fit_r_squared(candidate) >= 0.98) {
                fit_begin = candidate;
                break;
            }
        }
    }
    result.fit_start_s = sample_times[fit_begin];
    for (int row = 0; row < 3; ++row) for (int column = 0; column < 3; ++column) {
        std::vector<double> values(sample_times.size());
        for (std::size_t i = 0; i < values.size(); ++i) {
            values[i] = result.time_samples[i].mean_displacement_product_m2[row][column];
        }
        result.fitted_tensor_m2_per_s[row][column]
            = linear_fit(sample_times, values, fit_begin).first / 2.0;
    }
    const auto total_fit = linear_fit(sample_times, total_msd, fit_begin);
    double mean = 0.0;
    for (std::size_t i = fit_begin; i < total_msd.size(); ++i) mean += total_msd[i];
    mean /= total_msd.size() - fit_begin;
    double residual = 0.0, total = 0.0;
    for (std::size_t i = fit_begin; i < total_msd.size(); ++i) {
        const double predicted = total_fit.second + total_fit.first * sample_times[i];
        residual += std::pow(total_msd[i] - predicted, 2);
        total += std::pow(total_msd[i] - mean, 2);
    }
    result.total_msd_fit_r_squared = total > 0.0 ? 1.0 - residual / total : 1.0;

    // Contiguous, stable run blocks provide an independent error diagnostic.
    std::vector<Tensor> block_estimates(result.block_count);
    for (std::size_t block = 0; block < result.block_count; ++block) {
        const std::size_t begin = block * options.runs / result.block_count;
        const std::size_t end = (block + 1) * options.runs / result.block_count;
        for (std::size_t run = begin; run < end; ++run) {
            for (int row = 0; row < 3; ++row) for (int column = 0; column < 3; ++column) {
                block_estimates[block][row][column]
                    += runs[run].displacement_products.back()[row][column]
                     / (2.0 * result.horizon_s * (end - begin));
            }
        }
    }
    for (int row = 0; row < 3; ++row) for (int column = 0; column < 3; ++column) {
        double block_mean = 0.0;
        for (const Tensor& block : block_estimates) block_mean += block[row][column];
        block_mean /= result.block_count;
        double variance = 0.0;
        for (const Tensor& block : block_estimates) {
            variance += std::pow(block[row][column] - block_mean, 2);
        }
        result.block_standard_error_m2_per_s[row][column] = std::sqrt(
            variance / (result.block_count * (result.block_count - 1)));
    }

    std::mt19937_64 bootstrap_rng(splitmix64(options.seed ^ 0xd1b54a32d192ed03ULL));
    std::array<std::array<std::vector<double>, 3>, 3> bootstrap_values;
    for (std::size_t sample = 0; sample < options.bootstrap_samples; ++sample) {
        Tensor estimate = {};
        for (std::size_t draw = 0; draw < options.runs; ++draw) {
            const std::size_t selected = std::min<std::size_t>(
                static_cast<std::size_t>(uniform_open(bootstrap_rng) * options.runs),
                options.runs - 1);
            for (int row = 0; row < 3; ++row) for (int column = 0; column < 3; ++column) {
                estimate[row][column] += runs[selected].displacement_products.back()[row][column]
                    / (2.0 * result.horizon_s * options.runs);
            }
        }
        for (int row = 0; row < 3; ++row) for (int column = 0; column < 3; ++column) {
            bootstrap_values[row][column].push_back(estimate[row][column]);
        }
    }

    bool agreement = true;
    for (int row = 0; row < 3; ++row) for (int column = 0; column < 3; ++column) {
        result.tensor_m2_per_s.confidence_low[row][column]
            = percentile(bootstrap_values[row][column], 0.025);
        result.tensor_m2_per_s.confidence_high[row][column]
            = percentile(bootstrap_values[row][column], 0.975);
        const double exact = analytical.tensor_m2_per_s[row][column];
        const double estimate = result.tensor_m2_per_s.value[row][column];
        const double scale = std::max(std::abs(exact), 1.0e-40);
        result.relative_difference[row][column] = std::abs(estimate - exact) / scale;
        const double zero_threshold = std::max(1.0e-40, std::abs(analytical.trace_m2_per_s) * 1.0e-10);
        if (std::abs(exact) > zero_threshold) {
            const bool in_interval = exact >= result.tensor_m2_per_s.confidence_low[row][column]
                                  && exact <= result.tensor_m2_per_s.confidence_high[row][column];
            agreement = agreement && (in_interval
                || result.relative_difference[row][column] <= options.relative_tolerance);
        } else {
            const bool zero_in_interval = result.tensor_m2_per_s.confidence_low[row][column] <= 0.0
                                       && result.tensor_m2_per_s.confidence_high[row][column] >= 0.0;
            const double trace_scale = std::max(std::abs(analytical.trace_m2_per_s), 1.0e-40);
            agreement = agreement && (zero_in_interval
                || std::abs(estimate) <= options.relative_tolerance * trace_scale);
        }
    }
    result.within_statistical_error = agreement;
    if (trapped_runs > 0) result.warnings.push_back("one_or_more_runs_hit_a_nonleaving_state_or_event_cap");
    if (long_dwell_runs * 10 > options.runs) result.warnings.push_back("anomalously_long_state_residence_detected");
    if (result.total_events < options.runs * 100) result.warnings.push_back("insufficient_transition_count");
    if (result.total_msd_fit_r_squared < 0.95) result.warnings.push_back("MSD_diffusive_fit_R2_below_0.95");
    for (int axis = 0; axis < 3; ++axis) {
        if (analytical.tensor_m2_per_s[axis][axis] > 1.0e-40
            && result.tensor_m2_per_s.value[axis][axis] <= 0.0) {
            result.warnings.push_back("missing_periodic_displacement_along_diffusive_direction");
        }
    }
    result.converged = analytical.converged && trapped_runs == 0
        && result.total_events >= options.runs * 100
        && result.total_msd_fit_r_squared >= 0.95 && result.within_statistical_error;
    return result;
}

void write_kmc_validation_outputs(const std::string& output_prefix,
                                  const KmcValidationResult& result,
                                  const DiffusionTensorResult& analytical) {
    std::ofstream file(output_path(output_prefix, "kmc_validation.json"));
    if (!file) throw std::runtime_error("cannot write KMC validation JSON");
    file << std::scientific << std::setprecision(17);
    auto tensor = [&](const Tensor& value, const std::string& indent) {
        file << "[\n";
        for (int row = 0; row < 3; ++row) {
            file << indent << "  [" << value[row][0] << ", " << value[row][1]
                 << ", " << value[row][2] << "]" << (row == 2 ? "\n" : ",\n");
        }
        file << indent << "]";
    };
    file << "{\n  \"schema_version\": 1,\n  \"physical_quantity\": \"D_self_infinite\",\n"
         << "  \"method\": \"independent_continuous_time_kmc\",\n"
         << "  \"units\": \"m^2/s\",\n  \"converged\": " << (result.converged ? "true" : "false")
         << ",\n  \"within_statistical_error\": " << (result.within_statistical_error ? "true" : "false")
         << ",\n  \"runs\": " << result.completed_runs << ",\n  \"events\": " << result.total_events
         << ",\n  \"horizon_s\": " << result.horizon_s << ",\n  \"seed\": " << result.seed
         << ",\n  \"threads\": " << result.threads_used << ",\n  \"bootstrap_samples\": " << result.bootstrap_samples
         << ",\n  \"block_count\": " << result.block_count << ",\n  \"fit_start_s\": " << result.fit_start_s
         << ",\n  \"estimated_memory_bytes\": " << result.estimated_memory_bytes
         << ",\n  \"total_msd_fit_R2\": " << result.total_msd_fit_r_squared << ",\n"
         << "  \"analytical_tensor\": "; tensor(analytical.tensor_m2_per_s, "  ");
    file << ",\n  \"kmc_tensor\": "; tensor(result.tensor_m2_per_s.value, "  ");
    file << ",\n  \"confidence_95_low\": "; tensor(result.tensor_m2_per_s.confidence_low, "  ");
    file << ",\n  \"confidence_95_high\": "; tensor(result.tensor_m2_per_s.confidence_high, "  ");
    file << ",\n  \"relative_difference\": "; tensor(result.relative_difference, "  ");
    file << ",\n  \"fitted_tensor\": "; tensor(result.fitted_tensor_m2_per_s, "  ");
    file << ",\n  \"block_standard_error\": "; tensor(result.block_standard_error_m2_per_s, "  ");
    file << ",\n  \"warnings\": [";
    for (std::size_t i = 0; i < result.warnings.size(); ++i) {
        file << (i ? ", " : "") << '"' << result.warnings[i] << '"';
    }
    file << "]\n}\n";

    std::ofstream uncertainty(output_path(output_prefix, "uncertainty_report.json"));
    if (!uncertainty) throw std::runtime_error("cannot write KMC uncertainty JSON");
    uncertainty << std::scientific << std::setprecision(17)
        << "{\n  \"schema_version\": 1,\n  \"quantity\": \"D_self_infinite\",\n"
        << "  \"method\": \"run_bootstrap_95_percentile\",\n"
        << "  \"independent_runs\": " << result.completed_runs << ",\n"
        << "  \"bootstrap_samples\": " << result.bootstrap_samples << ",\n"
        << "  \"block_averaging_blocks\": " << result.block_count << ",\n"
        << "  \"fit_R2\": " << result.total_msd_fit_r_squared << ",\n"
        << "  \"converged\": " << (result.converged ? "true" : "false") << "\n}\n";

    std::ofstream series(output_path(output_prefix, "kmc_msd.csv"));
    if (!series) throw std::runtime_error("cannot write KMC MSD series");
    series << "time_s,MSD_x_m2,MSD_y_m2,MSD_z_m2,MSD_xy_m2,MSD_xz_m2,MSD_yz_m2,"
              "MSD_total_m2,D_xx_m2_per_s,D_yy_m2_per_s,D_zz_m2_per_s,"
              "D_xy_m2_per_s,D_xz_m2_per_s,D_yz_m2_per_s,total_fit_residual_m2\n";
    series << std::scientific << std::setprecision(17);
    std::vector<double> times, total_values;
    for (const auto& sample : result.time_samples) {
        times.push_back(sample.time_s);
        total_values.push_back(sample.mean_displacement_product_m2[0][0]
                             + sample.mean_displacement_product_m2[1][1]
                             + sample.mean_displacement_product_m2[2][2]);
    }
    const std::size_t fit_begin = static_cast<std::size_t>(std::lower_bound(
        times.begin(), times.end(), result.fit_start_s) - times.begin());
    const auto total_fit = linear_fit(times, total_values, fit_begin);
    for (std::size_t index = 0; index < result.time_samples.size(); ++index) {
        const auto& sample = result.time_samples[index];
        const auto& m = sample.mean_displacement_product_m2;
        const auto& d = sample.apparent_tensor_m2_per_s;
        const double residual = total_values[index]
            - (total_fit.second + total_fit.first * sample.time_s);
        series << sample.time_s << ',' << m[0][0] << ',' << m[1][1] << ',' << m[2][2]
               << ',' << m[0][1] << ',' << m[0][2] << ',' << m[1][2]
               << ',' << total_values[index]
               << ',' << d[0][0] << ',' << d[1][1] << ',' << d[2][2]
               << ',' << d[0][1] << ',' << d[0][2] << ',' << d[1][2]
               << ',' << residual << '\n';
    }
    if (!result.trajectories.empty()) {
        std::ofstream trajectories(output_path(output_prefix, "kmc_trajectories.csv"));
        if (!trajectories) throw std::runtime_error("cannot write KMC trajectories");
        trajectories << "run,event,time_s,state,dx_m,dy_m,dz_m\n"
                     << std::scientific << std::setprecision(17);
        for (std::size_t run = 0; run < result.trajectories.size(); ++run) {
            for (std::size_t event = 0; event < result.trajectories[run].size(); ++event) {
                const auto& point = result.trajectories[run][event];
                trajectories << run << ',' << event << ',' << point.time_s << ',' << point.state
                             << ',' << point.displacement_m.x << ',' << point.displacement_m.y
                             << ',' << point.displacement_m.z << '\n';
            }
        }
    }
}
