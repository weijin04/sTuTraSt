#include "ensemble_topology.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace {

std::vector<std::string> split(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ',')) fields.push_back(field);
    return fields;
}

double number(const std::string& text, const std::string& name) {
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value)) {
        throw std::runtime_error("invalid path topology field " + name);
    }
    return value;
}

int integer(const std::string& text, const std::string& name) {
    std::size_t consumed = 0;
    const long value = std::stol(text, &consumed);
    if (consumed != text.size()) throw std::runtime_error("invalid path topology field " + name);
    return static_cast<int>(value);
}

double distance(const Vector3d& left, const Vector3d& right) {
    const Vector3d delta = left - right;
    return std::sqrt(delta.x * delta.x + delta.y * delta.y + delta.z * delta.z);
}

double directed_hausdorff(const std::vector<Vector3d>& left,
                          const std::vector<Vector3d>& right) {
    double maximum = 0.0;
    for (const auto& point : left) {
        double nearest = std::numeric_limits<double>::infinity();
        for (const auto& candidate : right) nearest = std::min(nearest, distance(point, candidate));
        maximum = std::max(maximum, nearest);
    }
    return maximum;
}

double hausdorff(const std::vector<Vector3d>& left, const std::vector<Vector3d>& right) {
    return std::max(directed_hausdorff(left, right), directed_hausdorff(right, left));
}

double overlap(const std::vector<Vector3d>& left,
               const std::vector<Vector3d>& right,
               double threshold) {
    auto fraction = [&](const auto& source, const auto& target) {
        std::size_t matched = 0;
        for (const auto& point : source) {
            const bool close = std::any_of(target.begin(), target.end(), [&](const auto& candidate) {
                return distance(point, candidate) <= threshold;
            });
            matched += close ? 1 : 0;
        }
        return static_cast<double>(matched) / source.size();
    };
    return 0.5 * (fraction(left, right) + fraction(right, left));
}

double weighted_quantile(std::vector<std::pair<double, double>> values, double probability) {
    std::sort(values.begin(), values.end());
    double total = 0.0;
    for (const auto& value : values) total += value.second;
    const double target = probability * total;
    double cumulative = 0.0;
    for (const auto& value : values) {
        cumulative += value.second;
        if (cumulative >= target) return value.first;
    }
    return values.back().first;
}

std::string output_path(const std::string& prefix, const std::string& suffix) {
    return prefix.empty() ? suffix : prefix + "_" + suffix;
}

}  // namespace

EnsemblePathTopology read_ensemble_path_topology(
    const std::string& path_csv,
    const std::string& conformer_id,
    const std::string& probe,
    double temperature_K,
    double conformer_weight,
    const LegacyPathProcess& process,
    int candidate_rank) {
    std::ifstream file(path_csv);
    if (!file) throw std::runtime_error("cannot open ensemble path CSV: " + path_csv);
    std::string line;
    if (!std::getline(file, line)) throw std::runtime_error("ensemble path CSV is empty");
    const auto names = split(line);
    std::unordered_map<std::string, std::size_t> columns;
    for (std::size_t index = 0; index < names.size(); ++index) columns[names[index]] = index;
    for (const std::string required : {"cart_x", "cart_y", "cart_z", "image_a", "image_b",
             "image_c", "arc_length", "s_normalized", "energy_interpolated", "region_label",
             "basin_id", "ts_group_id"}) {
        if (columns.count(required) == 0) throw std::runtime_error("path CSV missing " + required);
    }
    EnsemblePathTopology result;
    result.conformer_id = conformer_id;
    result.probe = probe;
    result.temperature_K = temperature_K;
    result.conformer_weight = conformer_weight;
    result.process_id = process.row_id;
    result.candidate_rank = candidate_rank;
    result.rate_available = candidate_rank == 1;
    result.rate_per_s = result.rate_available
        ? process.rate_per_s : std::numeric_limits<double>::quiet_NaN();
    result.from_basin = process.from_basin_id;
    result.to_basin = process.to_basin_id;
    result.ts_group = process.ts_group_id;
    result.crossing = process.crossing;
    std::vector<Vector3d> absolute;
    std::vector<Vector3d> ts_points;
    int first_image_a = 0, first_image_b = 0, first_image_c = 0;
    int last_image_a = 0, last_image_b = 0, last_image_c = 0;
    bool first = true;
    while (std::getline(file, line)) {
        if (line.empty()) continue;
        const auto fields = split(line);
        if (fields.size() != names.size()) throw std::runtime_error("path CSV field count mismatch");
        auto field = [&](const std::string& name) -> const std::string& { return fields[columns.at(name)]; };
        const Vector3d point = {number(field("cart_x"), "cart_x"),
                                number(field("cart_y"), "cart_y"),
                                number(field("cart_z"), "cart_z")};
        absolute.push_back(point);
        const int image_a = integer(field("image_a"), "image_a");
        const int image_b = integer(field("image_b"), "image_b");
        const int image_c = integer(field("image_c"), "image_c");
        if (first) {
            first_image_a = image_a; first_image_b = image_b; first_image_c = image_c;
            first = false;
        }
        last_image_a = image_a; last_image_b = image_b; last_image_c = image_c;
        result.length_angstrom = number(field("arc_length"), "arc_length");
        const double energy = number(field("energy_interpolated"), "energy_interpolated");
        if (absolute.size() == 1 || energy > result.barrier_kjmol) {
            result.barrier_kjmol = energy;
            result.barrier_s = number(field("s_normalized"), "s_normalized");
        }
        if (field("region_label") == "TS") ts_points.push_back(point);
    }
    if (absolute.size() < 2 || ts_points.empty()) {
        throw std::runtime_error("ensemble topology path needs at least two points and one TS frame");
    }
    const PeriodicImage observed = {last_image_a - first_image_a,
                                    last_image_b - first_image_b,
                                    last_image_c - first_image_c};
    if (observed.a != process.crossing.a || observed.b != process.crossing.b
        || observed.c != process.crossing.c) {
        throw std::runtime_error("ensemble topology path crossing differs from process");
    }
    const Vector3d origin = absolute.front();
    for (const auto& point : absolute) result.relative_path_angstrom.push_back(point - origin);
    for (const auto& point : ts_points) result.ts_relative_centroid_angstrom =
        result.ts_relative_centroid_angstrom + (point - origin) * (1.0 / ts_points.size());
    return result;
}

PathTopologySimilarity compare_path_topologies(
    const EnsemblePathTopology& left,
    const EnsemblePathTopology& right) {
    PathTopologySimilarity result;
    result.compatible_connection
        = left.from_basin == right.from_basin
       && left.to_basin == right.to_basin
       && left.ts_group == right.ts_group
       && left.crossing.a == right.crossing.a
       && left.crossing.b == right.crossing.b
       && left.crossing.c == right.crossing.c;
    result.shape_threshold_angstrom = std::max(
        0.5, 0.1 * 0.5 * (left.length_angstrom + right.length_angstrom));
    result.hausdorff_angstrom = hausdorff(
        left.relative_path_angstrom, right.relative_path_angstrom);
    result.overlap_fraction = overlap(
        left.relative_path_angstrom, right.relative_path_angstrom,
        0.5 * result.shape_threshold_angstrom);
    result.ts_distance_angstrom = distance(
        left.ts_relative_centroid_angstrom, right.ts_relative_centroid_angstrom);
    result.relative_length_difference = std::abs(left.length_angstrom
        - right.length_angstrom) / std::max(left.length_angstrom,
                                             right.length_angstrom);
    result.barrier_position_difference = std::abs(left.barrier_s - right.barrier_s);
    result.same_topology = result.compatible_connection
        && result.hausdorff_angstrom <= result.shape_threshold_angstrom
        && result.overlap_fraction >= 0.7
        && result.ts_distance_angstrom <= result.shape_threshold_angstrom
        && result.relative_length_difference <= 0.25
        && result.barrier_position_difference <= 0.2;
    return result;
}

EnsembleTopologyResult cluster_ensemble_path_topologies(
    std::vector<EnsemblePathTopology> paths,
    const std::map<double, std::size_t>& conformer_counts,
    const std::map<double, double>& conformer_weight_sums) {
    std::stable_sort(paths.begin(), paths.end(), [](const auto& left, const auto& right) {
        if (left.temperature_K != right.temperature_K) return left.temperature_K < right.temperature_K;
        if (left.probe != right.probe) return left.probe < right.probe;
        if (left.conformer_id != right.conformer_id) return left.conformer_id < right.conformer_id;
        return left.process_id < right.process_id;
    });
    EnsembleTopologyResult result;
    result.paths = std::move(paths);
    for (std::size_t index = 0; index < result.paths.size(); ++index) {
        const auto& path = result.paths[index];
        bool assigned = false;
        for (auto& cluster : result.clusters) {
            const auto& representative = result.paths[cluster.path_indices.front()];
            if (path.temperature_K != representative.temperature_K || path.probe != representative.probe
                || path.from_basin != representative.from_basin || path.to_basin != representative.to_basin
                || path.crossing.a != representative.crossing.a
                || path.crossing.b != representative.crossing.b
                || path.crossing.c != representative.crossing.c) continue;
            const PathTopologySimilarity similarity
                = compare_path_topologies(path, representative);
            TopologyAssignment assignment;
            assignment.path_index = index;
            assignment.cluster_id = cluster.cluster_id;
            assignment.hausdorff_angstrom = similarity.hausdorff_angstrom;
            assignment.overlap_fraction = similarity.overlap_fraction;
            assignment.ts_distance_angstrom = similarity.ts_distance_angstrom;
            assignment.relative_length_difference
                = similarity.relative_length_difference;
            assignment.barrier_position_difference
                = similarity.barrier_position_difference;
            if (similarity.same_topology) {
                cluster.path_indices.push_back(index);
                result.assignments.push_back(assignment);
                assigned = true;
                break;
            }
        }
        if (!assigned) {
            EnsembleTopologyCluster cluster;
            cluster.cluster_id = result.clusters.size() + 1;
            cluster.path_indices.push_back(index);
            result.clusters.push_back(cluster);
            result.assignments.push_back({index, cluster.cluster_id, 0.0, 1.0, 0.0, 0.0, 0.0});
        }
    }
    for (auto& cluster : result.clusters) {
        const auto& representative = result.paths[cluster.path_indices.front()];
        struct ConformerAggregate {
            double weight = 0.0;
            double minimum_barrier = std::numeric_limits<double>::infinity();
            double total_parallel_rate = 0.0;
            bool rate_available = false;
        };
        std::map<std::string, ConformerAggregate> unique;
        for (const std::size_t index : cluster.path_indices) {
            const auto& path = result.paths[index];
            auto& aggregate = unique[path.conformer_id];
            aggregate.weight = path.conformer_weight;
            aggregate.minimum_barrier = std::min(aggregate.minimum_barrier, path.barrier_kjmol);
            if (path.rate_available) {
                aggregate.total_parallel_rate += path.rate_per_s;
                aggregate.rate_available = true;
            }
        }
        const double total_weight = conformer_weight_sums.at(representative.temperature_K);
        const double cluster_weight = std::accumulate(unique.begin(), unique.end(), 0.0,
            [](double sum, const auto& item) { return sum + item.second.weight; });
        cluster.conformer_fraction = static_cast<double>(unique.size())
                                   / conformer_counts.at(representative.temperature_K);
        cluster.weighted_probability = cluster_weight / total_weight;
        cluster.open_probability = cluster.weighted_probability;
        std::vector<std::pair<double, double>> barriers, rates;
        for (const auto& item : unique) {
            barriers.push_back({item.second.minimum_barrier, item.second.weight});
            if (item.second.rate_available) {
                rates.push_back({item.second.total_parallel_rate, item.second.weight});
            }
            cluster.barrier_mean_kjmol += item.second.weight * item.second.minimum_barrier;
            if (item.second.rate_available) {
                cluster.rate_mean_per_s
                    += item.second.weight * item.second.total_parallel_rate;
            }
        }
        cluster.barrier_mean_kjmol /= cluster_weight;
        cluster.barrier_low_kjmol = weighted_quantile(barriers, 0.025);
        cluster.barrier_high_kjmol = weighted_quantile(barriers, 0.975);
        if (rates.empty()) {
            cluster.rate_mean_per_s = std::numeric_limits<double>::quiet_NaN();
            cluster.rate_low_per_s = std::numeric_limits<double>::quiet_NaN();
            cluster.rate_high_per_s = std::numeric_limits<double>::quiet_NaN();
        } else {
            const double rate_weight = std::accumulate(
                rates.begin(), rates.end(), 0.0,
                [](double sum, const auto& item) { return sum + item.second; });
            cluster.rate_mean_per_s /= rate_weight;
            cluster.rate_low_per_s = weighted_quantile(rates, 0.025);
            cluster.rate_high_per_s = weighted_quantile(rates, 0.975);
        }
    }
    return result;
}

void write_ensemble_topology_outputs(const std::string& output_prefix,
                                     const EnsembleTopologyResult& result) {
    std::ofstream assignments(output_path(output_prefix, "topology_assignments.csv"));
    if (!assignments) throw std::runtime_error("cannot write topology assignments");
    assignments << "cluster_id,conformer_id,probe,temperature_K,process_id,candidate_rank,from_basin,to_basin,"
                   "ts_group,image_a,image_b,image_c,hausdorff_angstrom,overlap_fraction,"
                   "ts_distance_angstrom,relative_length_difference,barrier_position_difference\n"
                << std::scientific << std::setprecision(17);
    for (const auto& assignment : result.assignments) {
        const auto& path = result.paths[assignment.path_index];
        assignments << assignment.cluster_id << ',' << path.conformer_id << ',' << path.probe << ','
                    << path.temperature_K << ',' << path.process_id << ',' << path.candidate_rank
                    << ',' << path.from_basin << ','
                    << path.to_basin << ',' << path.ts_group << ',' << path.crossing.a << ','
                    << path.crossing.b << ',' << path.crossing.c << ','
                    << assignment.hausdorff_angstrom << ',' << assignment.overlap_fraction << ','
                    << assignment.ts_distance_angstrom << ',' << assignment.relative_length_difference
                    << ',' << assignment.barrier_position_difference << '\n';
    }
    std::ofstream clusters(output_path(output_prefix, "topology_clusters.csv"));
    if (!clusters) throw std::runtime_error("cannot write topology clusters");
    clusters << "cluster_id,conformer_fraction,weighted_probability,open_probability,"
                "barrier_mean_kjmol,barrier_interval_low_kjmol,barrier_interval_high_kjmol,"
                "rate_mean_per_s,rate_interval_low_per_s,rate_interval_high_per_s\n"
             << std::scientific << std::setprecision(17);
    for (const auto& cluster : result.clusters) {
        clusters << cluster.cluster_id << ',' << cluster.conformer_fraction << ','
                 << cluster.weighted_probability << ',' << cluster.open_probability << ','
                 << cluster.barrier_mean_kjmol << ',' << cluster.barrier_low_kjmol << ','
                 << cluster.barrier_high_kjmol << ',';
        if (std::isfinite(cluster.rate_mean_per_s)) {
            clusters << cluster.rate_mean_per_s << ',' << cluster.rate_low_per_s
                     << ',' << cluster.rate_high_per_s;
        } else {
            clusters << "not_computed,not_computed,not_computed";
        }
        clusters << '\n';
    }
}
