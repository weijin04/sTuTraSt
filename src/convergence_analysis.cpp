#include "convergence_analysis.h"

#include "sha256.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

#ifndef TUTRAST_GIT_COMMIT
#define TUTRAST_GIT_COMMIT "unknown"
#endif

namespace {

std::vector<std::string> split(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ',')) fields.push_back(field);
    if (!line.empty() && line.back() == ',') fields.emplace_back();
    return fields;
}

double number(const std::string& text, const std::string& field, int line) {
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value)) {
        throw std::runtime_error("convergence manifest line " + std::to_string(line)
                                 + " has invalid " + field);
    }
    return value;
}

int integer(const std::string& text, const std::string& field, int line) {
    std::size_t consumed = 0;
    const long value = std::stol(text, &consumed);
    if (consumed != text.size() || value < std::numeric_limits<int>::min()
        || value > std::numeric_limits<int>::max()) {
        throw std::runtime_error("convergence manifest line " + std::to_string(line)
                                 + " has invalid " + field);
    }
    return static_cast<int>(value);
}

double frobenius(const std::array<std::array<double, 3>, 3>& tensor) {
    double squared = 0.0;
    for (const auto& row : tensor) {
        for (double value : row) squared += value * value;
    }
    return std::sqrt(squared);
}

double tensor_difference(const std::array<std::array<double, 3>, 3>& left,
                         const std::array<std::array<double, 3>, 3>& right) {
    auto difference = left;
    for (int row = 0; row < 3; ++row) {
        for (int column = 0; column < 3; ++column) {
            difference[row][column] -= right[row][column];
        }
    }
    return frobenius(difference);
}

double relative_spread(double minimum, double maximum, double mean) {
    const double scale = std::max(std::abs(mean), std::numeric_limits<double>::min());
    return (maximum - minimum) / scale;
}

double isotropic_diffusion(const ConvergenceSample& sample) {
    return (sample.diffusion_tensor_m2_per_s[0][0]
          + sample.diffusion_tensor_m2_per_s[1][1]
          + sample.diffusion_tensor_m2_per_s[2][2]) / 3.0;
}

void json_string(std::ostream& output, const std::string& value) {
    output << '"';
    for (const char character : value) {
        if (character == '"' || character == '\\') output << '\\';
        output << character;
    }
    output << '"';
}

void write_tensor(std::ostream& output,
                  const std::array<std::array<double, 3>, 3>& tensor) {
    output << '[';
    for (int row = 0; row < 3; ++row) {
        if (row != 0) output << ',';
        output << '[' << tensor[row][0] << ',' << tensor[row][1]
               << ',' << tensor[row][2] << ']';
    }
    output << ']';
}

std::string output_path(const std::string& prefix, const std::string& suffix) {
    return prefix.empty() ? suffix : prefix + '_' + suffix;
}

}  // namespace

std::vector<ConvergenceSample> read_convergence_manifest(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open convergence manifest: " + path);
    std::string line;
    if (!std::getline(file, line)) throw std::runtime_error("convergence manifest is empty");
    const std::vector<std::string> names = split(line);
    std::map<std::string, std::size_t> columns;
    for (std::size_t index = 0; index < names.size(); ++index) {
        if (!columns.emplace(names[index], index).second) {
            throw std::runtime_error("duplicate convergence column: " + names[index]);
        }
    }
    const std::vector<std::string> required = {
        "setting_id", "probe", "grid_spacing_angstrom", "energy_step_kjmol",
        "energy_cutoff_kjmol", "neighbors", "smooth_tolerance_kjmol",
        "interpolation_method", "potential_model_version",
        "BT_kjmol", "barrier_kjmol", "rate_per_s",
        "D_xx", "D_xy", "D_xz", "D_yx", "D_yy", "D_yz",
        "D_zx", "D_zy", "D_zz", "path_topology_id",
        "force_field_id", "charge_version"};
    for (const std::string& name : required) {
        if (columns.count(name) == 0) {
            throw std::runtime_error("convergence manifest missing column: " + name);
        }
    }
    std::vector<ConvergenceSample> samples;
    int line_number = 1;
    while (std::getline(file, line)) {
        ++line_number;
        if (line.empty()) continue;
        const std::vector<std::string> fields = split(line);
        if (fields.size() != names.size()) {
            throw std::runtime_error("convergence manifest field-count mismatch at line "
                                     + std::to_string(line_number));
        }
        auto field = [&](const std::string& name) -> const std::string& {
            return fields[columns.at(name)];
        };
        ConvergenceSample sample;
        sample.setting_id = field("setting_id");
        sample.probe = field("probe");
        sample.grid_spacing_angstrom = number(
            field("grid_spacing_angstrom"), "grid_spacing_angstrom", line_number);
        sample.energy_step_kjmol = number(
            field("energy_step_kjmol"), "energy_step_kjmol", line_number);
        sample.energy_cutoff_kjmol = number(
            field("energy_cutoff_kjmol"), "energy_cutoff_kjmol", line_number);
        sample.neighbors = integer(field("neighbors"), "neighbors", line_number);
        sample.smoothing_tolerance_kjmol = number(
            field("smooth_tolerance_kjmol"), "smooth_tolerance_kjmol", line_number);
        sample.interpolation_method = field("interpolation_method");
        sample.potential_model_version = field("potential_model_version");
        sample.breakthrough_energy_kjmol = number(
            field("BT_kjmol"), "BT_kjmol", line_number);
        sample.barrier_kjmol = number(field("barrier_kjmol"), "barrier_kjmol", line_number);
        sample.rate_per_s = number(field("rate_per_s"), "rate_per_s", line_number);
        const std::array<std::string, 9> tensor_names = {
            "D_xx", "D_xy", "D_xz", "D_yx", "D_yy", "D_yz",
            "D_zx", "D_zy", "D_zz"};
        for (int index = 0; index < 9; ++index) {
            sample.diffusion_tensor_m2_per_s[index / 3][index % 3] = number(
                field(tensor_names[index]), tensor_names[index], line_number);
        }
        sample.path_topology_id = field("path_topology_id");
        sample.force_field_id = field("force_field_id");
        sample.charge_version = field("charge_version");
        if (sample.setting_id.empty() || sample.path_topology_id.empty()
            || (sample.probe != "Kr" && sample.probe != "Xe")
            || sample.grid_spacing_angstrom <= 0.0 || sample.energy_step_kjmol < 0.0
            || sample.energy_cutoff_kjmol < 0.0 || sample.smoothing_tolerance_kjmol < 0.0
            || (sample.neighbors != 6 && sample.neighbors != 18 && sample.neighbors != 26)
            || sample.rate_per_s < 0.0 || sample.interpolation_method.empty()
            || sample.potential_model_version.empty() || sample.force_field_id.empty()
            || sample.charge_version.empty()) {
            throw std::runtime_error("invalid convergence sample at line "
                                     + std::to_string(line_number));
        }
        samples.push_back(std::move(sample));
    }
    if (samples.empty()) throw std::runtime_error("convergence manifest has no samples");
    return samples;
}

ConvergenceResult analyze_convergence(
    std::vector<ConvergenceSample> samples,
    const ConvergenceThresholds& thresholds) {
    if (thresholds.breakthrough_absolute_kjmol < 0.0
        || thresholds.barrier_absolute_kjmol < 0.0
        || thresholds.rate_relative < 0.0
        || thresholds.diffusion_tensor_relative < 0.0) {
        throw std::invalid_argument("convergence thresholds must be nonnegative");
    }
    if (samples.empty()) throw std::invalid_argument("convergence samples cannot be empty");
    std::set<std::pair<std::string, std::string>> unique_samples;
    std::set<std::string> force_fields;
    for (const auto& sample : samples) {
        if (!unique_samples.emplace(sample.setting_id, sample.probe).second) {
            throw std::invalid_argument(
                "duplicate convergence setting/probe pair: "
                + sample.setting_id + "/" + sample.probe);
        }
        force_fields.insert(sample.force_field_id);
        for (int row = 0; row < 3; ++row) {
            if (sample.diffusion_tensor_m2_per_s[row][row] < 0.0) {
                throw std::invalid_argument("diffusion tensor diagonal cannot be negative");
            }
            for (int column = row + 1; column < 3; ++column) {
                const double left = sample.diffusion_tensor_m2_per_s[row][column];
                const double right = sample.diffusion_tensor_m2_per_s[column][row];
                const double scale = std::max({1.0e-300, std::abs(left), std::abs(right)});
                if (std::abs(left - right) > 1.0e-10 * scale) {
                    throw std::invalid_argument("diffusion tensor must be symmetric");
                }
            }
        }
    }
    if (force_fields.size() != 1
        || (*force_fields.begin() != "UFF+Greathouse/uff-greathouse-v1"
            && *force_fields.begin() != "UFF+Greathouse")) {
        throw std::invalid_argument(
            "convergence samples must use the unified UFF+Greathouse force field");
    }
    std::stable_sort(samples.begin(), samples.end(), [](const auto& left, const auto& right) {
        if (left.probe != right.probe) return left.probe < right.probe;
        return left.setting_id < right.setting_id;
    });
    ConvergenceResult result;
    result.samples = std::move(samples);
    result.force_field_id = *force_fields.begin();
    std::set<std::string> charge_versions;
    for (const auto& sample : result.samples) {
        charge_versions.insert(sample.charge_version);
    }
    result.charge_versions.assign(charge_versions.begin(), charge_versions.end());
    std::map<std::string, std::vector<const ConvergenceSample*>> by_probe;
    for (const auto& sample : result.samples) by_probe[sample.probe].push_back(&sample);
    for (const auto& [probe, values] : by_probe) {
        ProbeConvergenceResult summary;
        summary.probe = probe;
        summary.sample_count = values.size();
        summary.breakthrough_min_kjmol = std::numeric_limits<double>::infinity();
        summary.breakthrough_max_kjmol = -std::numeric_limits<double>::infinity();
        summary.barrier_min_kjmol = std::numeric_limits<double>::infinity();
        summary.barrier_max_kjmol = -std::numeric_limits<double>::infinity();
        summary.rate_min_per_s = std::numeric_limits<double>::infinity();
        summary.rate_max_per_s = -std::numeric_limits<double>::infinity();
        for (auto& row : summary.diffusion_min_m2_per_s) {
            row.fill(std::numeric_limits<double>::infinity());
        }
        for (auto& row : summary.diffusion_max_m2_per_s) {
            row.fill(-std::numeric_limits<double>::infinity());
        }
        std::set<std::string> topologies;
        for (const ConvergenceSample* sample : values) {
            summary.breakthrough_min_kjmol = std::min(
                summary.breakthrough_min_kjmol, sample->breakthrough_energy_kjmol);
            summary.breakthrough_max_kjmol = std::max(
                summary.breakthrough_max_kjmol, sample->breakthrough_energy_kjmol);
            summary.barrier_min_kjmol = std::min(summary.barrier_min_kjmol, sample->barrier_kjmol);
            summary.barrier_max_kjmol = std::max(summary.barrier_max_kjmol, sample->barrier_kjmol);
            summary.rate_min_per_s = std::min(summary.rate_min_per_s, sample->rate_per_s);
            summary.rate_max_per_s = std::max(summary.rate_max_per_s, sample->rate_per_s);
            summary.barrier_mean_kjmol += sample->barrier_kjmol;
            summary.rate_mean_per_s += sample->rate_per_s;
            topologies.insert(sample->path_topology_id);
            for (int row = 0; row < 3; ++row) {
                for (int column = 0; column < 3; ++column) {
                    const double value = sample->diffusion_tensor_m2_per_s[row][column];
                    summary.diffusion_mean_m2_per_s[row][column] += value;
                    summary.diffusion_min_m2_per_s[row][column] = std::min(
                        summary.diffusion_min_m2_per_s[row][column], value);
                    summary.diffusion_max_m2_per_s[row][column] = std::max(
                        summary.diffusion_max_m2_per_s[row][column], value);
                }
            }
        }
        summary.barrier_mean_kjmol /= values.size();
        summary.rate_mean_per_s /= values.size();
        for (auto& row : summary.diffusion_mean_m2_per_s) {
            for (double& value : row) value /= values.size();
        }
        summary.rate_relative_spread = relative_spread(
            summary.rate_min_per_s, summary.rate_max_per_s, summary.rate_mean_per_s);
        double maximum_tensor_difference = 0.0;
        for (const ConvergenceSample* sample : values) {
            maximum_tensor_difference = std::max(
                maximum_tensor_difference,
                tensor_difference(sample->diffusion_tensor_m2_per_s,
                                  summary.diffusion_mean_m2_per_s));
        }
        summary.diffusion_relative_spread = maximum_tensor_difference
            / std::max(frobenius(summary.diffusion_mean_m2_per_s),
                       std::numeric_limits<double>::min());
        summary.breakthrough_converged = summary.breakthrough_max_kjmol
            - summary.breakthrough_min_kjmol <= thresholds.breakthrough_absolute_kjmol;
        summary.barrier_converged = summary.barrier_max_kjmol
            - summary.barrier_min_kjmol <= thresholds.barrier_absolute_kjmol;
        summary.rate_converged = summary.rate_relative_spread <= thresholds.rate_relative;
        summary.diffusion_tensor_converged = summary.diffusion_relative_spread
            <= thresholds.diffusion_tensor_relative;
        summary.path_topology_stable = topologies.size() == 1;
        summary.converged = values.size() >= 2 && summary.breakthrough_converged
            && summary.barrier_converged && summary.rate_converged
            && summary.diffusion_tensor_converged && summary.path_topology_stable;
        if (values.size() < 2) summary.warnings.push_back("fewer_than_two_settings");
        if (!summary.breakthrough_converged) summary.warnings.push_back("BT_not_converged");
        if (!summary.barrier_converged) summary.warnings.push_back("barrier_not_converged");
        if (!summary.rate_converged) summary.warnings.push_back("rate_not_converged");
        if (!summary.diffusion_tensor_converged) summary.warnings.push_back("D_tensor_not_converged");
        if (!summary.path_topology_stable) summary.warnings.push_back("path_topology_changed");
        if (values.size() < 2) {
            summary.confidence_level = "E";
            summary.confidence_basis = "insufficient convergence settings";
        } else if (summary.converged) {
            summary.confidence_level = "B";
            summary.confidence_basis = "single force field with numerical and topology convergence";
        } else {
            summary.confidence_level = "D";
            summary.confidence_basis = "one or more numerical or topology checks failed";
        }
        result.probes.push_back(std::move(summary));
    }
    std::map<std::string, std::map<std::string, const ConvergenceSample*>> paired;
    for (const auto& sample : result.samples) paired[sample.setting_id][sample.probe] = &sample;
    int positive = 0;
    int negative = 0;
    std::map<std::string, std::pair<int, int>> signs_by_charge;
    for (const auto& [unused, probes] : paired) {
        (void)unused;
        if (probes.count("Kr") == 0 || probes.count("Xe") == 0) continue;
        ++result.paired_Kr_Xe_settings;
        const double difference = isotropic_diffusion(*probes.at("Kr"))
                                - isotropic_diffusion(*probes.at("Xe"));
        if (difference > 0.0) {
            ++positive;
            if (probes.at("Kr")->charge_version == probes.at("Xe")->charge_version) {
                ++signs_by_charge[probes.at("Kr")->charge_version].first;
            }
        } else if (difference < 0.0) {
            ++negative;
            if (probes.at("Kr")->charge_version == probes.at("Xe")->charge_version) {
                ++signs_by_charge[probes.at("Kr")->charge_version].second;
            }
        }
    }
    const int signed_pairs = positive + negative;
    if (signed_pairs == 0) {
        result.sign_stability_Kr_vs_Xe = "undetermined";
    } else if (positive == 0 || negative == 0) {
        result.sign_stability_Kr_vs_Xe = "stable";
    } else if (signs_by_charge.size() > 1) {
        bool every_charge_consistent = true;
        bool charge_positive = false;
        bool charge_negative = false;
        for (const auto& [unused, signs] : signs_by_charge) {
            (void)unused;
            if (signs.first != 0 && signs.second != 0) every_charge_consistent = false;
            charge_positive = charge_positive || signs.first != 0;
            charge_negative = charge_negative || signs.second != 0;
        }
        result.sign_stability_Kr_vs_Xe
            = every_charge_consistent && charge_positive && charge_negative
            ? "model_dependent" : "parameter_sensitive";
    } else if (std::max(positive, negative) >= static_cast<int>(std::ceil(0.75 * signed_pairs))) {
        result.sign_stability_Kr_vs_Xe = "mostly_stable";
    } else {
        result.sign_stability_Kr_vs_Xe = "parameter_sensitive";
    }
    result.all_converged = !result.probes.empty()
        && std::all_of(result.probes.begin(), result.probes.end(),
                       [](const auto& probe) { return probe.converged; });
    return result;
}

void write_convergence_outputs(const std::string& output_prefix,
                               const std::string& manifest_path,
                               const ConvergenceResult& result,
                               const ConvergenceThresholds& thresholds) {
    std::ofstream report(output_path(output_prefix, "convergence_report.json"));
    if (!report) throw std::runtime_error("cannot write convergence report");
    report << std::scientific << std::setprecision(17)
           << "{\n  \"schema_version\":1,\n  \"manifest_path\":";
    json_string(report, manifest_path);
    report << ",\n  \"manifest_sha256\":";
    json_string(report, sha256_file(manifest_path));
    report << ",\n  \"code_version\":\"2.0.0-dev\",\n  \"git_commit\":";
    json_string(report, TUTRAST_GIT_COMMIT);
    report << ",\n  \"compiler\":";
    json_string(report, __VERSION__);
    report << ",\n  \"force_field_id\":";
    json_string(report, result.force_field_id);
    report << ",\n  \"charge_versions\":[";
    for (std::size_t index = 0; index < result.charge_versions.size(); ++index) {
        if (index != 0) report << ',';
        json_string(report, result.charge_versions[index]);
    }
    report << "],\n";
    report << "  \"units\":{\"energy\":\"kJ/mol\",\"length\":\"angstrom\","
              "\"rate\":\"1/s\",\"diffusion\":\"m2/s\"},\n"
           << "  \"thresholds\":{\"BT_absolute_kjmol\":"
           << thresholds.breakthrough_absolute_kjmol
           << ",\"barrier_absolute_kjmol\":" << thresholds.barrier_absolute_kjmol
           << ",\"rate_relative\":" << thresholds.rate_relative
           << ",\"diffusion_tensor_relative\":"
           << thresholds.diffusion_tensor_relative << "},\n"
           << "  \"all_converged\":" << (result.all_converged ? "true" : "false")
           << ",\n  \"sign_stability_Kr_vs_Xe\":";
    json_string(report, result.sign_stability_Kr_vs_Xe);
    report << ",\n  \"paired_Kr_Xe_settings\":" << result.paired_Kr_Xe_settings
           << ",\n  \"probes\":[";
    for (std::size_t index = 0; index < result.probes.size(); ++index) {
        if (index != 0) report << ',';
        const auto& probe = result.probes[index];
        report << "{\"probe\":";
        json_string(report, probe.probe);
        report << ",\"sample_count\":" << probe.sample_count
               << ",\"BT_convergence\":"
               << (probe.breakthrough_converged ? "true" : "false")
               << ",\"barrier_convergence\":"
               << (probe.barrier_converged ? "true" : "false")
               << ",\"rate_convergence\":"
               << (probe.rate_converged ? "true" : "false")
               << ",\"diffusion_tensor_convergence\":"
               << (probe.diffusion_tensor_converged ? "true" : "false")
               << ",\"path_topology_stability\":"
               << (probe.path_topology_stable ? "true" : "false")
               << ",\"converged\":" << (probe.converged ? "true" : "false")
               << ",\"confidence_level\":";
        json_string(report, probe.confidence_level);
        report << ",\"confidence_basis\":";
        json_string(report, probe.confidence_basis);
        report
               << ",\"barrier_mean\":" << probe.barrier_mean_kjmol
               << ",\"barrier_interval\":[" << probe.barrier_min_kjmol << ','
               << probe.barrier_max_kjmol << ']'
               << ",\"rate_mean\":" << probe.rate_mean_per_s
               << ",\"rate_interval\":[" << probe.rate_min_per_s << ','
               << probe.rate_max_per_s << ']'
               << ",\"D_tensor_mean\":";
        write_tensor(report, probe.diffusion_mean_m2_per_s);
        report << ",\"D_tensor_interval_min\":";
        write_tensor(report, probe.diffusion_min_m2_per_s);
        report << ",\"D_tensor_interval_max\":";
        write_tensor(report, probe.diffusion_max_m2_per_s);
        report << ",\"rate_relative_spread\":" << probe.rate_relative_spread
               << ",\"diffusion_relative_spread\":"
               << probe.diffusion_relative_spread << ",\"warnings\":[";
        for (std::size_t warning = 0; warning < probe.warnings.size(); ++warning) {
            if (warning != 0) report << ',';
            json_string(report, probe.warnings[warning]);
        }
        report << "]}";
    }
    report << "]\n}\n";

    std::ofstream samples(output_path(output_prefix, "convergence_samples.csv"));
    if (!samples) throw std::runtime_error("cannot write normalized convergence samples");
    samples << "setting_id,probe,grid_spacing_angstrom,energy_step_kjmol,"
               "energy_cutoff_kjmol,neighbors,smooth_tolerance_kjmol,interpolation_method,"
               "potential_model_version,BT_kjmol,"
               "barrier_kjmol,rate_per_s,D_xx,D_xy,D_xz,D_yx,D_yy,D_yz,D_zx,D_zy,D_zz,"
               "path_topology_id,force_field_id,charge_version\n"
            << std::scientific << std::setprecision(17);
    for (const auto& sample : result.samples) {
        samples << sample.setting_id << ',' << sample.probe << ','
                << sample.grid_spacing_angstrom << ',' << sample.energy_step_kjmol << ','
                << sample.energy_cutoff_kjmol << ',' << sample.neighbors << ','
                << sample.smoothing_tolerance_kjmol << ',' << sample.interpolation_method
                << ',' << sample.potential_model_version << ','
                << sample.breakthrough_energy_kjmol << ',' << sample.barrier_kjmol << ','
                << sample.rate_per_s;
        for (const auto& row : sample.diffusion_tensor_m2_per_s) {
            for (double value : row) samples << ',' << value;
        }
        samples << ',' << sample.path_topology_id << ',' << sample.force_field_id
                << ',' << sample.charge_version << '\n';
    }
}
