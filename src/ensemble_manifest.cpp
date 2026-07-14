#include "ensemble_manifest.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace {

std::vector<std::string> parse_csv_row(const std::string& line, std::size_t line_number) {
    std::vector<std::string> fields;
    std::string field;
    bool quoted = false;
    for (std::size_t index = 0; index < line.size(); ++index) {
        const char character = line[index];
        if (quoted) {
            if (character == '"') {
                if (index + 1 < line.size() && line[index + 1] == '"') {
                    field.push_back('"');
                    ++index;
                } else {
                    quoted = false;
                }
            } else {
                field.push_back(character);
            }
        } else if (character == ',' ) {
            fields.push_back(field);
            field.clear();
        } else if (character == '"' && field.empty()) {
            quoted = true;
        } else {
            field.push_back(character);
        }
    }
    if (quoted) {
        throw std::runtime_error("unterminated CSV quote at manifest line "
                                 + std::to_string(line_number));
    }
    fields.push_back(field);
    for (std::string& value : fields) {
        const auto first = value.find_first_not_of(" \t\r");
        const auto last = value.find_last_not_of(" \t\r");
        value = first == std::string::npos ? std::string{} : value.substr(first, last - first + 1);
    }
    return fields;
}

double finite_number(const std::string& text, const std::string& name, std::size_t line) {
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value)) {
        throw std::runtime_error("invalid " + name + " at manifest line " + std::to_string(line));
    }
    return value;
}

std::string resolve_regular_file(const std::filesystem::path& directory,
                                 const std::string& value,
                                 const std::string& column,
                                 std::size_t line) {
    if (value.empty()) {
        throw std::runtime_error("empty " + column + " at manifest line " + std::to_string(line));
    }
    std::filesystem::path path(value);
    if (path.is_relative()) path = directory / path;
    path = std::filesystem::weakly_canonical(path);
    if (!std::filesystem::is_regular_file(path)) {
        throw std::runtime_error(column + " is not a regular file at manifest line "
                                 + std::to_string(line) + ": " + path.string());
    }
    return path.string();
}

}  // namespace

EnsembleManifest read_ensemble_manifest(const std::string& path, bool normalize_weights) {
    const std::filesystem::path source = std::filesystem::absolute(path);
    std::ifstream input(source);
    if (!input) throw std::runtime_error("cannot open ensemble manifest: " + source.string());
    std::string line;
    if (!std::getline(input, line)) throw std::runtime_error("ensemble manifest is empty");
    const std::vector<std::string> columns = parse_csv_row(line, 1);
    std::unordered_map<std::string, std::size_t> header;
    for (std::size_t index = 0; index < columns.size(); ++index) {
        if (columns[index].empty() || !header.emplace(columns[index], index).second) {
            throw std::runtime_error("empty or duplicate ensemble manifest column");
        }
    }
    for (const std::string required : {
             "conformer_id", "structure_file", "grid_file", "weight", "temperature"}) {
        if (header.count(required) == 0) {
            throw std::runtime_error("ensemble manifest missing required column: " + required);
        }
    }
    EnsembleManifest manifest;
    manifest.source_path = std::filesystem::weakly_canonical(source).string();
    manifest.weights_normalized = normalize_weights;
    const std::filesystem::path directory = source.parent_path();
    std::set<std::pair<std::string, double>> identities;
    std::size_t line_number = 1;
    while (std::getline(input, line)) {
        ++line_number;
        if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
        const std::vector<std::string> fields = parse_csv_row(line, line_number);
        if (fields.size() != columns.size()) {
            throw std::runtime_error("manifest field count mismatch at line "
                                     + std::to_string(line_number));
        }
        auto value = [&](const std::string& column) -> const std::string& {
            return fields[header.at(column)];
        };
        ConformerManifestRow row;
        row.conformer_id = value("conformer_id");
        if (!std::regex_match(row.conformer_id, std::regex("[A-Za-z0-9_.-]+"))) {
            throw std::runtime_error("unsafe or empty conformer_id at manifest line "
                                     + std::to_string(line_number));
        }
        row.original_weight = finite_number(value("weight"), "weight", line_number);
        row.temperature_K = finite_number(value("temperature"), "temperature", line_number);
        if (row.original_weight < 0.0 || row.temperature_K <= 0.0) {
            throw std::runtime_error("manifest weights must be nonnegative and temperatures positive");
        }
        if (!identities.emplace(row.conformer_id, row.temperature_K).second) {
            throw std::runtime_error("duplicate conformer_id/temperature manifest row: "
                                     + row.conformer_id);
        }
        row.structure_file = resolve_regular_file(
            directory, value("structure_file"), "structure_file", line_number);
        row.grid_file = resolve_regular_file(
            directory, value("grid_file"), "grid_file", line_number);
        for (const std::string& column : columns) {
            if (column == "conformer_id" || column == "structure_file" || column == "grid_file"
                || column == "weight" || column == "temperature" || value(column).empty()) {
                continue;
            }
            if (column.size() >= 5 && column.substr(column.size() - 5) == "_file") {
                row.optional_files[column] = resolve_regular_file(
                    directory, value(column), column, line_number);
            }
        }
        if (row.original_weight == 0.0) {
            manifest.zero_weight_conformer_ids.push_back(row.conformer_id);
            continue;
        }
        row.effective_weight = row.original_weight;
        manifest.rows.push_back(std::move(row));
    }
    if (manifest.rows.empty()) {
        throw std::runtime_error("ensemble manifest has no positive-weight conformers");
    }
    std::map<double, double> sums;
    for (const auto& row : manifest.rows) sums[row.temperature_K] += row.original_weight;
    for (const auto& [temperature, sum] : sums) {
        if (std::abs(sum - 1.0) > 1.0e-10) {
            std::ostringstream warning;
            warning << "weights_at_" << temperature << "_K_sum_to_" << sum;
            manifest.warnings.push_back(warning.str());
        }
        if (normalize_weights) {
            for (auto& row : manifest.rows) {
                if (row.temperature_K == temperature) row.effective_weight /= sum;
            }
        }
    }
    return manifest;
}
