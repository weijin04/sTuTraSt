#include "framework_io.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>

namespace {

std::string trim(const std::string& input) {
    const auto first = input.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return {};
    const auto last = input.find_last_not_of(" \t\r\n");
    return input.substr(first, last - first + 1);
}

std::vector<std::string> tokens(const std::string& input) {
    std::vector<std::string> result;
    std::string current;
    char quote = 0;
    for (char character : input) {
        if (quote != 0) {
            if (character == quote) quote = 0;
            else current.push_back(character);
        } else if (character == '\'' || character == '"') {
            quote = character;
        } else if (std::isspace(static_cast<unsigned char>(character))) {
            if (!current.empty()) {
                result.push_back(current);
                current.clear();
            }
        } else if (character == '#') {
            break;
        } else {
            current.push_back(character);
        }
    }
    if (quote != 0) throw std::runtime_error("unterminated CIF quote");
    if (!current.empty()) result.push_back(current);
    return result;
}

double number(std::string value, const std::string& context) {
    if (value == "." || value == "?") {
        throw std::runtime_error("missing CIF numeric value for " + context);
    }
    const auto uncertainty = value.find('(');
    if (uncertainty != std::string::npos) value.resize(uncertainty);
    std::size_t consumed = 0;
    const double result = std::stod(value, &consumed);
    if (consumed != value.size() || !std::isfinite(result)) {
        throw std::runtime_error("invalid CIF numeric value for " + context);
    }
    return result;
}

std::string element(std::string input) {
    const auto first = std::find_if(input.begin(), input.end(), [](unsigned char value) {
        return std::isalpha(value) != 0;
    });
    if (first == input.end()) return {};
    std::string result(1, static_cast<char>(std::toupper(
        static_cast<unsigned char>(*first))));
    const auto second = std::next(first);
    if (second != input.end() && std::islower(static_cast<unsigned char>(*second))) {
        result.push_back(*second);
    }
    return result;
}

Matrix3d cell_matrix(double a, double b, double c,
                     double alpha_degrees, double beta_degrees,
                     double gamma_degrees) {
    constexpr double pi = 3.14159265358979323846;
    const double alpha = alpha_degrees * pi / 180.0;
    const double beta = beta_degrees * pi / 180.0;
    const double gamma = gamma_degrees * pi / 180.0;
    const double sin_gamma = std::sin(gamma);
    if (a <= 0.0 || b <= 0.0 || c <= 0.0 || std::abs(sin_gamma) < 1.0e-12) {
        throw std::runtime_error("invalid CIF cell lengths or gamma angle");
    }
    const double cx = c * std::cos(beta);
    const double cy = c * (std::cos(alpha) - std::cos(beta) * std::cos(gamma))
                    / sin_gamma;
    const double cz_squared = c * c - cx * cx - cy * cy;
    if (cz_squared <= 0.0) throw std::runtime_error("invalid CIF cell metric");
    return {{{a, b * std::cos(gamma), cx},
             {0.0, b * sin_gamma, cy},
             {0.0, 0.0, std::sqrt(cz_squared)}}};
}

Vector3d multiply(const Matrix3d& matrix, const Vector3d& vector) {
    return {
        matrix[0][0] * vector.x + matrix[0][1] * vector.y + matrix[0][2] * vector.z,
        matrix[1][0] * vector.x + matrix[1][1] * vector.y + matrix[1][2] * vector.z,
        matrix[2][0] * vector.x + matrix[2][1] * vector.y + matrix[2][2] * vector.z};
}

double norm(const Vector3d& value) {
    return std::sqrt(value.x * value.x + value.y * value.y + value.z * value.z);
}

Vector3d cross(const Vector3d& left, const Vector3d& right) {
    return {left.y * right.z - left.z * right.y,
            left.z * right.x - left.x * right.z,
            left.x * right.y - left.y * right.x};
}

std::array<double, 6> metric(const Matrix3d& cell) {
    const std::array<Vector3d, 3> vectors = {
        Vector3d{cell[0][0], cell[1][0], cell[2][0]},
        Vector3d{cell[0][1], cell[1][1], cell[2][1]},
        Vector3d{cell[0][2], cell[1][2], cell[2][2]}};
    auto cosine = [&](int left, int right) {
        const double product = vectors[left].x * vectors[right].x
                             + vectors[left].y * vectors[right].y
                             + vectors[left].z * vectors[right].z;
        return product / (norm(vectors[left]) * norm(vectors[right]));
    };
    return {norm(vectors[0]), norm(vectors[1]), norm(vectors[2]),
            cosine(1, 2), cosine(0, 2), cosine(0, 1)};
}

}  // namespace

FrameworkStructure read_framework_cif(const std::string& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot open framework CIF: " + path);
    std::vector<std::string> lines;
    for (std::string line; std::getline(input, line);) lines.push_back(line);
    auto tag = [&](const std::string& name) {
        for (const auto& raw : lines) {
            const auto fields = tokens(raw);
            if (fields.size() >= 2 && fields[0] == name) return number(fields[1], name);
        }
        throw std::runtime_error("missing CIF tag " + name);
    };
    FrameworkStructure result;
    result.cell_matrix_angstrom = cell_matrix(
        tag("_cell_length_a"), tag("_cell_length_b"), tag("_cell_length_c"),
        tag("_cell_angle_alpha"), tag("_cell_angle_beta"),
        tag("_cell_angle_gamma"));
    for (std::size_t line = 0; line < lines.size(); ++line) {
        if (trim(lines[line]) != "loop_") continue;
        std::vector<std::string> headers;
        std::size_t row = line + 1;
        while (row < lines.size()) {
            const auto fields = tokens(lines[row]);
            if (fields.size() == 1 && !fields[0].empty() && fields[0][0] == '_') {
                headers.push_back(fields[0]);
                ++row;
            } else break;
        }
        auto column = [&](const std::string& name) {
            const auto found = std::find(headers.begin(), headers.end(), name);
            return found == headers.end() ? -1
                : static_cast<int>(std::distance(headers.begin(), found));
        };
        const int x = column("_atom_site_fract_x");
        const int y = column("_atom_site_fract_y");
        const int z = column("_atom_site_fract_z");
        if (x < 0 || y < 0 || z < 0) continue;
        const int label = column("_atom_site_label");
        const int symbol = column("_atom_site_type_symbol");
        const int occupancy = column("_atom_site_occupancy");
        for (; row < lines.size(); ++row) {
            const std::string cleaned = trim(lines[row]);
            if (cleaned.empty() || cleaned[0] == '#') continue;
            if (cleaned == "loop_" || cleaned[0] == '_') break;
            if (cleaned[0] == ';') {
                throw std::runtime_error("multiline CIF atom records are unsupported");
            }
            const auto fields = tokens(cleaned);
            if (fields.size() != headers.size()) {
                throw std::runtime_error("CIF atom row has the wrong field count");
            }
            FrameworkAtom atom;
            atom.index = result.atoms.size() + 1;
            atom.label = label >= 0 ? fields[static_cast<std::size_t>(label)]
                                    : "A" + std::to_string(atom.index);
            atom.element = element(symbol >= 0
                ? fields[static_cast<std::size_t>(symbol)] : atom.label);
            if (atom.element.empty()) throw std::runtime_error("invalid CIF atom element");
            atom.fractional = {
                number(fields[static_cast<std::size_t>(x)], "atom x"),
                number(fields[static_cast<std::size_t>(y)], "atom y"),
                number(fields[static_cast<std::size_t>(z)], "atom z")};
            atom.fractional.x -= std::floor(atom.fractional.x);
            atom.fractional.y -= std::floor(atom.fractional.y);
            atom.fractional.z -= std::floor(atom.fractional.z);
            if (occupancy >= 0
                && std::abs(number(fields[static_cast<std::size_t>(occupancy)],
                                   "atom occupancy") - 1.0) > 1.0e-6) {
                throw std::runtime_error("partial CIF occupancy is unsupported at "
                                         + atom.label);
            }
            result.atoms.push_back(std::move(atom));
        }
        break;
    }
    if (result.atoms.empty()) throw std::runtime_error("CIF has no fractional atom loop");
    std::set<std::string> labels;
    for (const auto& atom : result.atoms) {
        if (atom.label.empty() || !labels.insert(atom.label).second) {
            throw std::runtime_error("CIF atom labels must be nonempty and unique");
        }
    }
    return result;
}

std::vector<std::size_t> read_atom_selection(const std::string& specification,
                                             std::size_t atom_count) {
    if (specification.empty()) return {};
    std::string content = specification;
    if (std::filesystem::exists(specification)) {
        std::ifstream input(specification);
        if (!input) throw std::runtime_error("cannot open atom selection: " + specification);
        std::ostringstream buffer;
        for (std::string line; std::getline(input, line);) {
            const auto comment = line.find('#');
            buffer << line.substr(0, comment) << ' ';
        }
        content = buffer.str();
    }
    std::replace(content.begin(), content.end(), ',', ' ');
    std::istringstream input(content);
    std::set<std::size_t> selected;
    for (std::string item; input >> item;) {
        const auto dash = item.find('-');
        auto index = [&](const std::string& value) {
            std::size_t consumed = 0;
            const unsigned long parsed = std::stoul(value, &consumed);
            if (consumed != value.size() || parsed == 0 || parsed > atom_count) {
                throw std::runtime_error("atom selection index is out of range: " + value);
            }
            return static_cast<std::size_t>(parsed);
        };
        const std::size_t first = index(item.substr(0, dash));
        const std::size_t last = dash == std::string::npos
            ? first : index(item.substr(dash + 1));
        if (last < first) throw std::runtime_error("descending atom range is unsupported");
        for (std::size_t value = first; value <= last; ++value) selected.insert(value);
    }
    if (selected.empty()) throw std::runtime_error("atom selection is empty");
    return {selected.begin(), selected.end()};
}

bool selection_is_noncollinear(const FrameworkStructure& structure,
                               const std::vector<std::size_t>& selection,
                               double tolerance_angstrom) {
    if (selection.size() < 3) return false;
    const Vector3d origin = multiply(
        structure.cell_matrix_angstrom,
        structure.atoms[selection[0] - 1].fractional);
    for (std::size_t left = 1; left < selection.size(); ++left) {
        const Vector3d a = multiply(structure.cell_matrix_angstrom,
            structure.atoms[selection[left] - 1].fractional) - origin;
        for (std::size_t right = left + 1; right < selection.size(); ++right) {
            const Vector3d b = multiply(structure.cell_matrix_angstrom,
                structure.atoms[selection[right] - 1].fractional) - origin;
            if (norm(cross(a, b)) > tolerance_angstrom * tolerance_angstrom) return true;
        }
    }
    return false;
}

void require_matching_cell_metric(const Matrix3d& framework_cell,
                                  const Matrix3d& grid_cell,
                                  double relative_tolerance) {
    const auto framework = metric(framework_cell);
    const auto grid = metric(grid_cell);
    for (std::size_t index = 0; index < framework.size(); ++index) {
        const double scale = std::max({1.0, std::abs(framework[index]),
                                      std::abs(grid[index])});
        if (std::abs(framework[index] - grid[index]) > relative_tolerance * scale) {
            throw std::runtime_error("framework CIF cell metric differs from cube cell");
        }
    }
}
