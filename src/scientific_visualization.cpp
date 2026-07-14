#include "scientific_visualization.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace {

constexpr const char* blue = "#2864dc";
constexpr const char* orange = "#e67e22";
constexpr const char* green = "#168b5b";
constexpr const char* red = "#c0392b";
constexpr const char* gray = "#667085";

std::string escape_xml(const std::string& value) {
    std::string result;
    for (const char character : value) {
        if (character == '&') result += "&amp;";
        else if (character == '<') result += "&lt;";
        else if (character == '>') result += "&gt;";
        else if (character == '\"') result += "&quot;";
        else if (character == '\'') result += "&apos;";
        else result.push_back(character);
    }
    return result;
}

std::string number(double value, int precision = 4) {
    std::ostringstream output;
    output << std::scientific << std::setprecision(precision) << value;
    return output.str();
}

void begin_svg(std::ofstream& output, int width, int height,
               const std::string& title, const std::string& metadata) {
    output << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" << width
           << "\" height=\"" << height << "\" viewBox=\"0 0 " << width << ' '
           << height << "\" role=\"img\" aria-labelledby=\"title desc\">\n"
           << "<title id=\"title\">" << escape_xml(title) << "</title>\n"
           << "<desc id=\"desc\">" << escape_xml(metadata) << "</desc>\n"
           << "<metadata>" << escape_xml(metadata) << "</metadata>\n"
           << "<style>text{font-family:DejaVu Sans,Arial,sans-serif;fill:#17202a}"
              ".axis{stroke:#344054;stroke-width:1}.grid{stroke:#d0d5dd;stroke-width:1}"
              ".label{font-size:12px}.small{font-size:10px}.title{font-size:19px;font-weight:600}"
              ".panel{fill:#fff;stroke:#d0d5dd;stroke-width:1}</style>\n"
           << "<rect width=\"100%\" height=\"100%\" fill=\"#f8fafc\"/>\n"
           << "<text x=\"24\" y=\"30\" class=\"title\">"
           << escape_xml(title) << "</text>\n";
}

std::ofstream open_svg(const std::string& path) {
    const std::filesystem::path parent = std::filesystem::path(path).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    std::ofstream output(path);
    if (!output) throw std::runtime_error("cannot write visualization: " + path);
    output << std::setprecision(10);
    return output;
}

struct Range {
    double minimum = 0.0;
    double maximum = 1.0;
};

Range finite_range(const std::vector<double>& values) {
    Range result{std::numeric_limits<double>::infinity(),
                 -std::numeric_limits<double>::infinity()};
    for (const double value : values) {
        if (!std::isfinite(value)) continue;
        result.minimum = std::min(result.minimum, value);
        result.maximum = std::max(result.maximum, value);
    }
    if (!std::isfinite(result.minimum)) return {0.0, 1.0};
    if (result.maximum == result.minimum) {
        const double padding = std::max(1.0, std::abs(result.minimum)) * 0.05;
        result.minimum -= padding;
        result.maximum += padding;
    }
    return result;
}

double map_value(double value, const Range& range, double start, double span,
                 bool reverse = false) {
    const double fraction = std::clamp(
        (value - range.minimum) / (range.maximum - range.minimum), 0.0, 1.0);
    return start + span * (reverse ? 1.0 - fraction : fraction);
}

void panel(std::ofstream& output, double x, double y, double width, double height,
           const std::string& label) {
    output << "<rect class=\"panel\" x=\"" << x << "\" y=\"" << y
           << "\" width=\"" << width << "\" height=\"" << height << "\"/>\n"
           << "<text x=\"" << x + 8 << "\" y=\"" << y + 17
           << "\" class=\"label\">" << escape_xml(label) << "</text>\n";
}

void polyline(std::ofstream& output, const std::vector<double>& first,
              const std::vector<double>& second, const Range& first_range,
              const Range& second_range, double x, double y, double width,
              double height, const char* color) {
    output << "<polyline fill=\"none\" stroke=\"" << color
           << "\" stroke-width=\"2.2\" points=\"";
    for (std::size_t index = 0; index < first.size(); ++index) {
        output << map_value(first[index], first_range, x, width) << ','
               << map_value(second[index], second_range, y, height, true) << ' ';
    }
    output << "\"/>\n";
}

int fidelity_index(FidelityLevel level) {
    return static_cast<int>(level);
}

}  // namespace

void write_path_visualization_svg(
    const std::string& path,
    const std::vector<PathVisualizationPoint>& points) {
    if (points.size() < 2) throw std::invalid_argument("path visualization needs two points");
    std::ofstream output = open_svg(path);
    begin_svg(output, 1100, 390, "Periodic path and energy profile",
              "Cartesian coordinates in angstrom; energy in kJ/mol; continuously unwrapped path");
    std::vector<double> x, y, z, s, energy;
    for (const auto& point : points) {
        x.push_back(point.cart_x_angstrom);
        y.push_back(point.cart_y_angstrom);
        z.push_back(point.cart_z_angstrom);
        s.push_back(point.normalized_progress);
        energy.push_back(point.energy_kjmol);
    }
    const Range xr = finite_range(x), yr = finite_range(y), zr = finite_range(z);
    const Range sr = finite_range(s), er = finite_range(energy);
    panel(output, 30, 55, 320, 285, "XY projection (angstrom)");
    panel(output, 390, 55, 320, 285, "XZ projection (angstrom)");
    panel(output, 750, 55, 320, 285, "Energy profile (kJ/mol)");
    polyline(output, x, y, xr, yr, 55, 85, 270, 225, blue);
    polyline(output, x, z, xr, zr, 415, 85, 270, 225, green);
    polyline(output, s, energy, sr, er, 775, 85, 270, 225, orange);
    for (std::size_t index = 0; index < points.size(); ++index) {
        if (!points[index].in_or_near_ts) continue;
        output << "<circle cx=\"" << map_value(x[index], xr, 55, 270)
               << "\" cy=\"" << map_value(y[index], yr, 85, 225, true)
               << "\" r=\"4\" fill=\"" << red << "\"/>\n"
               << "<circle cx=\"" << map_value(x[index], xr, 415, 270)
               << "\" cy=\"" << map_value(z[index], zr, 85, 225, true)
               << "\" r=\"4\" fill=\"" << red << "\"/>\n"
               << "<circle cx=\"" << map_value(s[index], sr, 775, 270)
               << "\" cy=\"" << map_value(energy[index], er, 85, 225, true)
               << "\" r=\"4\" fill=\"" << red << "\"/>\n";
    }
    output << "<text x=\"30\" y=\"370\" class=\"small\">red = selected TS region; frames="
           << points.size() << "; max energy=" << number(er.maximum) << " kJ/mol</text>\n</svg>\n";
}

void write_diffusion_visualization_svg(
    const std::string& path,
    const DiffusionTensorResult& result) {
    std::ofstream output = open_svg(path);
    begin_svg(output, 900, 430, "Infinite-dilution self-diffusion tensor",
              "D_self_infinite in m^2/s from periodic CTMC cell problem");
    panel(output, 30, 55, 480, 330, "Principal-direction glyph");
    panel(output, 550, 55, 320, 330, "Principal diffusivities (normalized)");
    const double maximum = std::max({result.principal_values_m2_per_s[0],
                                     result.principal_values_m2_per_s[1],
                                     result.principal_values_m2_per_s[2], 0.0});
    const std::array<const char*, 3> colors = {blue, green, orange};
    const double center_x = 270.0, center_y = 220.0;
    output << "<circle cx=\"" << center_x << "\" cy=\"" << center_y
           << "\" r=\"3\" fill=\"#111827\"/>\n";
    for (int mode = 0; mode < 3; ++mode) {
        const double normalized = maximum > 0.0
            ? std::sqrt(std::max(0.0, result.principal_values_m2_per_s[mode]) / maximum)
            : 0.0;
        const double dx = result.principal_directions[0][mode]
                        + 0.35 * result.principal_directions[2][mode];
        const double dy = -result.principal_directions[1][mode]
                        - 0.20 * result.principal_directions[2][mode];
        const double norm = std::hypot(dx, dy);
        const double length = 145.0 * normalized;
        const double ux = norm > 0.0 ? dx / norm : (mode == 0 ? 1.0 : 0.0);
        const double uy = norm > 0.0 ? dy / norm : (mode == 1 ? 1.0 : 0.0);
        output << "<line x1=\"" << center_x - ux * length << "\" y1=\""
               << center_y - uy * length << "\" x2=\"" << center_x + ux * length
               << "\" y2=\"" << center_y + uy * length << "\" stroke=\""
               << colors[mode] << "\" stroke-width=\"" << 3 + 3 * normalized << "\"/>\n";
        const double bar = maximum > 0.0
            ? 230.0 * result.principal_values_m2_per_s[mode] / maximum : 0.0;
        const double by = 115.0 + mode * 82.0;
        output << "<text x=\"570\" y=\"" << by - 8 << "\" class=\"small\">mode "
               << mode + 1 << ": " << number(result.principal_values_m2_per_s[mode])
               << " m²/s</text>\n<rect x=\"570\" y=\"" << by << "\" width=\""
               << bar << "\" height=\"24\" fill=\"" << colors[mode] << "\"/>\n";
    }
    output << "<text x=\"50\" y=\"370\" class=\"small\">effective dimension="
           << result.effective_dimension << "; winding rank=" << result.winding_rank
           << "; converged=" << (result.converged ? "true" : "false")
           << "</text>\n</svg>\n";
}

void write_kmc_uncertainty_visualization_svg(
    const std::string& path,
    const DiffusionTensorResult& analytical,
    const KmcValidationResult& kmc) {
    std::ofstream output = open_svg(path);
    begin_svg(output, 850, 430, "Analytical versus kMC uncertainty",
              "Diagonal D_self_infinite estimates and run-bootstrap 95% intervals in m^2/s");
    panel(output, 30, 55, 790, 320, "Tensor diagonal with 95% confidence intervals");
    double maximum = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        maximum = std::max(maximum, std::abs(kmc.tensor_m2_per_s.confidence_high[axis][axis]));
        maximum = std::max(maximum, std::abs(analytical.tensor_m2_per_s[axis][axis]));
    }
    if (maximum == 0.0) maximum = 1.0;
    const std::array<const char*, 3> labels = {"x", "y", "z"};
    for (int axis = 0; axis < 3; ++axis) {
        const double x = 180.0 + axis * 220.0;
        const auto vertical = [&](double value) { return 335.0 - 230.0 * value / maximum; };
        const double estimate = kmc.tensor_m2_per_s.value[axis][axis];
        const double low = kmc.tensor_m2_per_s.confidence_low[axis][axis];
        const double high = kmc.tensor_m2_per_s.confidence_high[axis][axis];
        output << "<line x1=\"" << x << "\" y1=\"" << vertical(low)
               << "\" x2=\"" << x << "\" y2=\"" << vertical(high)
               << "\" stroke=\"" << gray << "\" stroke-width=\"3\"/>\n"
               << "<line x1=\"" << x - 12 << "\" y1=\"" << vertical(low)
               << "\" x2=\"" << x + 12 << "\" y2=\"" << vertical(low)
               << "\" stroke=\"" << gray << "\"/>\n"
               << "<line x1=\"" << x - 12 << "\" y1=\"" << vertical(high)
               << "\" x2=\"" << x + 12 << "\" y2=\"" << vertical(high)
               << "\" stroke=\"" << gray << "\"/>\n"
               << "<circle cx=\"" << x << "\" cy=\"" << vertical(estimate)
               << "\" r=\"6\" fill=\"" << blue << "\"/>\n"
               << "<rect x=\"" << x - 6 << "\" y=\""
               << vertical(analytical.tensor_m2_per_s[axis][axis]) - 6
               << "\" width=\"12\" height=\"12\" fill=\"" << orange << "\"/>\n"
               << "<text x=\"" << x - 4 << "\" y=\"360\" class=\"label\">"
               << labels[axis] << "</text>\n";
    }
    output << "<text x=\"48\" y=\"400\" class=\"small\">blue circle=kMC; orange square=analytical; fit R²="
           << kmc.total_msd_fit_r_squared << "; runs=" << kmc.completed_runs
           << "; converged=" << (kmc.converged ? "true" : "false") << "</text>\n</svg>\n";
}

void write_mixture_separation_visualization_svg(
    const std::string& path,
    const MixtureTransportResult& result) {
    std::ofstream output = open_svg(path);
    begin_svg(output, 1000, 470, "Mixture transport and separation",
              "Maxwell-Stefan, framework-only and optional Onsager flux in mol/m^2/s");
    panel(output, 30, 55, 610, 360, "Component flux magnitudes");
    panel(output, 680, 55, 290, 360, "Selectivity and diagnostics");
    double maximum = 0.0;
    for (const auto* values : {&result.flux_MS_mol_per_m2_s,
                               &result.flux_framework_only_mol_per_m2_s,
                               &result.flux_Onsager_mol_per_m2_s}) {
        for (const double value : *values) maximum = std::max(maximum, std::abs(value));
    }
    if (maximum == 0.0) maximum = 1.0;
    const double group_width = 540.0 / std::max<std::size_t>(1, result.component_order.size());
    for (std::size_t component = 0; component < result.component_order.size(); ++component) {
        const double center = 75.0 + (component + 0.5) * group_width;
        const std::array<double, 3> values = {
            result.flux_MS_mol_per_m2_s[component],
            result.flux_framework_only_mol_per_m2_s[component],
            result.flux_Onsager_mol_per_m2_s.empty() ? 0.0
                                                     : result.flux_Onsager_mol_per_m2_s[component]};
        const std::array<const char*, 3> colors = {blue, green, orange};
        for (int kind = 0; kind < 3; ++kind) {
            const double height = 250.0 * std::abs(values[kind]) / maximum;
            output << "<rect x=\"" << center - 34 + kind * 23 << "\" y=\""
                   << 355.0 - height << "\" width=\"18\" height=\"" << height
                   << "\" fill=\"" << colors[kind] << "\"/>\n";
        }
        output << "<text x=\"" << center - 28 << "\" y=\"385\" class=\"small\">"
               << escape_xml(result.component_order[component]) << "</text>\n";
    }
    const auto optional = [&](const std::optional<double>& value) {
        return value.has_value() ? number(*value) : std::string("not computed");
    };
    output << "<text x=\"700\" y=\"95\" class=\"small\">adsorption α: "
           << optional(result.selectivity.alpha_adsorption) << "</text>\n"
           << "<text x=\"700\" y=\"125\" class=\"small\">diffusion α: "
           << optional(result.selectivity.alpha_diffusion_framework) << "</text>\n"
           << "<text x=\"700\" y=\"155\" class=\"small\">estimated permeability α: "
           << optional(result.selectivity.alpha_perm_estimated) << "</text>\n"
           << "<text x=\"700\" y=\"185\" class=\"small\">MS flux α: "
           << optional(result.selectivity.alpha_flux_MS) << "</text>\n"
           << "<text x=\"700\" y=\"215\" class=\"small\">Onsager flux α: "
           << optional(result.selectivity.alpha_flux_Onsager) << "</text>\n"
           << "<text x=\"700\" y=\"265\" class=\"small\">sign stability: "
           << escape_xml(result.selectivity.sign_stability) << "</text>\n"
           << "<text x=\"700\" y=\"295\" class=\"small\">cross-friction fraction: "
           << result.cross_friction_flux_fraction << "</text>\n"
           << "<text x=\"45\" y=\"445\" class=\"small\">blue=Maxwell-Stefan; green=framework-only; orange=Onsager; bars show magnitude</text>\n</svg>\n";
}

void write_direct_transport_visualization_svg(
    const std::string& path,
    const DirectTransportResult& result) {
    std::ofstream output = open_svg(path);
    begin_svg(output, 1000, 470, "Direct transport, uncertainty and matrix",
              "Repeated-run NEMD report-condition flux with 95% intervals and D_transport matrix");
    panel(output, 30, 55, 570, 360, "Report-condition component flux");
    panel(output, 640, 55, 330, 360, "D_transport matrix and flux selectivity");
    if (result.report_condition_index.has_value()) {
        const auto& condition = result.conditions.at(*result.report_condition_index);
        std::vector<double> bounds = {0.0};
        bounds.insert(bounds.end(), condition.flux_ci95_lower.begin(),
                      condition.flux_ci95_lower.end());
        bounds.insert(bounds.end(), condition.flux_ci95_upper.begin(),
                      condition.flux_ci95_upper.end());
        const Range flux_range = finite_range(bounds);
        const double spacing = 480.0 / std::max<std::size_t>(1, result.component_order.size());
        const auto vertical = [&](double value) {
            return map_value(value, flux_range, 105.0, 250.0, true);
        };
        output << "<line x1=\"60\" y1=\"" << vertical(0.0)
               << "\" x2=\"570\" y2=\"" << vertical(0.0)
               << "\" stroke=\"#98a2b3\" stroke-dasharray=\"4 3\"/>\n";
        for (std::size_t component = 0; component < result.component_order.size(); ++component) {
            const double x = 80.0 + (component + 0.5) * spacing;
            output << "<line x1=\"" << x << "\" y1=\""
                   << vertical(condition.flux_ci95_lower[component]) << "\" x2=\"" << x
                   << "\" y2=\"" << vertical(condition.flux_ci95_upper[component])
                   << "\" stroke=\"" << gray << "\" stroke-width=\"3\"/>\n"
                   << "<circle cx=\"" << x << "\" cy=\""
                   << vertical(condition.flux_mol_per_m2_s[component])
                   << "\" r=\"7\" fill=\"" << blue << "\"/>\n"
                   << "<text x=\"" << x - 20 << "\" y=\"385\" class=\"small\">"
                   << escape_xml(result.component_order[component]) << "</text>\n";
        }
    } else {
        output << "<text x=\"60\" y=\"120\" class=\"label\">report condition not computed</text>\n";
    }
    if (result.D_transport_m2_per_s.has_value()) {
        const auto& matrix = *result.D_transport_m2_per_s;
        double maximum = 0.0;
        for (const auto& row : matrix) for (double value : row) maximum = std::max(maximum, std::abs(value));
        if (maximum == 0.0) maximum = 1.0;
        const double cell = std::min(55.0, 230.0 / std::max<std::size_t>(1, matrix.size()));
        for (std::size_t row = 0; row < matrix.size(); ++row) {
            for (std::size_t column = 0; column < matrix.size(); ++column) {
                const double opacity = 0.12 + 0.88 * std::abs(matrix[row][column]) / maximum;
                output << "<rect x=\"" << 700 + column * cell << "\" y=\""
                       << 105 + row * cell << "\" width=\"" << cell - 2
                       << "\" height=\"" << cell - 2 << "\" fill=\""
                       << (matrix[row][column] < 0.0 ? red : blue)
                       << "\" fill-opacity=\"" << opacity << "\"/>\n";
            }
        }
    } else {
        output << "<text x=\"680\" y=\"120\" class=\"label\">D_transport not computed</text>\n";
    }
    output << "<text x=\"675\" y=\"330\" class=\"small\">alpha_flux: "
           << (result.alpha_flux.has_value() ? number(*result.alpha_flux) : "not computed")
           << "</text>\n<text x=\"675\" y=\"360\" class=\"small\">status: "
           << escape_xml(result.status) << "</text>\n</svg>\n";
}

void write_upgrade_visualization_svg(
    const std::string& path,
    const UpgradeDecision& decision) {
    std::ofstream output = open_svg(path);
    begin_svg(output, 1000, 360, "Automatic fidelity upgrade decision",
              "L0-L6 decision path, triggered rules, cost category and expected resolution");
    panel(output, 30, 55, 940, 260, "Multi-fidelity ladder");
    const int current = fidelity_index(decision.current_level);
    const int recommended = fidelity_index(decision.recommended_level);
    for (int level = 0; level <= 6; ++level) {
        const double x = 75.0 + level * 125.0;
        const bool selected = level >= std::min(current, recommended)
                           && level <= std::max(current, recommended);
        output << "<rect x=\"" << x << "\" y=\"105\" width=\"80\" height=\"52\" rx=\"8\" fill=\""
               << (level == recommended ? green : selected ? "#bfdbfe" : "#e5e7eb")
               << "\" stroke=\"#475467\"/>\n<text x=\"" << x + 29
               << "\" y=\"137\" class=\"label\">L" << level << "</text>\n";
        if (level < 6) output << "<line x1=\"" << x + 80 << "\" y1=\"131\" x2=\""
                              << x + 125 << "\" y2=\"131\" stroke=\"#475467\"/>\n";
    }
    output << "<text x=\"55\" y=\"205\" class=\"small\">current L" << current
           << "; recommended L" << recommended << "; upgrade="
           << (decision.upgrade_required ? "required" : "not required") << "</text>\n"
           << "<text x=\"55\" y=\"232\" class=\"small\">cost: "
           << escape_xml(decision.incremental_cost_category) << "</text>\n"
           << "<text x=\"55\" y=\"259\" class=\"small\">resolves: "
           << escape_xml(decision.expected_resolution) << "</text>\n"
           << "<text x=\"55\" y=\"286\" class=\"small\">triggered: ";
    if (decision.triggered_rules.empty()) output << "none";
    for (std::size_t index = 0; index < decision.triggered_rules.size(); ++index) {
        if (index != 0) output << "; ";
        output << escape_xml(decision.triggered_rules[index]);
    }
    output << "</text>\n</svg>\n";
}
