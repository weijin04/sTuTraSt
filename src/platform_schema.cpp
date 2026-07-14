#include "platform_schema.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

ForceFieldIdentity uff_greathouse_force_field() {
    ForceFieldIdentity force_field;
    force_field.force_field_id = "UFF+Greathouse";
    force_field.version = "uff-greathouse-v1";
    force_field.charge_version = "not_applicable-neutral-noble-gas-probe";
    force_field.mixing_rule = "Lorentz-Berthelot";
    force_field.electrostatics_method = "not_included-lennard-jones-grid-only";
    force_field.framework_overrides = {
        {"O_carb", 70.5, 3.11, "Greathouse"},
        {"C", 47.0, 3.74, "Greathouse"},
    };
    return force_field;
}

bool validate_result_key(const ResultKey& key, std::string& error) {
    if (key.structure_id.empty() || key.gas_or_mixture_id.empty()
        || key.conformer_id.empty() || key.method_id.empty()) {
        error = "result key identifiers must be nonempty";
        return false;
    }
    if (!std::isfinite(key.condition.temperature_K)
        || key.condition.temperature_K <= 0.0) {
        error = "temperature must be finite and positive";
        return false;
    }
    if (!key.condition.total_pressure_Pa.valid()
        || !key.condition.loading_mol_per_kg.valid()) {
        error = "condition availability field is internally inconsistent";
        return false;
    }
    if (key.condition.total_pressure_Pa.value.has_value()
        && *key.condition.total_pressure_Pa.value < 0.0) {
        error = "pressure cannot be negative";
        return false;
    }
    if (key.condition.loading_mol_per_kg.value.has_value()
        && *key.condition.loading_mol_per_kg.value < 0.0) {
        error = "loading cannot be negative";
        return false;
    }
    if (!key.condition.feed_mole_fractions.empty()) {
        double sum = 0.0;
        for (double fraction : key.condition.feed_mole_fractions) {
            if (!std::isfinite(fraction) || fraction < 0.0 || fraction > 1.0) {
                error = "feed mole fractions must lie in [0,1]";
                return false;
            }
            sum += fraction;
        }
        if (std::abs(sum - 1.0) > 1.0e-10) {
            error = "feed mole fractions must sum to one";
            return false;
        }
    }
    error.clear();
    return true;
}

std::string availability_status_name(AvailabilityStatus status) {
    switch (status) {
        case AvailabilityStatus::Computed: return "computed";
        case AvailabilityStatus::NotComputed: return "not_computed";
        case AvailabilityStatus::NotApplicable: return "not_applicable";
        case AvailabilityStatus::Failed: return "failed";
    }
    throw std::logic_error("unknown availability status");
}

namespace {

std::string json_escape(const std::string& value) {
    std::string result;
    for (char character : value) {
        if (character == '"' || character == '\\') result.push_back('\\');
        if (character == '\n') result += "\\n";
        else result.push_back(character);
    }
    return result;
}

std::string json_string_field(const std::string& json, const std::string& name) {
    const std::string prefix = "\"" + name + "\":\"";
    const std::size_t start = json.find(prefix);
    if (start == std::string::npos) throw std::invalid_argument("missing JSON field: " + name);
    std::string result;
    bool escaped = false;
    for (std::size_t index = start + prefix.size(); index < json.size(); ++index) {
        const char character = json[index];
        if (escaped) {
            if (character == 'n') result.push_back('\n');
            else result.push_back(character);
            escaped = false;
        } else if (character == '\\') escaped = true;
        else if (character == '"') return result;
        else result.push_back(character);
    }
    throw std::invalid_argument("unterminated JSON field: " + name);
}

}  // namespace

std::string serialize_available_double(const AvailableValue<double>& value) {
    if (!value.valid()) throw std::invalid_argument("invalid availability value");
    std::ostringstream output;
    output << "{\"status\":\"" << availability_status_name(value.status) << '"';
    if (value.status == AvailabilityStatus::Computed) {
        output << ",\"value\":" << std::setprecision(17) << *value.value;
    } else {
        output << ",\"reason\":\"" << json_escape(value.reason) << '"';
    }
    output << '}';
    return output.str();
}

AvailableValue<double> parse_available_double(const std::string& json) {
    const std::string status = json_string_field(json, "status");
    if (status == "computed") {
        const std::string prefix = "\"value\":";
        const std::size_t start = json.find(prefix);
        if (start == std::string::npos) throw std::invalid_argument("missing JSON value");
        std::size_t consumed = 0;
        const double value = std::stod(json.substr(start + prefix.size()), &consumed);
        if (!std::isfinite(value)) throw std::invalid_argument("non-finite JSON value");
        return AvailableValue<double>::computed(value);
    }
    const std::string reason = json_string_field(json, "reason");
    if (status == "not_computed") return AvailableValue<double>::not_computed(reason);
    if (status == "not_applicable") return AvailableValue<double>::not_applicable(reason);
    if (status == "failed") return AvailableValue<double>::failed(reason);
    throw std::invalid_argument("unknown availability status: " + status);
}
