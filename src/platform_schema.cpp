#include "platform_schema.h"

#include <algorithm>
#include <cmath>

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
