#ifndef TUTRAST_PLATFORM_SCHEMA_H
#define TUTRAST_PLATFORM_SCHEMA_H

#include "provenance.h"

#include <array>
#include <optional>
#include <string>
#include <utility>
#include <vector>

enum class AvailabilityStatus {
    Computed,
    NotComputed,
    NotApplicable,
    Failed,
};

enum class ConfidenceLevel {
    A,
    B,
    C,
    D,
    E,
};

enum class SignStability {
    Stable,
    MostlyStable,
    ParameterSensitive,
    ModelDependent,
    Undetermined,
};

enum class FrameworkTreatment {
    Rigid,
    FlexibleConformer,
    FlexibleExplicit,
};

enum class FidelityLevel {
    L0Structure = 0,
    L1RigidInfiniteDilution = 1,
    L2FlexibleEnsemble = 2,
    L3SingleComponentLoading = 3,
    L4MixtureTransport = 4,
    L5EquilibriumMolecularDynamics = 5,
    L6DirectNonequilibriumFlux = 6,
};

template <typename Value>
struct AvailableValue {
    AvailabilityStatus status = AvailabilityStatus::NotComputed;
    std::optional<Value> value;
    std::string reason = "not requested";

    static AvailableValue computed(Value result) {
        return {AvailabilityStatus::Computed, std::move(result), {}};
    }
    static AvailableValue not_computed(std::string explanation) {
        return {AvailabilityStatus::NotComputed, std::nullopt, std::move(explanation)};
    }
    static AvailableValue not_applicable(std::string explanation) {
        return {AvailabilityStatus::NotApplicable, std::nullopt, std::move(explanation)};
    }
    static AvailableValue failed(std::string explanation) {
        return {AvailabilityStatus::Failed, std::nullopt, std::move(explanation)};
    }

    bool valid() const {
        return (status == AvailabilityStatus::Computed) == value.has_value()
            && (status == AvailabilityStatus::Computed || !reason.empty());
    }
};

struct StructureIdentity {
    std::string structure_id;
    std::string structure_version;
    std::string source;
    std::string sha256;
    std::array<std::array<double, 3>, 3> cell_angstrom = {};
    std::string defect_state;
};

struct ConformerIdentity {
    std::string conformer_id;
    std::string source;
    double weight = 1.0;
    std::string weight_source;
};

struct GasModelIdentity {
    std::string component_id;
    std::string model_version;
    double mass_amu = 0.0;
    bool rigid = true;
    bool charged = false;
};

struct MixtureIdentity {
    std::string mixture_id;
    std::vector<std::string> component_ids;
};

struct LennardJonesSiteType {
    std::string atom_type;
    double epsilon_over_k_K = 0.0;
    double sigma_angstrom = 0.0;
    std::string source;
};

struct ForceFieldIdentity {
    std::string force_field_id;
    std::string version;
    std::string charge_version;
    std::string mixing_rule;
    std::string electrostatics_method;
    std::vector<LennardJonesSiteType> framework_overrides;
};

ForceFieldIdentity uff_greathouse_force_field();

struct PhysicalCondition {
    double temperature_K = 0.0;
    AvailableValue<double> total_pressure_Pa =
        AvailableValue<double>::not_applicable("infinite-dilution condition");
    AvailableValue<double> loading_mol_per_kg =
        AvailableValue<double>::not_applicable("infinite-dilution condition");
    std::vector<double> feed_mole_fractions;
    std::array<double, 3> transport_direction_cartesian = {0.0, 0.0, 0.0};
};

struct ResultKey {
    std::string structure_id;
    std::string gas_or_mixture_id;
    std::string conformer_id;
    std::string method_id;
    PhysicalCondition condition;
};

struct UncertaintyReport {
    AvailableValue<double> standard_error =
        AvailableValue<double>::not_computed("uncertainty not evaluated");
    AvailableValue<std::array<double, 2>> confidence_interval =
        AvailableValue<std::array<double, 2>>::not_computed("interval not evaluated");
    std::vector<std::string> dominant_sources;
    SignStability sign_stability = SignStability::Undetermined;
    ConfidenceLevel confidence = ConfidenceLevel::E;
    std::string confidence_basis;
};

struct DiffusionTensorValue {
    std::array<std::array<double, 3>, 3> tensor_m2_per_s = {};
    std::array<double, 3> principal_values_m2_per_s = {0.0, 0.0, 0.0};
    std::array<std::array<double, 3>, 3> principal_directions = {};
    int effective_dimension = 0;
};

struct DiffusionMethodMetadata {
    std::string method;
    std::string regime;
    FrameworkTreatment framework = FrameworkTreatment::Rigid;
    bool single_component = true;
    std::string force_field_id;
    std::vector<std::string> assumptions;
};

struct InfiniteSelfDiffusionResult {
    ResultKey key;
    AvailableValue<DiffusionTensorValue> D_self_infinite;
    DiffusionMethodMetadata metadata;
    UncertaintyReport uncertainty;
    ComputationProvenance provenance;
};

struct LoadingSelfDiffusionResult {
    ResultKey key;
    AvailableValue<DiffusionTensorValue> D_self_loading;
    DiffusionMethodMetadata metadata;
    UncertaintyReport uncertainty;
    ComputationProvenance provenance;
};

struct CollectiveDiffusionResult {
    ResultKey key;
    AvailableValue<DiffusionTensorValue> D_collective;
    DiffusionMethodMetadata metadata;
    UncertaintyReport uncertainty;
    ComputationProvenance provenance;
};

struct MaxwellStefanDiffusionResult {
    ResultKey key;
    AvailableValue<std::vector<std::vector<double>>> D_MS_m2_per_s;
    std::vector<std::string> component_order;
    DiffusionMethodMetadata metadata;
    UncertaintyReport uncertainty;
    ComputationProvenance provenance;
};

struct OnsagerResult {
    ResultKey key;
    AvailableValue<std::vector<std::vector<double>>> L_onsager;
    std::vector<std::string> component_order;
    std::string units;
    UncertaintyReport uncertainty;
    ComputationProvenance provenance;
};

struct TransportDiffusionResult {
    ResultKey key;
    AvailableValue<std::vector<std::vector<double>>> D_transport_m2_per_s;
    AvailableValue<std::vector<std::vector<double>>> thermodynamic_factor;
    std::vector<std::string> component_order;
    DiffusionMethodMetadata metadata;
    UncertaintyReport uncertainty;
    ComputationProvenance provenance;
};

struct FluxResult {
    ResultKey key;
    AvailableValue<std::vector<double>> J_mol_per_m2_s;
    std::vector<std::string> component_order;
    AvailableValue<double> membrane_thickness_m =
        AvailableValue<double>::not_computed("membrane geometry not supplied");
    std::string boundary_condition;
    UncertaintyReport uncertainty;
    ComputationProvenance provenance;
};

struct SeparationResult {
    ResultKey key;
    AvailableValue<double> alpha_adsorption;
    AvailableValue<double> alpha_diffusion;
    AvailableValue<double> alpha_flux;
    AvailableValue<double> alpha_perm_estimated;
    std::string numerator_component;
    std::string denominator_component;
    std::vector<std::string> assumptions;
    UncertaintyReport uncertainty;
    ComputationProvenance provenance;
};

bool validate_result_key(const ResultKey& key, std::string& error);
std::string availability_status_name(AvailabilityStatus status);
std::string serialize_available_double(const AvailableValue<double>& value);
AvailableValue<double> parse_available_double(const std::string& json);

#endif
