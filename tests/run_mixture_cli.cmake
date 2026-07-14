file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}")
set(prefix "${TEST_ROOT}/weak")
execute_process(
    COMMAND "${TUTRAST_EXE}" mixture
        --state "${FIXTURE_DIR}/weak_state.csv"
        --thermodynamic-factor "${FIXTURE_DIR}/gamma.csv"
        --friction "${FIXTURE_DIR}/friction.csv"
        --driving "${FIXTURE_DIR}/driving.csv"
        --onsager "${FIXTURE_DIR}/onsager.csv"
        --temperature 300
        --pressure 100000
        --adsorbent-density 1000
        --source-program synthetic-linear-response
        --source-version v1
        --source-kind synthetic
        --charge-version not-applicable-synthetic
        --electrostatics-method not-applicable-synthetic
        --selectivity A/B
        --output-prefix "${prefix}"
    RESULT_VARIABLE status
    OUTPUT_VARIABLE stdout
    ERROR_VARIABLE stderr
)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "mixture command failed: ${stderr}")
endif()
foreach(output
    "${prefix}_mixture_transport.json"
    "${prefix}_mixture_components.csv"
    "${prefix}_mixture_flux.csv"
    "${prefix}_mixture_matrices.csv"
    "${prefix}_upgrade_decision.json"
    "${prefix}_separation_visualization.svg"
    "${prefix}_upgrade_visualization.svg")
    if(NOT EXISTS "${output}")
        message(FATAL_ERROR "missing mixture output: ${output}")
    endif()
endforeach()
file(READ "${prefix}_upgrade_visualization.svg" upgrade_svg)
if(NOT upgrade_svg MATCHES "Multi-fidelity ladder")
    message(FATAL_ERROR "upgrade visualization lacks fidelity ladder")
endif()
file(READ "${prefix}_mixture_transport.json" result)
foreach(required
    "\"positive_semidefinite\":true"
    "\"alpha_flux_MS\""
    "\"maxwell_stefan_friction_s_per_m2\""
    "UFF+Greathouse/uff-greathouse-v1")
    string(FIND "${result}" "${required}" position)
    if(position EQUAL -1)
        message(FATAL_ERROR "mixture result missing ${required}")
    endif()
endforeach()
string(FIND "${stdout}" "Mixture components=2" position)
if(position EQUAL -1)
    message(FATAL_ERROR "mixture terminal summary missing")
endif()

set(strong_prefix "${TEST_ROOT}/strong")
execute_process(
    COMMAND "${TUTRAST_EXE}" mixture
        --state "${FIXTURE_DIR}/strong_state.csv"
        --thermodynamic-factor "${FIXTURE_DIR}/gamma.csv"
        --friction "${FIXTURE_DIR}/friction.csv"
        --driving "${FIXTURE_DIR}/driving.csv"
        --temperature 300
        --pressure 100000
        --adsorbent-density 1000
        --source-program synthetic-strong-competition
        --source-version v1
        --source-kind synthetic
        --charge-version not-applicable-synthetic
        --electrostatics-method not-applicable-synthetic
        --selectivity A/B
        --single-file
        --cross-friction-threshold 0.01
        --output-prefix "${strong_prefix}"
    RESULT_VARIABLE strong_status
    ERROR_VARIABLE strong_stderr
)
if(NOT strong_status EQUAL 0)
    message(FATAL_ERROR "strong-mixture command failed: ${strong_stderr}")
endif()
file(READ "${strong_prefix}_mixture_transport.json" strong_result)
foreach(required
    "\"recommended_level\":\"L6\""
    "\"upgrade_required\":true"
    "single_file_or_shared_bottleneck")
    string(FIND "${strong_result}" "${required}" position)
    if(position EQUAL -1)
        message(FATAL_ERROR "strong-mixture result missing ${required}")
    endif()
endforeach()
