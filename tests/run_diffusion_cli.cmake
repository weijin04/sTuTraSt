if(NOT DEFINED TUTRAST_EXE OR NOT DEFINED FIXTURE_DIR
   OR NOT DEFINED DISCONNECTED_FIXTURE_DIR OR NOT DEFINED TEST_ROOT)
    message(FATAL_ERROR "TUTRAST_EXE, fixture directories and TEST_ROOT are required")
endif()
file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}")
execute_process(
    COMMAND "${TUTRAST_EXE}" diffusion
        --states "${FIXTURE_DIR}/network_states.csv"
        --edges "${FIXTURE_DIR}/network_edges.csv"
        --cell "${FIXTURE_DIR}/cell.dat"
        --temperature 300
        --output-prefix "${TEST_ROOT}/result"
    RESULT_VARIABLE status
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error
)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "diffusion CLI failed: ${error}")
endif()
foreach(suffix diffusion_tensor.json diffusion_eigenvectors.csv
               detailed_balance_report.csv network_states.csv network_edges.csv
               diffusion_visualization.svg)
    if(NOT EXISTS "${TEST_ROOT}/result_${suffix}")
        message(FATAL_ERROR "missing diffusion output ${suffix}")
    endif()
endforeach()
file(READ "${TEST_ROOT}/result_diffusion_tensor.json" json)
if(NOT json MATCHES "D_self_infinite")
    message(FATAL_ERROR "diffusion JSON lost physical quantity type")
endif()
if(NOT json MATCHES "2\\.00000000000000014e-18|1\\.99999999999999995e-18")
    message(FATAL_ERROR "unexpected analytical 1D diffusion tensor: ${json}")
endif()

execute_process(
    COMMAND "${TUTRAST_EXE}" diffusion
        --states "${FIXTURE_DIR}/network_states.csv"
        --edges "${FIXTURE_DIR}/network_edges.csv"
        --cell "${FIXTURE_DIR}/cell.dat"
        --validate-with-kmc
        --kmc-runs 128
        --kmc-events 10000
        --kmc-bootstrap 300
        --kmc-seed 1234567
        --kmc-threads 2
        --output-prefix "${TEST_ROOT}/validated"
    RESULT_VARIABLE validation_status
    OUTPUT_VARIABLE validation_output
    ERROR_VARIABLE validation_error
)
if(NOT validation_status EQUAL 0)
    message(FATAL_ERROR "KMC validation CLI failed: ${validation_error}; ${validation_output}")
endif()
foreach(suffix kmc_validation.json uncertainty_report.json kmc_msd.csv
               uncertainty_visualization.svg)
    if(NOT EXISTS "${TEST_ROOT}/validated_${suffix}")
        message(FATAL_ERROR "missing KMC validation output ${suffix}")
    endif()
endforeach()
file(READ "${TEST_ROOT}/validated_kmc_validation.json" validation_json)
if(NOT validation_json MATCHES "\"within_statistical_error\": true")
    message(FATAL_ERROR "analytical/KMC comparison failed: ${validation_json}")
endif()

execute_process(
    COMMAND "${TUTRAST_EXE}" diffusion
        --states "${DISCONNECTED_FIXTURE_DIR}/network_states.csv"
        --edges "${DISCONNECTED_FIXTURE_DIR}/network_edges.csv"
        --cell "${DISCONNECTED_FIXTURE_DIR}/cell.dat"
        --output-prefix "${TEST_ROOT}/disconnected"
    RESULT_VARIABLE disconnected_status
    OUTPUT_VARIABLE disconnected_output
    ERROR_VARIABLE disconnected_error
)
if(NOT disconnected_status EQUAL 3)
    message(FATAL_ERROR "disconnected CLI should return unconverged status 3: ${disconnected_error}")
endif()
file(READ "${TEST_ROOT}/disconnected_diffusion_tensor.json" disconnected_json)
if(NOT disconnected_json MATCHES "\"state_ids\": \\[\"a\"\\]"
   OR NOT disconnected_json MATCHES "\"state_ids\": \\[\"b\"\\]")
    message(FATAL_ERROR "disconnected component reports missing: ${disconnected_json}")
endif()
