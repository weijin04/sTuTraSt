if(NOT DEFINED TUTRAST_EXE OR NOT DEFINED FIXTURE_DIR OR NOT DEFINED TEST_ROOT)
    message(FATAL_ERROR "TUTRAST_EXE, FIXTURE_DIR and TEST_ROOT are required")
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
               detailed_balance_report.csv network_states.csv network_edges.csv)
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
