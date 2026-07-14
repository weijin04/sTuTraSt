if(NOT DEFINED TUTRAST_EXE OR NOT DEFINED FIXTURE_DIR OR NOT DEFINED TEST_ROOT)
    message(FATAL_ERROR "TUTRAST_EXE, FIXTURE_DIR and TEST_ROOT are required")
endif()
file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}")
execute_process(
    COMMAND "${TUTRAST_EXE}" convergence
        --manifest "${FIXTURE_DIR}/manifest.csv"
        --BT-abs-tol 0.2 --barrier-abs-tol 0.2
        --rate-relative-tol 0.1 --diffusion-relative-tol 0.1
        --output-prefix "${TEST_ROOT}/result"
    RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE error
)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "convergence CLI failed: ${error}")
endif()
foreach(file convergence_report.json convergence_samples.csv)
    if(NOT EXISTS "${TEST_ROOT}/result_${file}")
        message(FATAL_ERROR "missing convergence output ${file}")
    endif()
endforeach()
file(READ "${TEST_ROOT}/result_convergence_report.json" report)
if(NOT report MATCHES "\"all_converged\":true"
   OR NOT report MATCHES "\"sign_stability_Kr_vs_Xe\":\"stable\""
   OR NOT report MATCHES "\"path_topology_stability\":true"
   OR NOT report MATCHES "\"confidence_level\":\"B\""
   OR NOT report MATCHES "uff-greathouse-v1")
    message(FATAL_ERROR "convergence report failed audit: ${report}")
endif()
