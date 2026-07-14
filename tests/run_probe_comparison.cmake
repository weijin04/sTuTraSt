if(NOT DEFINED TUTRAST_EXE OR NOT DEFINED SCRIPT OR NOT DEFINED TEST_ROOT)
    message(FATAL_ERROR "probe comparison smoke inputs are required")
endif()
file(REMOVE_RECURSE "${TEST_ROOT}")
execute_process(
    COMMAND "${CMAKE_COMMAND}" -E env TUTRAST_EXE=${TUTRAST_EXE}
        bash "${SCRIPT}" "${TEST_ROOT}"
    RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE error
)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "Kr/Xe paired workflow failed: ${error}")
endif()
file(READ "${TEST_ROOT}/Kr_Xe_probe_comparison.json" report)
if(NOT report MATCHES "\"Kr\": \{\"barrier_kjmol\":2"
   OR NOT report MATCHES "\"Xe\": \{\"barrier_kjmol\":2.5"
   OR NOT report MATCHES "\"same_path_topology\": false"
   OR NOT report MATCHES "\"compatible_connection\": true"
   OR NOT report MATCHES "\"grid_sensitivity\": \"not_computed_requires_multiple_resolutions\""
   OR NOT report MATCHES "workflow_comparison_not_selectivity_or_flux")
    message(FATAL_ERROR "Kr/Xe comparison semantics are incomplete: ${report}")
endif()
if(NOT EXISTS "${TEST_ROOT}/Kr_path.csv" OR NOT EXISTS "${TEST_ROOT}/Xe_path.csv")
    message(FATAL_ERROR "independent probe paths are missing")
endif()
file(READ "${TEST_ROOT}/Kr_Xe_convergence_report.json" convergence)
if(NOT convergence MATCHES "\"all_converged\":true"
   OR NOT convergence MATCHES "\"sign_stability_Kr_vs_Xe\":\"stable\""
   OR NOT convergence MATCHES "\"paired_Kr_Xe_settings\":2")
    message(FATAL_ERROR "paired Kr/Xe sensitivity report is incomplete: ${convergence}")
endif()
