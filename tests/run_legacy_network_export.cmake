if(NOT DEFINED TUTRAST_EXE OR NOT DEFINED FIXTURE_DIR OR NOT DEFINED TEST_ROOT)
    message(FATAL_ERROR "TUTRAST_EXE, FIXTURE_DIR and TEST_ROOT are required")
endif()

file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}")
file(COPY "${FIXTURE_DIR}/grid.cube" "${FIXTURE_DIR}/input.param"
     DESTINATION "${TEST_ROOT}")

execute_process(
    COMMAND "${CMAKE_COMMAND}" -E env TUTRAST_KMC_SEED=424242
            "${TUTRAST_EXE}" analyze
            --export-basin-labels basin_labels.csv
            --export-network-prefix normalized
    WORKING_DIRECTORY "${TEST_ROOT}"
    RESULT_VARIABLE analyze_status
    OUTPUT_FILE "${TEST_ROOT}/analyze_stdout.log"
    ERROR_FILE "${TEST_ROOT}/analyze_stderr.log"
)
if(NOT analyze_status EQUAL 0)
    file(READ "${TEST_ROOT}/analyze_stderr.log" error)
    message(FATAL_ERROR "legacy network export failed: ${error}")
endif()

set(states "${TEST_ROOT}/normalized_T300_network_states.csv")
set(edges "${TEST_ROOT}/normalized_T300_network_edges.csv")
set(cell "${TEST_ROOT}/normalized_T300_cell.dat")
set(meta "${TEST_ROOT}/normalized_T300_network_meta.json")
foreach(path IN ITEMS "${states}" "${edges}" "${cell}" "${meta}")
    if(NOT EXISTS "${path}")
        message(FATAL_ERROR "missing normalized legacy network artifact: ${path}")
    endif()
endforeach()
file(READ "${states}" states_text)
file(READ "${edges}" edges_text)
file(READ "${meta}" meta_text)
if(NOT states_text MATCHES "equilibrium_probability,cluster_id,tunnel_id")
    message(FATAL_ERROR "normalized states lost thermodynamic/provenance columns")
endif()
if(NOT edges_text MATCHES "rate_per_s,image_a,image_b,image_c,kappa,ts_group_id,tunnel_id")
    message(FATAL_ERROR "normalized edges lost periodic/kappa/TS provenance columns")
endif()
if(NOT edges_text MATCHES ",5\\.00000000000000000e-01,")
    message(FATAL_ERROR "legacy kappa=0.5 was not exported explicitly")
endif()
if(NOT meta_text MATCHES "stationary_distribution_of_legacy_rate_matrix"
   OR NOT meta_text MATCHES "D_self_infinite_input_network"
   OR NOT meta_text MATCHES "sha256")
    message(FATAL_ERROR "network metadata lost physical definition or provenance")
endif()

execute_process(
    COMMAND "${TUTRAST_EXE}" diffusion
            --states "${states}" --edges "${edges}" --cell "${cell}"
            --temperature 300 --output-prefix "${TEST_ROOT}/solved"
    RESULT_VARIABLE diffusion_status
    OUTPUT_VARIABLE diffusion_output
    ERROR_VARIABLE diffusion_error
)
if(NOT diffusion_status EQUAL 0)
    message(FATAL_ERROR "exported network did not solve: ${diffusion_error}; ${diffusion_output}")
endif()
file(READ "${TEST_ROOT}/solved_diffusion_tensor.json" result)
if(NOT result MATCHES "\"converged\": true"
   OR NOT result MATCHES "\"connected\": true"
   OR NOT result MATCHES "\"effective_dimension\": 1"
   OR NOT result MATCHES "\"detailed_balance_within_tolerance\": true")
    message(FATAL_ERROR "exported legacy network failed deterministic diffusion gates: ${result}")
endif()
