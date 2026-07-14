if(NOT DEFINED TUTRAST_EXE OR NOT DEFINED SCRIPT
   OR NOT DEFINED FIXTURE_DIR OR NOT DEFINED TEST_ROOT)
    message(FATAL_ERROR "TUTRAST_EXE, SCRIPT, FIXTURE_DIR, and TEST_ROOT are required")
endif()

file(REMOVE_RECURSE "${TEST_ROOT}")
execute_process(
    COMMAND bash "${SCRIPT}" "${FIXTURE_DIR}" "${TEST_ROOT}" "${TUTRAST_EXE}"
    RESULT_VARIABLE status
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error
)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "grid-to-diffusion example failed: ${error}; ${output}")
endif()

file(GLOB tensors "${TEST_ROOT}/diffusion_T*_diffusion_tensor.json")
if(NOT tensors)
    message(FATAL_ERROR "grid-to-diffusion example emitted no tensor")
endif()
foreach(tensor IN LISTS tensors)
    file(READ "${tensor}" json)
    if(NOT json MATCHES "\"physical_quantity\": \"D_self_infinite\""
       OR NOT json MATCHES "\"converged\": true")
        message(FATAL_ERROR "invalid diffusion tensor ${tensor}")
    endif()
endforeach()
