if(NOT DEFINED TUTRAST_EXE OR NOT DEFINED TEST_ROOT)
    message(FATAL_ERROR "TUTRAST_EXE and TEST_ROOT are required")
endif()

file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}")

foreach(help_args "--help" "pes-grid;--help" "path;--help" "diffusion;--help" "ensemble;--help")
    execute_process(
        COMMAND "${TUTRAST_EXE}" ${help_args}
        WORKING_DIRECTORY "${TEST_ROOT}"
        RESULT_VARIABLE status
        OUTPUT_VARIABLE output
        ERROR_VARIABLE error
    )
    if(NOT status EQUAL 0)
        message(FATAL_ERROR "Help failed for ${help_args}: ${error}")
    endif()
endforeach()

file(GLOB generated RELATIVE "${TEST_ROOT}" "${TEST_ROOT}/*")
if(generated)
    message(FATAL_ERROR "Help generated unexpected files: ${generated}")
endif()
