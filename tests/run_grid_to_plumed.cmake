if(NOT DEFINED TUTRAST_EXE OR NOT DEFINED SCRIPT OR NOT DEFINED FIXTURE_DIR
   OR NOT DEFINED FRAMEWORK OR NOT DEFINED TEST_ROOT)
    message(FATAL_ERROR "grid-to-PLUMED smoke inputs are required")
endif()
file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}/work")
file(COPY "${FIXTURE_DIR}/grid.cube" "${FIXTURE_DIR}/input.param"
     DESTINATION "${TEST_ROOT}/work")
execute_process(
    COMMAND "${CMAKE_COMMAND}" -E env TUTRAST_KMC_SEED=424242
        "${SCRIPT}"
        --workdir "${TEST_ROOT}/work"
        --temperature 300 --framework "${FRAMEWORK}" --probe Kr
        --ts-group 1 --from-basin 1 --to-basin 2
        --tutrast "${TUTRAST_EXE}" --output-prefix "${TEST_ROOT}/mip_style"
    RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE error
)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "one-command grid-to-PLUMED example failed: ${error}")
endif()
foreach(file plumed_path.dat path_multimodel.pdb path_meta.json path.csv)
    if(NOT EXISTS "${TEST_ROOT}/mip_style_${file}")
        message(FATAL_ERROR "one-command example missing ${file}")
    endif()
endforeach()
file(READ "${TEST_ROOT}/mip_style_path_meta.json" metadata)
if(NOT metadata MATCHES "uff-greathouse-v1"
   OR NOT metadata MATCHES "\"status\":\"generated\"")
    message(FATAL_ERROR "one-command example lost force-field or PLUMED provenance")
endif()
