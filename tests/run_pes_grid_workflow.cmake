if(NOT DEFINED TUTRAST_EXE OR NOT DEFINED CIF_FILE OR NOT DEFINED TEST_ROOT)
    message(FATAL_ERROR "PES workflow inputs are required")
endif()
file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}/generated")
file(COPY "${CIF_FILE}" DESTINATION "${TEST_ROOT}")
file(WRITE "${TEST_ROOT}/pseudo_atoms.def"
    "C yes C C 0\nO yes O O_carb 0\nKr yes Kr Kr 0\nXe yes Xe Xe 0\n")
file(WRITE "${TEST_ROOT}/force_field_mixing_rules.def"
    "truncated\nC lennard-jones 52.8 3.43\nO_carb lennard-jones 30.2 3.12\nKr lennard-jones 115 3.47\nXe lennard-jones 221 4.10\n")
file(WRITE "${TEST_ROOT}/pes.args"
    "framework.cif\ngenerated/Kr.cube\n--probe\nKr\n--spacing\n1.5\n--cutoff\n2\n--n_jobs\n1\n")
file(WRITE "${TEST_ROOT}/manifest.csv"
    "schema_version,task_id,parent_task_ids,command,arguments_file,result_file,structure_id,gas_or_mixture,temperature_K,pressure_Pa,composition,framework_model,flexibility_level,restart_count\n"
    "1,pes,,pes-grid,pes.args,generated/Kr.cube,framework-smoke,Kr,300,not_applicable,Kr:1,rigid,rigid,0\n")

execute_process(
    COMMAND "${TUTRAST_EXE}" workflow --manifest "${TEST_ROOT}/manifest.csv"
        --cache-dir "${TEST_ROOT}/cache" --output-prefix "${TEST_ROOT}/first"
    RESULT_VARIABLE first_status ERROR_VARIABLE first_error
)
if(NOT first_status EQUAL 0)
    message(FATAL_ERROR "first PES workflow failed: ${first_error}")
endif()
foreach(output "${TEST_ROOT}/generated/Kr.cube" "${TEST_ROOT}/generated/Kr.cube.json")
    if(NOT EXISTS "${output}")
        message(FATAL_ERROR "PES workflow output missing: ${output}")
    endif()
endforeach()
file(SHA256 "${TEST_ROOT}/generated/Kr.cube" first_hash)
file(REMOVE "${TEST_ROOT}/generated/Kr.cube" "${TEST_ROOT}/generated/Kr.cube.json")

execute_process(
    COMMAND "${TUTRAST_EXE}" workflow --manifest "${TEST_ROOT}/manifest.csv"
        --cache-dir "${TEST_ROOT}/cache" --output-prefix "${TEST_ROOT}/second"
    RESULT_VARIABLE second_status ERROR_VARIABLE second_error
)
if(NOT second_status EQUAL 0)
    message(FATAL_ERROR "cached PES workflow failed: ${second_error}")
endif()
foreach(output "${TEST_ROOT}/generated/Kr.cube" "${TEST_ROOT}/generated/Kr.cube.json")
    if(NOT EXISTS "${output}")
        message(FATAL_ERROR "cached PES artifact missing: ${output}")
    endif()
endforeach()
file(SHA256 "${TEST_ROOT}/generated/Kr.cube" second_hash)
if(NOT first_hash STREQUAL second_hash)
    message(FATAL_ERROR "cached PES cube changed")
endif()
file(READ "${TEST_ROOT}/second_workflow.json" second_summary)
if(NOT second_summary MATCHES "\"cache_hit\":true"
   OR NOT second_summary MATCHES "\"artifact_count\":2")
    message(FATAL_ERROR "PES artifact bundle was not restored from cache")
endif()

file(WRITE "${TEST_ROOT}/force_field_mixing_rules.def"
    "truncated\nC lennard-jones 52.8 3.43\nO_carb lennard-jones 30.2 3.12\nKr lennard-jones 130 3.47\nXe lennard-jones 221 4.10\n")
file(REMOVE "${TEST_ROOT}/generated/Kr.cube" "${TEST_ROOT}/generated/Kr.cube.json")
execute_process(
    COMMAND "${TUTRAST_EXE}" workflow --manifest "${TEST_ROOT}/manifest.csv"
        --cache-dir "${TEST_ROOT}/cache" --output-prefix "${TEST_ROOT}/changed"
    RESULT_VARIABLE changed_status ERROR_VARIABLE changed_error
)
if(NOT changed_status EQUAL 0)
    message(FATAL_ERROR "changed-force-field PES workflow failed: ${changed_error}")
endif()
file(READ "${TEST_ROOT}/changed_workflow.json" changed_summary)
if(NOT changed_summary MATCHES "\"cache_hit\":false")
    message(FATAL_ERROR "implicit force-field change did not invalidate PES cache")
endif()
