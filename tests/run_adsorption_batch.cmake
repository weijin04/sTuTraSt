file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}")
set(prefix "${TEST_ROOT}/scan")
execute_process(
    COMMAND "${TUTRAST_EXE}" adsorption-batch
        --manifest "${FIXTURE_DIR}/manifest.csv"
        --output-prefix "${prefix}"
    RESULT_VARIABLE status
    OUTPUT_VARIABLE stdout
    ERROR_VARIABLE stderr
)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "adsorption batch failed: ${stderr}")
endif()
foreach(output
    "${prefix}_batch_summary.json"
    "${prefix}_batch_summary.csv"
    "${prefix}_combined_scan.csv"
    "${prefix}/Kr_300K_adsorption_result.json"
    "${prefix}/Kr_350K_adsorption_result.json")
    if(NOT EXISTS "${output}")
        message(FATAL_ERROR "missing adsorption batch output: ${output}")
    endif()
endforeach()
file(READ "${prefix}_batch_summary.json" summary)
foreach(required "\"completed_count\":2" "\"failed_count\":0" "Kr_300K" "Kr_350K")
    string(FIND "${summary}" "${required}" position)
    if(position EQUAL -1)
        message(FATAL_ERROR "adsorption batch summary missing ${required}")
    endif()
endforeach()
file(READ "${prefix}_combined_scan.csv" scan)
string(REGEX MATCHALL "Kr_300K," rows_300 "${scan}")
list(LENGTH rows_300 count_300)
string(REGEX MATCHALL "Kr_350K," rows_350 "${scan}")
list(LENGTH rows_350 count_350)
if(NOT count_300 EQUAL 4 OR NOT count_350 EQUAL 4)
    message(FATAL_ERROR "combined scan does not contain both four-point temperature scans")
endif()

# A bad job must not erase or prevent the valid job result.
set(failure_manifest "${TEST_ROOT}/failure_manifest.csv")
file(READ "${FIXTURE_DIR}/manifest.csv" manifest)
string(REPLACE "Kr_350K,langmuir.csv" "Kr_350K,missing.csv" manifest "${manifest}")
string(REPLACE "langmuir.csv" "${FIXTURE_DIR}/langmuir.csv" manifest "${manifest}")
file(WRITE "${failure_manifest}" "${manifest}")
set(failure_prefix "${TEST_ROOT}/failure")
file(MAKE_DIRECTORY "${failure_prefix}")
file(WRITE "${failure_prefix}/Kr_350K_adsorption_result.json" "stale")
file(WRITE "${failure_prefix}/Kr_350K_loading_scan.csv" "stale")
execute_process(
    COMMAND "${TUTRAST_EXE}" adsorption-batch
        --manifest "${failure_manifest}"
        --output-prefix "${failure_prefix}"
    RESULT_VARIABLE failure_status
)
if(NOT failure_status EQUAL 1)
    message(FATAL_ERROR "partially failed batch did not return status 1")
endif()
if(NOT EXISTS "${failure_prefix}/Kr_300K_adsorption_result.json")
    message(FATAL_ERROR "valid job was lost when another batch job failed")
endif()
if(EXISTS "${failure_prefix}/Kr_350K_adsorption_result.json"
   OR EXISTS "${failure_prefix}/Kr_350K_loading_scan.csv")
    message(FATAL_ERROR "failed job retained stale outputs")
endif()
file(READ "${failure_prefix}_batch_summary.json" failure_summary)
string(FIND "${failure_summary}" "\"failed_count\":1" position)
if(position EQUAL -1)
    message(FATAL_ERROR "failure-isolation summary did not record one failed job")
endif()
