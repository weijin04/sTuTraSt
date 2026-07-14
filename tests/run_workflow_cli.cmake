file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}/input")
execute_process(
    COMMAND bash "${FIXTURE_DIR}/generate_synthetic_nemd.sh" "${TEST_ROOT}/input"
    RESULT_VARIABLE generate_status
)
if(NOT generate_status EQUAL 0)
    message(FATAL_ERROR "workflow fixture generation failed")
endif()
set(task_prefix "${TEST_ROOT}/direct/result")
file(MAKE_DIRECTORY "${TEST_ROOT}/direct")
file(WRITE "${TEST_ROOT}/direct.args"
"--manifest\n${TEST_ROOT}/input/nemd_runs.csv\n--series\n${TEST_ROOT}/input/nemd_timeseries.csv\n--components\nA:0.5,B:0.5\n--selectivity\nA/B\n--temperature\n300\n--feed-pressure\n100000\n--permeate-pressure\n10000\n--direction\nx\n--source-program\nsynthetic-nemd\n--source-version\nv1\n--source-kind\nsynthetic\n--charge-version\nnot-applicable-synthetic\n--electrostatics-method\nnot-applicable-synthetic\n--output-prefix\n${task_prefix}\n")
file(WRITE "${TEST_ROOT}/invalid.args" "--unknown-option\nvalue\n")
file(WRITE "${TEST_ROOT}/manifest.csv"
"schema_version,task_id,parent_task_ids,command,arguments_file,result_file,structure_id,gas_or_mixture,temperature_K,pressure_Pa,composition,framework_model,flexibility_level,restart_count\n"
"1,direct,,direct-transport,direct.args,direct/result_direct_transport.json,synthetic,A+B,300,100000,A:0.5;B:0.5,synthetic-rigid,rigid,0\n"
"1,broken,,mixture,invalid.args,broken.json,synthetic,A+B,300,100000,A:0.5;B:0.5,synthetic-rigid,rigid,1\n"
"1,child,broken,direct-transport,direct.args,child.json,synthetic,A+B,300,100000,A:0.5;B:0.5,synthetic-rigid,rigid,0\n")

execute_process(
    COMMAND "${TUTRAST_EXE}" workflow
        --manifest "${TEST_ROOT}/manifest.csv"
        --cache-dir "${TEST_ROOT}/cache"
        --jobs 2
        --output-prefix "${TEST_ROOT}/first"
    RESULT_VARIABLE first_status
)
if(NOT first_status EQUAL 3)
    message(FATAL_ERROR "workflow should report isolated failure, got ${first_status}")
endif()
if(NOT EXISTS "${TEST_ROOT}/direct/result_direct_transport.json")
    message(FATAL_ERROR "successful workflow task output missing")
endif()
file(GLOB direct_artifacts "${TEST_ROOT}/direct/result_*")
file(REMOVE ${direct_artifacts})
execute_process(
    COMMAND "${TUTRAST_EXE}" workflow
        --manifest "${TEST_ROOT}/manifest.csv"
        --cache-dir "${TEST_ROOT}/cache"
        --jobs 2
        --output-prefix "${TEST_ROOT}/second"
    RESULT_VARIABLE second_status
)
if(NOT second_status EQUAL 3)
    message(FATAL_ERROR "second workflow should preserve isolated failure")
endif()
foreach(output
    "${TEST_ROOT}/direct/result_direct_transport.json"
    "${TEST_ROOT}/direct/result_direct_runs.csv"
    "${TEST_ROOT}/direct/result_direct_conditions.csv"
    "${TEST_ROOT}/direct/result_direct_matrix.csv"
    "${TEST_ROOT}/direct/result_direct_transport_visualization.svg"
    "${TEST_ROOT}/second_workflow.json"
    "${TEST_ROOT}/second_screening.csv"
    "${TEST_ROOT}/second_report.html")
    if(NOT EXISTS "${output}")
        message(FATAL_ERROR "workflow output missing: ${output}")
    endif()
endforeach()
file(READ "${TEST_ROOT}/second_workflow.json" summary)
foreach(required
    "\"jobs\":2"
    "\"task_id\":\"direct\""
    "\"cache_hit\":true"
    "\"artifact_count\":5"
    "\"status\":\"failed\""
    "\"status\":\"dependency_failed\"")
    string(FIND "${summary}" "${required}" position)
    if(position EQUAL -1)
        message(FATAL_ERROR "workflow summary missing ${required}")
    endif()
endforeach()
file(READ "${TEST_ROOT}/second_screening.csv" screening)
string(FIND "${screening}" "5.666666666666667" position)
if(position EQUAL -1)
    message(FATAL_ERROR "workflow screening summary did not preserve direct alpha_flux")
endif()
string(FIND "${screening}" "computed_matrix_in_result_file" position)
if(position EQUAL -1)
    message(FATAL_ERROR "workflow screening summary did not link D_transport")
endif()
