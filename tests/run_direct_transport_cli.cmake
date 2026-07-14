file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}")
execute_process(
    COMMAND bash "${FIXTURE_DIR}/generate_synthetic_nemd.sh" "${TEST_ROOT}/input"
    RESULT_VARIABLE generate_status
    ERROR_VARIABLE generate_stderr
)
if(NOT generate_status EQUAL 0)
    message(FATAL_ERROR "direct fixture generation failed: ${generate_stderr}")
endif()
set(prefix "${TEST_ROOT}/result")
execute_process(
    COMMAND "${TUTRAST_EXE}" direct-transport
        --manifest "${TEST_ROOT}/input/nemd_runs.csv"
        --series "${TEST_ROOT}/input/nemd_timeseries.csv"
        --components A:0.5,B:0.5
        --selectivity A/B
        --temperature 300
        --feed-pressure 100000
        --permeate-pressure 10000
        --direction x
        --source-program synthetic-nemd
        --source-version v1
        --source-kind synthetic
        --charge-version not-applicable-synthetic
        --electrostatics-method not-applicable-synthetic
        --output-prefix "${prefix}"
    RESULT_VARIABLE status
    OUTPUT_VARIABLE stdout
    ERROR_VARIABLE stderr
)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "direct-transport command failed: ${stderr}\n${stdout}")
endif()
foreach(output
    "${prefix}_direct_transport.json"
    "${prefix}_direct_runs.csv"
    "${prefix}_direct_conditions.csv"
    "${prefix}_direct_matrix.csv"
    "${prefix}_direct_transport_visualization.svg")
    if(NOT EXISTS "${output}")
        message(FATAL_ERROR "missing direct-transport output: ${output}")
    endif()
endforeach()
file(READ "${prefix}_direct_transport.json" result)
foreach(required
    "\"status\":\"converged\""
    "\"linear_response_passed\":true"
    "\"finite_size_passed\":true"
    "\"D_transport\":{\"status\":\"computed\""
    "\"alpha_flux\":{\"status\":\"computed\""
    "UFF+Greathouse/uff-greathouse-v1")
    string(FIND "${result}" "${required}" position)
    if(position EQUAL -1)
        message(FATAL_ERROR "direct result missing ${required}")
    endif()
endforeach()
string(FIND "${stdout}" "Direct transport runs=16" position)
if(position EQUAL -1)
    message(FATAL_ERROR "direct terminal summary missing")
endif()
