if(NOT DEFINED TUTRAST_EXE OR NOT DEFINED FIXTURE_DIR
   OR NOT DEFINED MARKOV_FIXTURE_DIR OR NOT DEFINED TEST_ROOT)
    message(FATAL_ERROR "parallel ensemble test inputs are required")
endif()
file(REMOVE_RECURSE "${TEST_ROOT}")
foreach(id a b)
    file(MAKE_DIRECTORY "${TEST_ROOT}/${id}")
    file(COPY "${FIXTURE_DIR}/grid.cube" "${FIXTURE_DIR}/input.param"
              "${FIXTURE_DIR}/framework.cif" DESTINATION "${TEST_ROOT}/${id}")
    execute_process(
        COMMAND "${CMAKE_COMMAND}" -E env TUTRAST_KMC_SEED=424242
            "${TUTRAST_EXE}" analyze
            --export-basin-labels "${TEST_ROOT}/${id}/basin_labels.csv"
        WORKING_DIRECTORY "${TEST_ROOT}/${id}"
        RESULT_VARIABLE analyze_status ERROR_VARIABLE analyze_error OUTPUT_QUIET
    )
    if(NOT analyze_status EQUAL 0)
        message(FATAL_ERROR "parallel fixture analysis failed: ${analyze_error}")
    endif()
endforeach()
file(WRITE "${TEST_ROOT}/manifest.csv"
    "conformer_id,structure_file,grid_file,weight,temperature,network_states_file,network_edges_file,cell_file,basis_file,ts_file,processes_file,basin_labels_file\n"
    "a,a/framework.cif,a/grid.cube,0.5,300,${MARKOV_FIXTURE_DIR}/network_states.csv,${MARKOV_FIXTURE_DIR}/network_edges.csv,${MARKOV_FIXTURE_DIR}/cell.dat,a/basis.dat,a/TS_data.out,a/processes_300.dat,a/basin_labels.csv\n"
    "b,b/framework.cif,b/grid.cube,0.5,300,${MARKOV_FIXTURE_DIR}/network_states.csv,${MARKOV_FIXTURE_DIR}/network_edges.csv,${MARKOV_FIXTURE_DIR}/cell.dat,b/basis.dat,b/TS_data.out,b/processes_300.dat,b/basin_labels.csv\n")
execute_process(
    COMMAND "${TUTRAST_EXE}" ensemble --manifest "${TEST_ROOT}/manifest.csv"
        --probe Kr --all-processes --threads 2 --output-prefix "${TEST_ROOT}/result"
    RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE error
)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "parallel ensemble failed: ${error}")
endif()
if(NOT output MATCHES "Conformer path task threads=2")
    message(FATAL_ERROR "parallel task count missing from stable summary: ${output}")
endif()
foreach(index 0 1)
    if(index EQUAL 0)
        set(id a)
    else()
        set(id b)
    endif()
    if(NOT EXISTS "${TEST_ROOT}/result_task_${index}_${id}_process_1_path_meta.json")
        message(FATAL_ERROR "missing parallel conformer ${id} path output")
    endif()
endforeach()
