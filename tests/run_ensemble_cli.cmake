if(NOT DEFINED TUTRAST_EXE OR NOT DEFINED TEST_ROOT)
    message(FATAL_ERROR "TUTRAST_EXE and TEST_ROOT are required")
endif()
file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}")
file(WRITE "${TEST_ROOT}/a.cif" "data_a\n")
file(WRITE "${TEST_ROOT}/b.cif" "data_b\n")
file(WRITE "${TEST_ROOT}/a.cube" "grid\n")
file(WRITE "${TEST_ROOT}/b.cube" "grid\n")
file(WRITE "${TEST_ROOT}/cell.dat" "10 0 0\n0 10 0\n0 0 10\n")
foreach(id a b)
    file(WRITE "${TEST_ROOT}/${id}_states.csv"
        "state_id,frac_x,frac_y,frac_z,free_energy_kjmol,equilibrium_probability\n"
        "s0,0,0,0,0,1\n")
endforeach()
file(WRITE "${TEST_ROOT}/a_edges.csv"
    "edge_id,from_state,to_state,rate_per_s,image_a,image_b,image_c,kappa\n"
    "plus,s0,s0,1,1,0,0,1\nminus,s0,s0,1,-1,0,0,1\n")
file(WRITE "${TEST_ROOT}/b_edges.csv"
    "edge_id,from_state,to_state,rate_per_s,image_a,image_b,image_c,kappa\n"
    "plus,s0,s0,3,1,0,0,1\nminus,s0,s0,3,-1,0,0,1\n")
file(WRITE "${TEST_ROOT}/manifest.csv"
    "conformer_id,structure_file,grid_file,weight,temperature,network_states_file,network_edges_file,cell_file\n"
    "a,a.cif,a.cube,0.25,300,a_states.csv,a_edges.csv,cell.dat\n"
    "b,b.cif,b.cube,0.75,300,b_states.csv,b_edges.csv,cell.dat\n")
file(WRITE "${TEST_ROOT}/switch.csv"
    "edge_id,from_conformer,to_conformer,temperature,rate_per_s\n"
    "ab,a,b,300,3\nba,b,a,300,1\n")
file(WRITE "${TEST_ROOT}/mapping.csv"
    "from_conformer,to_conformer,from_state,to_state\n"
    "a,b,s0,s0\nb,a,s0,s0\n")
execute_process(
    COMMAND "${TUTRAST_EXE}" ensemble
        --manifest "${TEST_ROOT}/manifest.csv"
        --probe Kr
        --switching-rates "${TEST_ROOT}/switch.csv"
        --basin-mapping "${TEST_ROOT}/mapping.csv"
        --output-prefix "${TEST_ROOT}/result"
    RESULT_VARIABLE status
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error
)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "ensemble CLI failed: ${error}")
endif()
foreach(suffix conformer_diffusion.csv conformer_provenance.csv ensemble_diffusion.json
               joint_conformer_diffusion.json joint_network_states.csv joint_network_edges.csv)
    if(NOT EXISTS "${TEST_ROOT}/result_${suffix}")
        message(FATAL_ERROR "missing ensemble output ${suffix}")
    endif()
endforeach()
file(READ "${TEST_ROOT}/result_ensemble_diffusion.json" json)
if(NOT json MATCHES "\"fast_switching_status\": \"computed\"")
    message(FATAL_ERROR "fast switching result missing: ${json}")
endif()
