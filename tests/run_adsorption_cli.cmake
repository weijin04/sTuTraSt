file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}")
set(prefix "${TEST_ROOT}/Kr_300K")
execute_process(
    COMMAND "${TUTRAST_EXE}" adsorption
        --isotherm "${FIXTURE}"
        --structure-id synthetic-langmuir
        --gas Kr/UFF
        --source-program synthetic-analytical
        --source-version langmuir-v1
        --source-kind synthetic
        --charge-version not_applicable-neutral-Kr
        --electrostatics-method not_included-lennard-jones-only
        --loading-basis absolute
        --temperature 300
        --loading-model available-site
        --D-self-infinite 1e-9
        --D-self-infinite-se 1e-11
        --D-collective 2e-9
        --D-collective-se 2e-11
        --output-prefix "${prefix}"
    RESULT_VARIABLE status
    OUTPUT_VARIABLE stdout
    ERROR_VARIABLE stderr
)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "adsorption command failed: ${stderr}")
endif()
if(NOT EXISTS "${prefix}_adsorption_result.json"
   OR NOT EXISTS "${prefix}_loading_scan.csv")
    message(FATAL_ERROR "adsorption outputs are missing")
endif()
file(READ "${prefix}_adsorption_result.json" json)
foreach(required
    "\"D_self_loading\""
    "\"D_collective\""
    "\"D_transport\""
    "UFF+Greathouse/uff-greathouse-v1"
    "imported_isotherm_with_explicit_loading_models")
    string(FIND "${json}" "${required}" position)
    if(position EQUAL -1)
        message(FATAL_ERROR "adsorption JSON missing ${required}")
    endif()
endforeach()
string(FIND "${stdout}" "derived_from_collective_and_thermodynamic_factor" position)
if(position EQUAL -1)
    message(FATAL_ERROR "adsorption summary did not state transport derivation")
endif()
