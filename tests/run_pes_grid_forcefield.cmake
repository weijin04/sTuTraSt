if(NOT DEFINED GENERATOR_EXE OR NOT DEFINED TUTRAST_EXE
   OR NOT DEFINED CIF_FILE OR NOT DEFINED TEST_ROOT)
    message(FATAL_ERROR "PES force-field smoke inputs are required")
endif()
file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}")
file(COPY "${CIF_FILE}" DESTINATION "${TEST_ROOT}")
file(WRITE "${TEST_ROOT}/pseudo_atoms.def"
    "C yes C C 0\nO yes O O_carb 0\nKr yes Kr Kr 0\nXe yes Xe Xe 0\n")
# Deliberately conflicting framework values prove the project preset wins.
file(WRITE "${TEST_ROOT}/force_field_mixing_rules.def"
    "truncated\nC lennard-jones 999 9.99\nO_carb lennard-jones 999 9.99\nKr lennard-jones 115 3.47\nXe lennard-jones 221 4.10\n")
execute_process(
    COMMAND "${GENERATOR_EXE}" "${TEST_ROOT}/framework.cif"
        "${TEST_ROOT}/Kr.cube" --probe Kr --spacing 1.5 --cutoff 2 --n_jobs 1
    RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE error
)
if(NOT status EQUAL 0)
    message(FATAL_ERROR "PES generator failed: ${error}")
endif()
file(READ "${TEST_ROOT}/Kr.cube.json" metadata)
if(NOT metadata MATCHES "\"id\": \"UFF.+Greathouse/uff-greathouse-v1\""
   OR NOT metadata MATCHES "\"base_model\": \"UFF\""
   OR NOT metadata MATCHES "\"base_parameter_file\":"
   OR NOT metadata MATCHES "\"atom_mapping_file\":"
   OR NOT metadata MATCHES "\"mixing_rule\": \"Lorentz-Berthelot\""
   OR NOT metadata MATCHES "\"atom_type\":\"O_carb\",\"epsilon_over_k_K\":70.5,\"sigma_angstrom\":3.11"
   OR NOT metadata MATCHES "\"atom_type\":\"C\",\"epsilon_over_k_K\":47,\"sigma_angstrom\":3.74"
   OR NOT metadata MATCHES "\"electrostatics\": \"not_included_lennard_jones_grid_only\"")
    message(FATAL_ERROR "unified force-field provenance is incomplete: ${metadata}")
endif()
if(NOT output MATCHES "O_carb=70.5 K/3.11 A, C=47 K/3.74 A")
    message(FATAL_ERROR "generator did not report enforced overrides: ${output}")
endif()
execute_process(
    COMMAND "${TUTRAST_EXE}" pes-grid "${TEST_ROOT}/framework.cif"
        "${TEST_ROOT}/Kr_cli.cube" --probe Kr --spacing 1.5 --cutoff 2 --n_jobs 1
    RESULT_VARIABLE cli_status OUTPUT_VARIABLE cli_output ERROR_VARIABLE cli_error
)
if(NOT cli_status EQUAL 0)
    message(FATAL_ERROR "unified pes-grid command failed: ${cli_error}")
endif()
file(SHA256 "${TEST_ROOT}/Kr.cube" standalone_hash)
file(SHA256 "${TEST_ROOT}/Kr_cli.cube" cli_hash)
if(NOT standalone_hash STREQUAL cli_hash)
    message(FATAL_ERROR "unified and standalone PES cube outputs differ")
endif()
file(READ "${TEST_ROOT}/Kr_cli.cube.json" cli_metadata)
if(NOT cli_metadata MATCHES "UFF.+Greathouse/uff-greathouse-v1"
   OR NOT cli_output MATCHES "O_carb=70.5 K/3.11 A, C=47 K/3.74 A")
    message(FATAL_ERROR "unified PES command lost force-field provenance")
endif()
execute_process(
    COMMAND "${TUTRAST_EXE}" pes-grid "${TEST_ROOT}/framework.cif"
        "${TEST_ROOT}/Kr_external.cube" --probe Kr --spacing 1.5 --cutoff 2
        --n_jobs 1 --force-field-id external-zeolite-lj-v1
        --base-model TraPPE-zeo
    RESULT_VARIABLE external_status ERROR_VARIABLE external_error
)
if(NOT external_status EQUAL 0)
    message(FATAL_ERROR "external PES provenance command failed: ${external_error}")
endif()
file(READ "${TEST_ROOT}/Kr_external.cube.json" external_metadata)
if(NOT external_metadata MATCHES "\"id\": \"external-zeolite-lj-v1\""
   OR NOT external_metadata MATCHES "\"base_model\": \"TraPPE-zeo\"")
    message(FATAL_ERROR "external force-field provenance was relabeled: ${external_metadata}")
endif()
