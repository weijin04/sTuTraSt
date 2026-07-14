if(NOT DEFINED TUTRAST_EXE OR NOT DEFINED FIXTURE_DIR OR NOT DEFINED TEST_ROOT)
    message(FATAL_ERROR "TUTRAST_EXE, FIXTURE_DIR and TEST_ROOT are required")
endif()

file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}")
file(COPY "${FIXTURE_DIR}/grid.cube" "${FIXTURE_DIR}/input.param"
     DESTINATION "${TEST_ROOT}")

execute_process(
    COMMAND "${CMAKE_COMMAND}" -E env TUTRAST_KMC_SEED=424242 "${TUTRAST_EXE}"
    WORKING_DIRECTORY "${TEST_ROOT}"
    RESULT_VARIABLE status
    OUTPUT_FILE "${TEST_ROOT}/stdout.log"
    ERROR_FILE "${TEST_ROOT}/stderr.log"
)
if(NOT status EQUAL 0)
    file(READ "${TEST_ROOT}/stderr.log" error)
    message(FATAL_ERROR "Legacy fixture failed with ${status}: ${error}")
endif()
if(EXISTS "${TEST_ROOT}/basin_labels.csv")
    message(FATAL_ERROR "default legacy mode unexpectedly wrote a V2 basin-label sidecar")
endif()
file(GLOB unexpected_network_sidecars "${TEST_ROOT}/*_network_*.csv"
                                      "${TEST_ROOT}/*_network_*.json")
if(unexpected_network_sidecars)
    message(FATAL_ERROR "default legacy mode unexpectedly wrote V2 network sidecars")
endif()

set(expected_files
    "basis.dat|f868f7f9a3f3c1175d5eb814763f5e0e054e897a1c8630c3079452e9fa4a0dfc"
    "processes_300.dat|67fd1cbaf0bea6133ad355e0f08f2d929fe23b74a19a53aad8175dcc5652231e"
    "TS_data.out|1d2d12b4b3d547d2e4806a2ecd2089da4d82a7e9b7028ea98240e97845d102dd"
    "tunnel_info.out|00b6d5f00ca37583c8b91cf6864b1e45145eff8e04cfae5fa8fd7c1b1a39d842"
    "BT.dat|f88185024a309c1a4ddc95227134c7c9d1a9e14acaaf6d717445abde5cb24020"
    "Evol_300.dat|a3723af94654bf72b619422cd414530709e77c6e283747193ddb88e507b76919"
    "D_ave_300.dat|6db30e84f818a9ac5a448baa43670616dd4200b1f8dc253191b0eee4d6547ef3"
    "T300_msd1.dat|df3330325f63eed475918e575eeffa8a138e14fdba520c61fde0406f5d824df6"
    "T300_msd2.dat|bd68a569d55fdc69f47bd207ef8a913cb5aab073dfff9c5c525067570fd3f664"
)

foreach(entry IN LISTS expected_files)
    string(REPLACE "|" ";" fields "${entry}")
    list(GET fields 0 filename)
    list(GET fields 1 expected_hash)
    set(path "${TEST_ROOT}/${filename}")
    if(NOT EXISTS "${path}")
        message(FATAL_ERROR "Missing legacy output ${filename}")
    endif()
    file(SHA256 "${path}" actual_hash)
    if(NOT actual_hash STREQUAL expected_hash)
        message(FATAL_ERROR
            "Legacy output ${filename} changed: ${actual_hash} != ${expected_hash}")
    endif()
endforeach()
