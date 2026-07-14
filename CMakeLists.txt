cmake_minimum_required(VERSION 3.10)
if(POLICY CMP0074)
    cmake_policy(SET CMP0074 NEW)
endif()
project(TuTraSt VERSION 1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(TUTRAST_ARCH_FLAGS "" CACHE STRING "Optional architecture tuning flags")
separate_arguments(TUTRAST_ARCH_FLAG_LIST NATIVE_COMMAND "${TUTRAST_ARCH_FLAGS}")

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-Wall -Wextra -pipe)
    foreach(release_flag -O3 -DNDEBUG)
        add_compile_options($<$<CONFIG:Release>:${release_flag}>)
    endforeach()
    foreach(arch_flag IN LISTS TUTRAST_ARCH_FLAG_LIST)
        add_compile_options($<$<CONFIG:Release>:${arch_flag}>)
    endforeach()
    include(CheckIPOSupported)
    check_ipo_supported(RESULT ipo_supported OUTPUT ipo_error)
    if(ipo_supported)
        set(CMAKE_INTERPROCEDURAL_OPTIMIZATION_RELEASE ON)
    endif()
endif()

option(TUTRAST_ENABLE_OPENMP "Enable OpenMP where supported" ON)
option(TUTRAST_BUILD_BENCHMARKS "Build standalone performance benchmarks" OFF)
if(TUTRAST_ENABLE_OPENMP)
    find_package(OpenMP)
endif()

set(SOURCES
    src/main.cpp
    src/cli.cpp
    src/legacy_analyze.cpp
    src/legacy_network_export.cpp
    src/basin_labels.cpp
    src/grid_geometry.cpp
    src/potential_grid.cpp
    src/path_graph.cpp
    src/minimax_search.cpp
    src/k_path_search.cpp
    src/coarse_path_search.cpp
    src/bidirectional_path_search.cpp
    src/path_io.cpp
    src/path_endpoints.cpp
    src/path_simplification.cpp
    src/path_smoothing.cpp
    src/path_quality.cpp
    src/framework_io.cpp
    src/plumed_export.cpp
    src/path_resampling.cpp
    src/path_export.cpp
    src/path_command.cpp
    src/pes_grid_v10_cpp.cpp
    src/sha256.cpp
    src/platform_schema.cpp
    src/upgrade_policy.cpp
    src/markov_diffusion.cpp
    src/kmc_validation.cpp
    src/network_io.cpp
    src/diffusion_command.cpp
    src/ensemble_manifest.cpp
    src/ensemble_analysis.cpp
    src/ensemble_command.cpp
    src/ensemble_topology.cpp
    src/conformer_network.cpp
    src/convergence_analysis.cpp
    src/convergence_command.cpp
    src/probe_comparison_command.cpp
    src/adsorption_analysis.cpp
    src/adsorption_command.cpp
    src/adsorption_batch_command.cpp
    src/mixture_transport.cpp
    src/mixture_command.cpp
    src/direct_transport.cpp
    src/direct_transport_command.cpp
    src/workflow_cache.cpp
    src/runtime_provenance.cpp
    src/workflow_command.cpp
    src/scientific_visualization.cpp
    src/cube_parser.cpp
    src/input_parser.cpp
    src/grid.cpp
    src/cluster.cpp
    src/transition_state.cpp
    src/tunnel.cpp
    src/pbc.cpp
    src/output_writer.cpp
    src/kmc.cpp
    src/matrix_utils.cpp
)

set(HEADERS
    include/cube_parser.h
    include/input_parser.h
    include/grid.h
    include/cluster.h
    include/transition_state.h
    include/tunnel.h
    include/pbc.h
    include/output_writer.h
    include/kmc.h
    include/types.h
    include/matrix_utils.h
    include/cli.h
    include/legacy_analyze.h
    include/legacy_network_export.h
    include/basin_labels.h
    include/grid_geometry.h
    include/potential_grid.h
    include/provenance.h
    include/path_graph.h
    include/minimax_search.h
    include/k_path_search.h
    include/coarse_path_search.h
    include/bidirectional_path_search.h
    include/path_io.h
    include/path_endpoints.h
    include/path_simplification.h
    include/path_smoothing.h
    include/path_quality.h
    include/framework_io.h
    include/plumed_export.h
    include/path_resampling.h
    include/path_export.h
    include/path_command.h
    include/pes_grid_command.h
    include/sha256.h
    include/platform_schema.h
    include/upgrade_policy.h
    include/markov_diffusion.h
    include/kmc_validation.h
    include/network_io.h
    include/diffusion_command.h
    include/ensemble_manifest.h
    include/ensemble_analysis.h
    include/ensemble_command.h
    include/ensemble_topology.h
    include/conformer_network.h
    include/convergence_analysis.h
    include/convergence_command.h
    include/probe_comparison_command.h
    include/adsorption_analysis.h
    include/adsorption_command.h
    include/adsorption_batch_command.h
    include/mixture_transport.h
    include/mixture_command.h
    include/direct_transport.h
    include/direct_transport_command.h
    include/workflow_cache.h
    include/runtime_provenance.h
    include/workflow_command.h
    include/scientific_visualization.h
)

add_executable(tutrast ${SOURCES} ${HEADERS})
target_include_directories(tutrast PRIVATE include)
target_link_libraries(tutrast PRIVATE m)
execute_process(
    COMMAND git rev-parse --short=12 HEAD
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    OUTPUT_VARIABLE TUTRAST_GIT_COMMIT
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET
)
if(NOT TUTRAST_GIT_COMMIT)
    set(TUTRAST_GIT_COMMIT unknown)
endif()
target_compile_definitions(tutrast PRIVATE
    TUTRAST_GIT_COMMIT="${TUTRAST_GIT_COMMIT}"
    TUTRAST_BUILD_TYPE="$<CONFIG>"
)

add_executable(generate_pes_grid_v10_cpp src/pes_grid_v10_cpp.cpp)
target_compile_definitions(generate_pes_grid_v10_cpp PRIVATE TUTRAST_PES_GRID_STANDALONE=1)
target_include_directories(generate_pes_grid_v10_cpp PRIVATE include)
target_link_libraries(generate_pes_grid_v10_cpp PRIVATE m)
if(OpenMP_CXX_FOUND)
    target_link_libraries(tutrast PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(generate_pes_grid_v10_cpp PRIVATE OpenMP::OpenMP_CXX)
endif()

install(TARGETS tutrast DESTINATION bin)

if(TUTRAST_BUILD_BENCHMARKS)
    add_executable(benchmark_markov_diffusion
        benchmarks/benchmark_markov_diffusion.cpp
        src/grid_geometry.cpp
        src/markov_diffusion.cpp
    )
    target_include_directories(benchmark_markov_diffusion PRIVATE include)

    add_executable(benchmark_mixture_transport
        benchmarks/benchmark_mixture_transport.cpp
        src/mixture_transport.cpp
        src/upgrade_policy.cpp
    )
    target_include_directories(benchmark_mixture_transport PRIVATE include)
endif()

include(CTest)
if(BUILD_TESTING)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    add_executable(test_cli tests/test_cli.cpp src/cli.cpp)
    target_include_directories(test_cli PRIVATE include)
    add_test(NAME cli_dispatch COMMAND test_cli)
    if(Python3_Interpreter_FOUND)
        add_test(
            NAME python_api_smoke
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_python_api.py
                $<TARGET_FILE:tutrast>
        )
        add_test(
            NAME reference_transport
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_reference_transport.py
        )
        add_test(
            NAME rate_calibration
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_rate_calibration.py
                ${CMAKE_CURRENT_SOURCE_DIR}/scripts/evaluate_rate_calibration.py
        )
        add_test(
            NAME tabpfn_feature_contract
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_tabpfn_feature_contract.py
                ${CMAKE_CURRENT_SOURCE_DIR}/scripts/evaluate_tabpfn_residual.py
        )
        add_test(
            NAME crystal_feature_parser
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_crystal_feature_parser.py
                ${CMAKE_CURRENT_SOURCE_DIR}/scripts/extract_crystal_features.py
        )
    endif()

    add_executable(test_minimax_search
        tests/test_minimax_search.cpp
        src/grid_geometry.cpp
        src/potential_grid.cpp
        src/path_graph.cpp
        src/minimax_search.cpp
        src/k_path_search.cpp
        src/coarse_path_search.cpp
        src/bidirectional_path_search.cpp
    )
    target_include_directories(test_minimax_search PRIVATE include)
    add_test(NAME minimax_search COMMAND test_minimax_search)

    add_executable(test_platform_schema
        tests/test_platform_schema.cpp
        src/platform_schema.cpp
        src/upgrade_policy.cpp
    )
    target_include_directories(test_platform_schema PRIVATE include)
    add_test(NAME platform_schema COMMAND test_platform_schema)

    add_executable(test_scientific_visualization
        tests/test_scientific_visualization.cpp
        src/scientific_visualization.cpp
    )
    target_include_directories(test_scientific_visualization PRIVATE include)
    add_test(
        NAME scientific_visualization
        COMMAND test_scientific_visualization
            ${CMAKE_CURRENT_BINARY_DIR}/test-scientific-visualization
    )

    add_executable(test_path_endpoints
        tests/test_path_endpoints.cpp
        src/grid_geometry.cpp
        src/potential_grid.cpp
        src/path_graph.cpp
        src/path_endpoints.cpp
    )
    target_include_directories(test_path_endpoints PRIVATE include)
    add_test(NAME path_endpoints COMMAND test_path_endpoints)

    add_executable(test_path_resampling
        tests/test_path_resampling.cpp
        src/grid_geometry.cpp
        src/path_resampling.cpp
    )
    target_include_directories(test_path_resampling PRIVATE include)
    add_test(NAME path_resampling COMMAND test_path_resampling)

    add_executable(test_path_simplification
        tests/test_path_simplification.cpp
        src/grid_geometry.cpp
        src/potential_grid.cpp
        src/path_graph.cpp
        src/path_simplification.cpp
    )
    target_include_directories(test_path_simplification PRIVATE include)
    add_test(NAME path_simplification COMMAND test_path_simplification)

    add_executable(test_path_smoothing
        tests/test_path_smoothing.cpp
        src/grid_geometry.cpp
        src/potential_grid.cpp
        src/path_graph.cpp
        src/path_smoothing.cpp
    )
    target_include_directories(test_path_smoothing PRIVATE include)
    add_test(NAME path_smoothing COMMAND test_path_smoothing)

    add_executable(test_path_quality
        tests/test_path_quality.cpp
        src/grid_geometry.cpp
        src/potential_grid.cpp
        src/path_graph.cpp
        src/path_quality.cpp
    )
    target_include_directories(test_path_quality PRIVATE include)
    add_test(NAME path_quality COMMAND test_path_quality)

    add_executable(test_framework_io
        tests/test_framework_io.cpp
        src/grid_geometry.cpp
        src/framework_io.cpp
    )
    target_include_directories(test_framework_io PRIVATE include)
    add_test(NAME framework_io COMMAND test_framework_io
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/framework_smoke/framework.cif)

    add_executable(test_plumed_export
        tests/test_plumed_export.cpp
        src/grid_geometry.cpp
        src/framework_io.cpp
        src/plumed_export.cpp
    )
    target_include_directories(test_plumed_export PRIVATE include)
    add_test(NAME plumed_export COMMAND test_plumed_export
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/framework_smoke/framework.cif
        ${CMAKE_CURRENT_BINARY_DIR}/test-plumed-export)

    add_executable(test_markov_diffusion
        tests/test_markov_diffusion.cpp
        src/grid_geometry.cpp
        src/markov_diffusion.cpp
    )
    target_include_directories(test_markov_diffusion PRIVATE include)
    add_test(NAME markov_diffusion COMMAND test_markov_diffusion)

    add_executable(test_kmc_validation
        tests/test_kmc_validation.cpp
        src/grid_geometry.cpp
        src/kmc_validation.cpp
    )
    target_include_directories(test_kmc_validation PRIVATE include)
    if(OpenMP_CXX_FOUND)
        target_link_libraries(test_kmc_validation PRIVATE OpenMP::OpenMP_CXX)
    endif()
    add_test(NAME kmc_validation COMMAND test_kmc_validation)

    add_executable(test_ensemble_manifest
        tests/test_ensemble_manifest.cpp
        src/ensemble_manifest.cpp
    )
    target_include_directories(test_ensemble_manifest PRIVATE include)
    add_test(NAME ensemble_manifest COMMAND test_ensemble_manifest
        ${CMAKE_CURRENT_BINARY_DIR}/test-ensemble-manifest)

    add_executable(test_ensemble_analysis
        tests/test_ensemble_analysis.cpp
        src/grid_geometry.cpp
        src/markov_diffusion.cpp
        src/network_io.cpp
        src/sha256.cpp
        src/ensemble_manifest.cpp
        src/ensemble_analysis.cpp
    )
    target_include_directories(test_ensemble_analysis PRIVATE include)
    add_test(NAME ensemble_analysis COMMAND test_ensemble_analysis
        ${CMAKE_CURRENT_BINARY_DIR}/test-ensemble-analysis)

    add_executable(test_ensemble_topology
        tests/test_ensemble_topology.cpp
        src/grid_geometry.cpp
        src/ensemble_topology.cpp
    )
    target_include_directories(test_ensemble_topology PRIVATE include)
    add_test(NAME ensemble_topology COMMAND test_ensemble_topology
        ${CMAKE_CURRENT_BINARY_DIR}/test-ensemble-topology.csv)

    add_executable(test_conformer_network
        tests/test_conformer_network.cpp
        src/grid_geometry.cpp
        src/markov_diffusion.cpp
        src/conformer_network.cpp
    )
    target_include_directories(test_conformer_network PRIVATE include)
    add_test(NAME conformer_network COMMAND test_conformer_network
        ${CMAKE_CURRENT_BINARY_DIR}/test-conformer-network)

    add_test(
        NAME ensemble_cli_smoke
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-ensemble-cli
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_ensemble_cli.cmake
    )

    if(OpenMP_CXX_FOUND)
        add_test(
            NAME ensemble_parallel_smoke
            COMMAND ${CMAKE_COMMAND}
                -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
                -DFIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/legacy_periodic_smoke
                -DMARKOV_FIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/markov_1d
                -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-ensemble-parallel
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_ensemble_parallel.cmake
        )
    endif()

    add_test(
        NAME diffusion_cli_smoke
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DFIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/markov_1d
            -DDISCONNECTED_FIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/markov_disconnected
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-diffusion-cli
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_diffusion_cli.cmake
    )

    add_test(
        NAME path_cli_smoke
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DFIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/legacy_periodic_smoke
            -DONE_ORIGIN_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/legacy_one_origin
            -DK_PATH_FIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/k_paths
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-path-cli
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_path_cli.cmake
    )

    add_executable(test_grid_geometry
        tests/test_grid_geometry.cpp
        src/grid_geometry.cpp
        src/grid.cpp
        src/cube_parser.cpp
        src/potential_grid.cpp
    )
    target_include_directories(test_grid_geometry PRIVATE include)
    add_test(
        NAME grid_geometry
        COMMAND test_grid_geometry
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/legacy_periodic_smoke/grid.cube
    )

    add_executable(test_convergence_analysis
        tests/test_convergence_analysis.cpp
        src/convergence_analysis.cpp
        src/sha256.cpp
    )
    target_include_directories(test_convergence_analysis PRIVATE include)
    add_test(
        NAME convergence_analysis
        COMMAND test_convergence_analysis
            ${CMAKE_CURRENT_BINARY_DIR}/test-convergence-analysis
    )

    add_executable(test_adsorption_analysis
        tests/test_adsorption_analysis.cpp
        src/adsorption_analysis.cpp
    )

    add_executable(test_public_adsorption_benchmark
        tests/test_public_adsorption_benchmark.cpp
        src/adsorption_analysis.cpp
    )

    add_executable(test_mixture_transport
        tests/test_mixture_transport.cpp
        src/mixture_transport.cpp
        src/upgrade_policy.cpp
    )
    target_include_directories(test_mixture_transport PRIVATE include)
    add_test(NAME mixture_transport COMMAND test_mixture_transport)

    add_executable(test_direct_transport
        tests/test_direct_transport.cpp
        src/direct_transport.cpp
    )
    target_include_directories(test_direct_transport PRIVATE include)
    add_test(NAME direct_transport COMMAND test_direct_transport)

    add_executable(test_workflow_cache
        tests/test_workflow_cache.cpp
        src/workflow_cache.cpp
        src/sha256.cpp
    )
    target_include_directories(test_workflow_cache PRIVATE include)
    add_test(NAME workflow_cache COMMAND test_workflow_cache)

    add_executable(test_runtime_provenance
        tests/test_runtime_provenance.cpp
        src/runtime_provenance.cpp
    )
    target_include_directories(test_runtime_provenance PRIVATE include)
    if(OpenMP_CXX_FOUND)
        target_link_libraries(test_runtime_provenance PRIVATE OpenMP::OpenMP_CXX)
    endif()
    target_compile_definitions(test_runtime_provenance PRIVATE
        TUTRAST_GIT_COMMIT="${TUTRAST_GIT_COMMIT}"
        TUTRAST_BUILD_TYPE="$<CONFIG>"
    )
    add_test(NAME runtime_provenance COMMAND test_runtime_provenance)

    add_test(
        NAME direct_transport_cli_smoke
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DFIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/direct_transport
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-direct-transport-cli
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_direct_transport_cli.cmake
    )

    add_test(
        NAME workflow_cli_smoke
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DFIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/direct_transport
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-workflow-cli
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_workflow_cli.cmake
    )

    add_test(
        NAME pes_grid_workflow_smoke
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DCIF_FILE=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/legacy_periodic_smoke/framework.cif
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-pes-grid-workflow
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_pes_grid_workflow.cmake
    )

    add_test(
        NAME mixture_cli_smoke
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DFIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/mixture
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-mixture-cli
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_mixture_cli.cmake
    )
    target_include_directories(test_public_adsorption_benchmark PRIVATE include)
    add_test(
        NAME public_adsorption_benchmark
        COMMAND test_public_adsorption_benchmark
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/adsorption/nist_rm8850_ch4_298K.csv
    )
    target_include_directories(test_adsorption_analysis PRIVATE include)
    add_test(
        NAME adsorption_analysis
        COMMAND test_adsorption_analysis
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/adsorption/langmuir.csv
    )

    add_test(
        NAME adsorption_cli_smoke
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DFIXTURE=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/adsorption/langmuir.csv
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-adsorption-cli
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_adsorption_cli.cmake
    )

    add_test(
        NAME adsorption_batch_cli_smoke
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DFIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/adsorption
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-adsorption-batch
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_adsorption_batch.cmake
    )

    add_test(
        NAME convergence_cli_smoke
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DFIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/convergence
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-convergence-cli
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_convergence_cli.cmake
    )

    add_test(
        NAME probe_comparison_cli_smoke
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DSCRIPT=${CMAKE_CURRENT_SOURCE_DIR}/examples/run_kr_xe_pair.sh
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-probe-comparison
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_probe_comparison.cmake
    )

    add_test(
        NAME grid_to_plumed_smoke
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DSCRIPT=${CMAKE_CURRENT_SOURCE_DIR}/examples/grid_to_plumed.sh
            -DFIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/legacy_periodic_smoke
            -DFRAMEWORK=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/legacy_periodic_smoke/framework.cif
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-grid-to-plumed
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_grid_to_plumed.cmake
    )

    add_test(
        NAME grid_to_diffusion_smoke
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DSCRIPT=${CMAKE_CURRENT_SOURCE_DIR}/examples/grid_to_diffusion.sh
            -DFIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/legacy_periodic_smoke
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-grid-to-diffusion
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_grid_to_diffusion.cmake
    )

    add_test(
        NAME cli_help_side_effect_free
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-help
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_help_side_effect_free.cmake
    )

    add_test(
        NAME pes_grid_forcefield_smoke
        COMMAND ${CMAKE_COMMAND}
            -DGENERATOR_EXE=$<TARGET_FILE:generate_pes_grid_v10_cpp>
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DCIF_FILE=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/legacy_periodic_smoke/framework.cif
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-pes-forcefield
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_pes_grid_forcefield.cmake
    )

    add_test(
        NAME legacy_output_regression
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DFIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/legacy_periodic_smoke
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-legacy-regression
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_legacy_regression.cmake
    )

    add_test(
        NAME legacy_network_export
        COMMAND ${CMAKE_COMMAND}
            -DTUTRAST_EXE=$<TARGET_FILE:tutrast>
            -DFIXTURE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/legacy_periodic_smoke
            -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/test-legacy-network-export
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_legacy_network_export.cmake
    )
endif()
