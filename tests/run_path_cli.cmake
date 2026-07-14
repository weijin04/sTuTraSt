if(NOT DEFINED TUTRAST_EXE OR NOT DEFINED FIXTURE_DIR
   OR NOT DEFINED ONE_ORIGIN_DIR OR NOT DEFINED TEST_ROOT)
    message(FATAL_ERROR "TUTRAST_EXE, fixture directories and TEST_ROOT are required")
endif()
file(REMOVE_RECURSE "${TEST_ROOT}")
file(MAKE_DIRECTORY "${TEST_ROOT}/legacy")
file(COPY "${FIXTURE_DIR}/grid.cube" "${FIXTURE_DIR}/input.param"
     DESTINATION "${TEST_ROOT}/legacy")
execute_process(
    COMMAND "${CMAKE_COMMAND}" -E env TUTRAST_KMC_SEED=424242 "${TUTRAST_EXE}"
        analyze --export-basin-labels "${TEST_ROOT}/legacy/basin_labels.csv"
    WORKING_DIRECTORY "${TEST_ROOT}/legacy"
    RESULT_VARIABLE analyze_status
    OUTPUT_QUIET ERROR_VARIABLE analyze_error
)
if(NOT analyze_status EQUAL 0)
    message(FATAL_ERROR "legacy prerequisite failed: ${analyze_error}")
endif()

execute_process(
    COMMAND "${TUTRAST_EXE}" path
        --grid "${TEST_ROOT}/legacy/grid.cube"
        --basis "${TEST_ROOT}/legacy/basis.dat"
        --ts "${TEST_ROOT}/legacy/TS_data.out"
        --processes "${TEST_ROOT}/legacy/processes_300.dat"
        --basin-labels "${TEST_ROOT}/legacy/basin_labels.csv"
        --all-processes --neighbors 26 --hard-mask-energy 10
        --frames 32 --smooth energy-aware-spline --smooth-tolerance 0.1
        --probe Kr --output-prefix "${TEST_ROOT}/result"
    RESULT_VARIABLE path_status OUTPUT_VARIABLE path_output ERROR_VARIABLE path_error
)
if(NOT path_status EQUAL 0)
    message(FATAL_ERROR "path CLI failed: ${path_error}")
endif()
foreach(process 1 2 3 4)
    foreach(suffix path.csv path.xyz path_multimodel.pdb path_meta.json energy_profile.csv)
        if(NOT EXISTS "${TEST_ROOT}/result_process_${process}_${suffix}")
            message(FATAL_ERROR "missing process ${process} path output ${suffix}")
        endif()
    endforeach()
endforeach()
file(READ "${TEST_ROOT}/result_process_1_path_meta.json" direct_json)
if(NOT direct_json MATCHES "\"maximum_energy_kjmol\": 2\\.00000000000000000e\\+00"
   OR NOT direct_json MATCHES "\"valid\": true"
   OR NOT direct_json MATCHES "\"ordered_basin_ts_sequence\": true"
   OR NOT direct_json MATCHES "\"resampled_barrier_preserved\": true"
   OR NOT direct_json MATCHES "\"simplification_preserved_regions\": true"
   OR NOT direct_json MATCHES "\"simplified_path_points\": 3"
   OR NOT direct_json MATCHES "\"raw_maximum_energy_kjmol\":"
   OR NOT direct_json MATCHES "\"export_maximum_energy_kjmol\":"
   OR NOT direct_json MATCHES "\"raw_path_length_angstrom\":"
   OR NOT direct_json MATCHES "\"export_path_length_angstrom\":"
   OR NOT direct_json MATCHES "\"raw_integrated_energy_kjmol_angstrom\":"
   OR NOT direct_json MATCHES "\"export_integrated_energy_kjmol_angstrom\":"
   OR NOT direct_json MATCHES "\"hard_mask_minimum_clearance_angstrom\":"
   OR NOT direct_json MATCHES "\"continuous_self_intersection\": false"
   OR NOT direct_json MATCHES "\"lower_unspecified_bypass_found\":"
   OR NOT direct_json MATCHES "\"reverse_path_cache_hit\": false"
   OR NOT direct_json MATCHES "\"frame_spacing_cv_below_5_percent\": true"
   OR NOT direct_json MATCHES "\"export_path_points\": 32"
   OR NOT direct_json MATCHES "\"equal_arc_resampled\": true"
   OR NOT direct_json MATCHES "\"mode\":\"energy-aware-spline\""
   OR NOT direct_json MATCHES "UFF\\+Greathouse/uff-greathouse-v1"
   OR NOT direct_json MATCHES "f3b1c219ab448fb1e309ac8dbdf2130ba21ee9da18c64faf5b145fb2c95c0d7f")
    message(FATAL_ERROR "direct path metadata failed barrier/validation/SHA audit: ${direct_json}")
endif()
file(STRINGS "${TEST_ROOT}/result_process_1_path.csv" resampled_lines)
list(LENGTH resampled_lines resampled_line_count)
if(NOT resampled_line_count EQUAL 33)
    message(FATAL_ERROR "32-frame path CSV must contain one header and 32 rows")
endif()
file(READ "${TEST_ROOT}/result_process_3_path_meta.json" periodic_json)
if(NOT periodic_json MATCHES "\"periodic_crossing\": \\[0,0,1\\]"
   OR NOT periodic_json MATCHES "\"crossing_matches_process\": true"
   OR NOT periodic_json MATCHES "\"adaptive_frame_increase\": true"
   OR NOT periodic_json MATCHES "\"export_path_points\": 33")
    message(FATAL_ERROR "periodic self-path metadata failed crossing audit: ${periodic_json}")
endif()
file(READ "${TEST_ROOT}/result_process_2_path_meta.json" reverse_json)
if(NOT reverse_json MATCHES "\"reverse_path_cache_hit\": true"
   OR NOT reverse_json MATCHES "\"crossing_matches_process\": true")
    message(FATAL_ERROR "reverse path cache was not independently validated: ${reverse_json}")
endif()
file(READ "${TEST_ROOT}/result_process_3_path.csv" periodic_csv)
if(NOT periodic_csv MATCHES ",0,0,1,[^\n]*1\\.00000000000000000e\\+00")
    message(FATAL_ERROR "periodic self-path CSV lacks an unwrapped c image: ${periodic_csv}")
endif()

execute_process(
    COMMAND "${TUTRAST_EXE}" path
        --grid "${TEST_ROOT}/legacy/grid.cube"
        --basis "${TEST_ROOT}/legacy/basis.dat"
        --ts "${TEST_ROOT}/legacy/TS_data.out"
        --processes "${TEST_ROOT}/legacy/processes_300.dat"
        --basin-labels "${TEST_ROOT}/legacy/basin_labels.csv"
        --ts-group 1 --from-basin 1 --to-basin 2
        --hard-mask-energy 10 --smooth energy-aware-spline --smooth-tolerance 0.1
        --output-prefix "${TEST_ROOT}/smoothed"
    RESULT_VARIABLE smooth_status OUTPUT_QUIET ERROR_VARIABLE smooth_error
)
if(NOT smooth_status EQUAL 0)
    message(FATAL_ERROR "energy-aware smoothing CLI failed: ${smooth_error}")
endif()
file(READ "${TEST_ROOT}/smoothed_path_meta.json" smooth_json)
if(NOT smooth_json MATCHES "\"mode\":\"energy-aware-spline\""
   OR NOT smooth_json MATCHES "\"status\":\"not_needed\""
   OR NOT smooth_json MATCHES "\"smoothing_validated\": true"
   OR NOT smooth_json MATCHES "\"smoothing_fallback\": false")
    message(FATAL_ERROR "smoothing metadata is incomplete: ${smooth_json}")
endif()

execute_process(
    COMMAND "${TUTRAST_EXE}" path
        --grid "${TEST_ROOT}/legacy/grid.cube"
        --basis "${TEST_ROOT}/legacy/basis.dat"
        --ts "${TEST_ROOT}/legacy/TS_data.out"
        --processes "${TEST_ROOT}/legacy/processes_300.dat"
        --from-basin 1 --to-basin 2 --k-paths 2
        --output-prefix "${TEST_ROOT}/unsupported"
    RESULT_VARIABLE unsupported_status OUTPUT_QUIET ERROR_VARIABLE unsupported_error
)
if(NOT unsupported_status EQUAL 2 OR EXISTS "${TEST_ROOT}/unsupported_path.csv")
    message(FATAL_ERROR "unsupported k-path request must fail before writing files")
endif()

execute_process(
    COMMAND "${TUTRAST_EXE}" path
        --grid "${TEST_ROOT}/legacy/grid.cube"
        --basis "${TEST_ROOT}/legacy/basis.dat"
        --ts "${TEST_ROOT}/legacy/TS_data.out"
        --processes "${TEST_ROOT}/legacy/processes_300.dat"
        --from-basin 1 --to-basin 2 --frames 19
        --output-prefix "${TEST_ROOT}/bad_frames"
    RESULT_VARIABLE bad_frames_status OUTPUT_QUIET ERROR_VARIABLE bad_frames_error
)
if(NOT bad_frames_status EQUAL 2 OR EXISTS "${TEST_ROOT}/bad_frames_path.csv")
    message(FATAL_ERROR "out-of-range frame count must fail before writing files")
endif()

execute_process(
    COMMAND "${TUTRAST_EXE}" path
        --grid "${TEST_ROOT}/legacy/grid.cube"
        --basis "${ONE_ORIGIN_DIR}/basis.dat"
        --ts "${ONE_ORIGIN_DIR}/TS_data.out"
        --processes "${ONE_ORIGIN_DIR}/processes_300.dat"
        --from-basin 1 --to-basin 2 --index-origin 1
        --hard-mask-energy 10 --output-prefix "${TEST_ROOT}/one_origin"
    RESULT_VARIABLE one_origin_status OUTPUT_QUIET ERROR_VARIABLE one_origin_error
)
if(NOT one_origin_status EQUAL 0)
    message(FATAL_ERROR "one-origin legacy path failed: ${one_origin_error}")
endif()
file(READ "${TEST_ROOT}/one_origin_path.csv" one_origin_csv)
if(NOT one_origin_csv MATCHES "0,0,1,1," OR NOT one_origin_csv MATCHES ",2,1,1,")
    message(FATAL_ERROR "one-origin coordinates were not converted to zero-based grid indices")
endif()

file(READ "${TEST_ROOT}/legacy/basin_labels.csv" labels_text)
string(REPLACE "1,1,1,1,1,1," "1,1,1,1,2,1," bad_labels_text "${labels_text}")
file(WRITE "${TEST_ROOT}/bad_basin_labels.csv" "${bad_labels_text}")
execute_process(
    COMMAND "${TUTRAST_EXE}" path
        --grid "${TEST_ROOT}/legacy/grid.cube"
        --basis "${TEST_ROOT}/legacy/basis.dat"
        --ts "${TEST_ROOT}/legacy/TS_data.out"
        --processes "${TEST_ROOT}/legacy/processes_300.dat"
        --basin-labels "${TEST_ROOT}/bad_basin_labels.csv"
        --ts-group 1 --from-basin 1 --to-basin 2
        --hard-mask-energy 10 --output-prefix "${TEST_ROOT}/bad_labels_result"
    RESULT_VARIABLE bad_labels_status OUTPUT_QUIET ERROR_VARIABLE bad_labels_error
)
if(NOT bad_labels_status EQUAL 2 OR EXISTS "${TEST_ROOT}/bad_labels_result_path.csv")
    message(FATAL_ERROR "inconsistent basin-label sidecar must fail before writing outputs")
endif()
