if(NOT DEFINED TUTRAST_EXE OR NOT DEFINED FIXTURE_DIR
   OR NOT DEFINED ONE_ORIGIN_DIR OR NOT DEFINED K_PATH_FIXTURE_DIR
   OR NOT DEFINED TEST_ROOT)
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
    foreach(suffix path.csv path.xyz path_multimodel.pdb path_meta.json energy_profile.csv
                   path_visualization.svg)
        if(NOT EXISTS "${TEST_ROOT}/result_process_${process}_${suffix}")
            message(FATAL_ERROR "missing process ${process} path output ${suffix}")
        endif()
    endforeach()
endforeach()
file(READ "${TEST_ROOT}/result_process_1_path_visualization.svg" path_svg)
if(NOT path_svg MATCHES "Periodic path and energy profile"
   OR NOT path_svg MATCHES "selected TS region")
    message(FATAL_ERROR "path visualization lacks path/TS semantics")
endif()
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
   OR NOT direct_json MATCHES "\"cube_io_mode\": \"streaming_transpose\""
   OR NOT direct_json MATCHES "\"cube_value_storage_bytes\": 512"
   OR NOT direct_json MATCHES "\"frame_spacing_cv_below_5_percent\": true"
   OR NOT direct_json MATCHES "\"export_path_points\": 32"
   OR NOT direct_json MATCHES "\"equal_arc_resampled\": true"
   OR NOT direct_json MATCHES "\"mode\":\"energy-aware-spline\""
   OR NOT direct_json MATCHES "UFF\\+Greathouse/uff-greathouse-v1"
   OR NOT direct_json MATCHES "\"atom_type\":\"O_carb\",\"epsilon_over_k_K\":70.5"
   OR NOT direct_json MATCHES "\"atom_type\":\"C\",\"epsilon_over_k_K\":47.0"
   OR NOT direct_json MATCHES "\"electrostatics_method\": \"not_included-lennard-jones-grid-only\""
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
        --basin-labels "${TEST_ROOT}/legacy/basin_labels.csv"
        --ts-group 1 --from-basin 1 --to-basin 2 --bidirectional
        --hard-mask-energy 10 --output-prefix "${TEST_ROOT}/bidirectional"
    RESULT_VARIABLE bidirectional_status OUTPUT_QUIET
    ERROR_VARIABLE bidirectional_error
)
if(NOT bidirectional_status EQUAL 0)
    message(FATAL_ERROR "bidirectional TS join failed: ${bidirectional_error}")
endif()
file(READ "${TEST_ROOT}/bidirectional_path_meta.json" bidirectional_json)
if(NOT bidirectional_json MATCHES "\"search_strategy\": \"bidirectional_ts_join\""
   OR NOT bidirectional_json MATCHES "\"bidirectional_meeting_candidates\": [1-9]"
   OR NOT bidirectional_json MATCHES "\"bidirectional_successful_joins\": [1-9]"
   OR NOT bidirectional_json MATCHES "\"crossing_matches_process\": true"
   OR NOT bidirectional_json MATCHES "\"ordered_basin_ts_sequence\": true")
    message(FATAL_ERROR "bidirectional metadata/QC is incomplete: ${bidirectional_json}")
endif()

execute_process(
    COMMAND "${TUTRAST_EXE}" path
        --grid "${TEST_ROOT}/legacy/grid.cube"
        --basis "${TEST_ROOT}/legacy/basis.dat"
        --ts "${TEST_ROOT}/legacy/TS_data.out"
        --processes "${TEST_ROOT}/legacy/processes_300.dat"
        --basin-labels "${TEST_ROOT}/legacy/basin_labels.csv"
        --ts-group 1 --from-basin 1 --to-basin 2
        --hard-mask-energy 10 --framework "${FIXTURE_DIR}/framework.cif"
        --align-selection 1-4 --displace-selection 2
        --path-lambda 400 --z-upper 0.16 --probe Kr
        --output-prefix "${TEST_ROOT}/plumed"
    RESULT_VARIABLE plumed_status OUTPUT_QUIET ERROR_VARIABLE plumed_error
)
if(NOT plumed_status EQUAL 0)
    message(FATAL_ERROR "framework/PLUMED path export failed: ${plumed_error}")
endif()
foreach(required plumed_path.dat path_multimodel.pdb path_frames/frame_0001.pdb)
    if(NOT EXISTS "${TEST_ROOT}/plumed_${required}")
        message(FATAL_ERROR "missing framework/PLUMED output ${required}")
    endif()
endforeach()
file(READ "${TEST_ROOT}/plumed_plumed_path.dat" plumed_input)
if(NOT plumed_input MATCHES "PATHMSD REFERENCE=plumed_path_multimodel.pdb LAMBDA=400"
   OR NOT plumed_input MATCHES "UPPER_WALLS ARG=pathcv.zzz AT=0.16"
   OR NOT plumed_input MATCHES "ARG=pathcv.sss,pathcv.zzz,zwall.bias")
    message(FATAL_ERROR "PLUMED template is incomplete: ${plumed_input}")
endif()
file(READ "${TEST_ROOT}/plumed_path_multimodel.pdb" plumed_pdb)
if(NOT plumed_pdb MATCHES "OCCUPANCY=alignment_weight BETA=displacement_weight"
   OR NOT plumed_pdb MATCHES "HETATM    5 GKr")
    message(FATAL_ERROR "PLUMED reference weights/order are incomplete: ${plumed_pdb}")
endif()
file(READ "${TEST_ROOT}/plumed_path_meta.json" plumed_json)
if(NOT plumed_json MATCHES "\"status\":\"generated\""
   OR NOT plumed_json MATCHES "\"guest_atom_index\":5"
   OR NOT plumed_json MATCHES "\"guest_atom_label\":\"GKr\""
   OR NOT plumed_json MATCHES "\"alignment_atoms\":"
   OR NOT plumed_json MATCHES "\"displacement_atoms\":"
   OR NOT plumed_json MATCHES "\"pbc_mode\":\"PATHMSD_automatic_rebuild\""
   OR NOT plumed_json MATCHES "\"minimum_framework_center_distance_angstrom\":"
   OR NOT plumed_json MATCHES "\"framework_surface_clearance_angstrom\":\"not_computed_without_atom_radii\""
   OR NOT plumed_json MATCHES "\"occupancy_column\":\"alignment_weight\"")
    message(FATAL_ERROR "PLUMED metadata is incomplete: ${plumed_json}")
endif()

execute_process(
    COMMAND "${TUTRAST_EXE}" path
        --grid "${TEST_ROOT}/legacy/grid.cube"
        --basis "${TEST_ROOT}/legacy/basis.dat"
        --ts "${TEST_ROOT}/legacy/TS_data.out"
        --processes "${TEST_ROOT}/legacy/processes_300.dat"
        --ts-group 1 --from-basin 1 --to-basin 2 --hard-mask-energy 10
        --framework "${FIXTURE_DIR}/framework.cif" --align-selection 1-2
        --output-prefix "${TEST_ROOT}/unsafe_plumed"
    RESULT_VARIABLE unsafe_plumed_status OUTPUT_QUIET ERROR_VARIABLE unsafe_plumed_error
)
if(NOT unsafe_plumed_status EQUAL 2
   OR NOT EXISTS "${TEST_ROOT}/unsafe_plumed_path.csv"
   OR EXISTS "${TEST_ROOT}/unsafe_plumed_plumed_path.dat")
    message(FATAL_ERROR
        "unsafe PATHMSD alignment must fail while retaining generic path coordinates")
endif()

execute_process(
    COMMAND "${TUTRAST_EXE}" path
        --grid "${TEST_ROOT}/legacy/grid.cube"
        --basis "${TEST_ROOT}/legacy/basis.dat"
        --ts "${TEST_ROOT}/legacy/TS_data.out"
        --processes "${TEST_ROOT}/legacy/processes_300.dat"
        --from-basin 1 --to-basin 2 --k-paths 2
        --hard-mask-energy 10 --output-prefix "${TEST_ROOT}/multiple"
    RESULT_VARIABLE multiple_status OUTPUT_QUIET ERROR_VARIABLE multiple_error
)
if(NOT multiple_status EQUAL 0 OR NOT EXISTS "${TEST_ROOT}/multiple_path.csv")
    message(FATAL_ERROR "multi-path request failed: ${multiple_error}")
endif()
file(READ "${TEST_ROOT}/multiple_path_meta.json" multiple_json)
if(NOT multiple_json MATCHES "\"requested_k_paths\": 2"
   OR NOT multiple_json MATCHES "\"candidate_rank\": 1"
   OR NOT multiple_json MATCHES "\"returned_k_paths\":")
    message(FATAL_ERROR "multi-path metadata is incomplete: ${multiple_json}")
endif()

execute_process(
    COMMAND "${TUTRAST_EXE}" path
        --grid "${K_PATH_FIXTURE_DIR}/grid.cube"
        --basis "${K_PATH_FIXTURE_DIR}/basis.dat"
        --ts "${K_PATH_FIXTURE_DIR}/TS_data.out"
        --processes "${K_PATH_FIXTURE_DIR}/processes_300.dat"
        --ts-group 1 --from-basin 1 --to-basin 2 --neighbors 6
        --hard-mask-energy 10 --metric lexicographic --k-paths 2 --edge-cache all
        --output-prefix "${TEST_ROOT}/competing"
    RESULT_VARIABLE competing_status OUTPUT_VARIABLE competing_output
    ERROR_VARIABLE competing_error
)
if(NOT competing_status EQUAL 0
   OR NOT EXISTS "${TEST_ROOT}/competing_path_meta.json"
   OR NOT EXISTS "${TEST_ROOT}/competing_candidate_2_path_meta.json")
    message(FATAL_ERROR "competing-channel k-path extraction failed: ${competing_error}")
endif()
file(READ "${TEST_ROOT}/competing_path_meta.json" competing_first)
file(READ "${TEST_ROOT}/competing_candidate_2_path_meta.json" competing_second)
if(NOT competing_first MATCHES "\"candidate_rank\": 1"
   OR NOT competing_first MATCHES "\"returned_k_paths\": 2"
   OR NOT competing_first MATCHES "\"maximum_energy_kjmol\": 2"
   OR NOT competing_second MATCHES "\"candidate_rank\": 2"
   OR NOT competing_second MATCHES "\"maximum_energy_kjmol\": 3"
   OR NOT competing_second MATCHES "\"minimum_candidate_hausdorff_angstrom\":"
   OR NOT competing_second MATCHES "\"maximum_candidate_overlap_fraction\":")
    message(FATAL_ERROR "competing-channel paths were not ranked/deduplicated: ${competing_output}")
endif()
if(NOT competing_first MATCHES "\"edge_cache\": \{\"mode\":\"all\""
   OR NOT competing_first MATCHES "\"hits\":[1-9]")
    message(FATAL_ERROR "validated edge cache was not reused: ${competing_first}")
endif()

execute_process(
    COMMAND "${TUTRAST_EXE}" path
        --grid "${K_PATH_FIXTURE_DIR}/grid.cube"
        --basis "${K_PATH_FIXTURE_DIR}/basis.dat"
        --ts "${K_PATH_FIXTURE_DIR}/TS_data.out"
        --processes "${K_PATH_FIXTURE_DIR}/processes_300.dat"
        --ts-group 1 --from-basin 1 --to-basin 2 --neighbors 6
        --hard-mask-energy 10 --coarse-factor 2 --refine-radius 1.5
        --output-prefix "${TEST_ROOT}/coarse_refined"
    RESULT_VARIABLE coarse_status OUTPUT_QUIET ERROR_VARIABLE coarse_error
)
if(NOT coarse_status EQUAL 0)
    message(FATAL_ERROR "coarse/fine path extraction failed: ${coarse_error}")
endif()
file(READ "${TEST_ROOT}/coarse_refined_path_meta.json" coarse_json)
if(NOT coarse_json MATCHES "\"status\":\"corridor_used\""
   OR NOT coarse_json MATCHES "\"coarse_guidance_barrier_kjmol\":0"
   OR NOT coarse_json MATCHES "\"final_barrier_source\":\"original_grid\""
   OR NOT coarse_json MATCHES "\"maximum_energy_kjmol\": 2")
    message(FATAL_ERROR "coarse/fine metadata or original-grid barrier is invalid")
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
