# Synthetic path regression matrix

The synthetic suite uses deterministic in-memory potential grids. Hard regions
are true inaccessible nodes, not large finite penalties. The cases are covered
by the `minimax_search` and `path_smoothing` CTests:

| # | Required case | Expected result |
| ---: | --- | --- |
| 1 | straight channel | four-angstrom path, 2 kJ/mol bottleneck |
| 2 | U-shaped channel | long 4 kJ/mol route beats direct 9 kJ/mol route |
| 3 | S-shaped channel | 12-angstrom three-turn path, 3 kJ/mol bottleneck |
| 4 | y+z offset double cavity | legal path changes both y and z, 4 kJ/mol bottleneck |
| 5 | two competing paths | two Hausdorff-distinct routes ranked 2 then 3 kJ/mol |
| 6 | short/high versus long/low | long 4 kJ/mol route selected over short 9 kJ/mol route |
| 7 | diagonal wall trap | 26-neighbor diagonal rejected by dense trilinear samples |
| 8 | x-periodic crossing | wrapped nearest edge reconstructs image `(-1,0,0)` |
| 9 | simultaneous two-direction crossing | self path ends at image `(1,1,0)` with length 8 |
| 10 | triclinic path | image `(1,0,0)`, full-matrix length 5, barrier 2 kJ/mol |
| 11 | periodic self-connected basin | nonzero target image and exactly reconstructed reverse |
| 12 | completely disconnected system | no path returned |
| 13 | multiple equal-energy TS points | two distinct paths, both 2 kJ/mol |
| 14 | high-curvature narrow channel | five retained right-angle turns, 7 kJ/mol bottleneck |
| 15 | smoothing corner-cut trap | all unsafe strengths fail and original path is restored |

The CLI smoke suite independently exercises case 5 through actual cube,
basis, TS and process files. It verifies candidate filenames, per-candidate
metadata, original-grid barriers, Hausdorff/overlap fields and complete export
validation. The coarse/fine variant deliberately has a zero coarse guidance
barrier but retains the known 2 kJ/mol original-grid barrier.

Run the suite with:

```sh
ctest --test-dir build -R 'minimax_search|path_smoothing|path_cli_smoke' \
  --output-on-failure
```
