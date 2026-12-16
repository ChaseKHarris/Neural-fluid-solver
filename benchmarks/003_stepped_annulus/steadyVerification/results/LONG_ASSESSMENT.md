# Long-outlet convergence (76.2 mm)

All rows are measured; failed/partial results remain visible. Sector rows use cyclic identification, not an unrestricted 360° solve.

| Case | Nodes | Peak rise K | Pressure Pa | Bulk rise K | Gradient L2 % | Away from corner % | Heat error % | Min rise K | Solve s | Gates |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2d_r24_z40_t8_extended | 17625 | 77.7453 | 4.22911 | 1.18345 | 9.47662 | — | 0.00489218 | -0.00113937 | 67.7173 | False  |
| 2d_r32_z40_t8_biased | 28593 | 76.337 | 4.22618 | 1.18345 | 3.79556 | — | 0.00272078 | -0.00453778 | 17.7304 | False  |
| 2d_r48_z40_t8_biased | 42769 | 76.331 | 4.22651 | 1.18345 | 3.83413 | — | 0.00264765 | -0.00608427 | 27.8288 | False  |
| 2d_r48_z64_t8_biased | 68257 | 77.8223 | 4.22859 | 1.18345 | 3.49955 | — | 0.00318329 | -0.000376352 | 81.4467 | False  |
| 2d_r48_z64_t8_corner3 | 76195 | 77.8224 | 4.22864 | 1.18345 | 1.73831 | 0.180717 | 0.0031833 | -0.000376455 | 68.1274 | False  |
| 2d_r48_z64_t8_corner5 | 81727 | 77.8224 | 4.22865 | 1.18345 | 1.10393 | 0.180717 | 0.0031833 | -0.000376455 | 54.6457 | False  |
| 2d_r48_z64_t8_corner6 | 84565 | 77.8224 | 4.22865 | 1.18345 | 0.883002 | 0.180717 | 0.00318329 | -0.000376455 | 59.1857 | True  |
| 2d_r48_z80_t8_2d-r48-z80 | 85249 | 77.8744 | 4.22869 | 1.18345 | 3.30249 | 0.160839 | 0.00253114 | -6.46603e-05 | 57.4297 | False  |
| 2d_r64_z64_t8_2d-r64-z64 | 90881 | 77.8217 | 4.22864 | 1.18345 | 3.54051 | 0.180088 | 0.0031682 | -0.000477625 | 82.6589 | False  |
| 2d_r8_z20_t8_extended | 3029 | 101.702 | 4.23935 | 1.18344 | 23.4515 | — | 0.00718285 | -0.0935745 | 3.57725 | False  |
| 3d_r16_z24_t8_biased_sector | 21917 | 75.0391 | 4.24269 | 1.18296 | 4.33233 | 0.333803 | 0.147776 | -0.0452171 | 143.462 | False  |
| 3d_r24_z40_t16_reused_sector | 54085 | 76.402 | 4.22581 | 1.18342 | 3.78292 | 0.239576 | 0.00275201 | -0.0183319 | 109.2 | False  |
| 3d_r4_z6_t8_fullcheck | 7472 | 96.5814 | 4.89457 | 1.18282 | 162.11 | 147.973 | 0.0524187 | -329.273 | 58.9987 | False  |
| 3d_r4_z6_t8_unrestricted | 7472 | 96.5814 | 4.89457 | 1.18282 | 162.11 | 147.973 | 0.0524187 | -329.273 | 10.2024 | False  |
| 3d_r8_z12_t8_long | 27584 | 126.564 | 4.22218 | 1.18296 | 36.6809 | — | 0.0701655 | -27.0914 | 74.8281 | False  |
| 3d_r8_z12_t8_sector | 5681 | 126.564 | 4.22218 | 1.18296 | 36.681 | 27.5722 | 0.0702077 | -27.0915 | 24.4351 | False  |

## Independent refinement differences (% of finer result)

| Check | Pressure | Peak | Mean | Bulk | RMS velocity | Status |
|---|---:|---:|---:|---:|---:|---|
| 2D radial 48→64 at z64 | 0.0012443 | 0.00075646 | 0.0029867 | 2.2053e-07 | 6.8031e-05 | PASS |
| 2D axial 64→80 at r48 | 0.0023643 | 0.066965 | 0.22896 | 4.1455e-07 | 0.00012725 | PASS |
| 2D corner 3→5 at r48/z64 | 1.7024e-05 | 2.5081e-06 | 3.009e-06 | 6.6918e-10 | 1.979e-06 | PASS |
| 2D corner 5→6 at r48/z64 | 7.3862e-07 | 5.422e-08 | 1.1348e-07 | 4.4909e-09 | 7.3839e-08 | PASS |
| 2D axial 64→80 at corner6 | — | — | — | — | — | PENDING |
| 3D radial 24→32 at z64 | — | — | — | — | — | PENDING |
| 3D axial 40→64 at r32 | — | — | — | — | — | PENDING |
| 3D angular 8→12 at r32/z64 | — | — | — | — | — | PENDING |
| 3D angular 12→16 at r32/z64 | — | — | — | — | — | PENDING |
| 3D corner 0→3 at r32/z64/θ16 | — | — | — | — | — | PENDING |
| 3D radial 32→48 at corner3 | — | — | — | — | — | PENDING |
| 3D corner 3→6 at r32/z64/θ16 | — | — | — | — | — | PENDING |
| 3D radial 32→48 at corner6 | — | — | — | — | — | PENDING |
| Full assembly orbit versus cyclic sector (same mesh) | 4.1204e-05 | 0.00017742 | 0.00021841 | 4.9553e-12 | 8.8363e-06 | PASS |
| Unrestricted LU versus full-volume orbit (same mesh) | 0 | 1.9993e-10 | 1.8983e-13 | 3.0036e-13 | 0 | PASS |

## Cross-family diagnostic: 2d_r48_z64_t8_corner6 / 3d_r24_z40_t16_reused_sector
Volume-weighted field differences: {'velocityL2': 0.004621651482165716, 'temperatureL2': 0.07497803944575959, 'excludedVolumeFraction': 4.4200365030944155e-05}
Scalar differences (%): {'pressureDrop_Pa': 0.06721361079378305, 'peakWallRise_K': 1.8591701776961154, 'wallMeanRise_K': 1.0086162349356553, 'bulkRise_K': 0.002631955976156694, 'rmsVelocity_m_s': 0.0018613337468556016}

QUALIFIED: NO

Full wall gradient gate remains 1%; the fixed 100 µm corner exclusion is diagnostic only. A sector solve cannot assess non-axisymmetric branches. Timings are not a speedup claim.
