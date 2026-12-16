# Long-outlet convergence (76.2 mm)

All rows are measured; failed/partial results remain visible. Sector rows use cyclic identification, not an unrestricted 360° solve.

| Case | Nodes | Peak rise K | Pressure Pa | Bulk rise K | Gradient L2 % | Away from corner % | Heat error % | Min rise K | Solve s | Gates |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2d_r24_z40_t8_extended | 17625 | 77.7453 | 4.22911 | 1.18345 | 9.47662 | — | 0.00489218 | -0.00113937 | 67.7173 | False  |
| 2d_r32_z40_t8_biased | 28593 | 76.337 | 4.22618 | 1.18345 | 3.79556 | — | 0.00272078 | -0.00453778 | 17.7304 | False  |
| 2d_r48_z40_t8_biased | 42769 | 76.331 | 4.22651 | 1.18345 | 3.83413 | — | 0.00264765 | -0.00608427 | 27.8288 | False  |
| 2d_r48_z64_t8_biased | 68257 | 77.8223 | 4.22859 | 1.18345 | 3.49955 | — | 0.00318329 | -0.000376352 | 81.4467 | False  |
| 2d_r48_z64_t8_corner3 | 76195 | 77.8224 | 4.22864 | 1.18345 | 1.73831 | 0.180717 | 0.0031833 | -0.000376455 | 68.1274 | False  |
| 2d_r8_z20_t8_extended | 3029 | 101.702 | 4.23935 | 1.18344 | 23.4515 | — | 0.00718285 | -0.0935745 | 3.57725 | False  |
| 3d_r8_z12_t8_long | 27584 | 126.564 | 4.22218 | 1.18296 | 36.6809 | — | 0.0701655 | -27.0914 | 74.8281 | False  |
| 3d_r8_z12_t8_sector | 5681 | 126.564 | 4.22218 | 1.18296 | 36.681 | 27.5722 | 0.0702077 | -27.0915 | 24.4351 | False  |

## Independent refinement differences (% of finer result)

| Check | Pressure | Peak | Mean | Bulk | RMS velocity | Status |
|---|---:|---:|---:|---:|---:|---|
| 2D radial 48→64 at z64 | — | — | — | — | — | PENDING |
| 2D axial 64→80 at r48 | — | — | — | — | — | PENDING |
| 2D corner 3→5 at r48/z64 | — | — | — | — | — | PENDING |
| 3D radial 24→32 at z64 | — | — | — | — | — | PENDING |
| 3D axial 40→64 at r32 | — | — | — | — | — | PENDING |
| 3D angular 8→12 at r32/z64 | — | — | — | — | — | PENDING |
| 3D angular 12→16 at r32/z64 | — | — | — | — | — | PENDING |
| 3D corner 0→3 at r32/z64/θ16 | — | — | — | — | — | PENDING |
| 3D radial 32→48 at corner3 | — | — | — | — | — | PENDING |
| Full assembly orbit versus cyclic sector (same mesh) | 4.1204e-05 | 0.00017742 | 0.00021841 | 4.9553e-12 | 8.8363e-06 | PASS |

## Cross-family diagnostic: 2d_r48_z64_t8_corner3 / 3d_r8_z12_t8_sector
Volume-weighted field differences: {'velocityL2': 0.024624006797226622, 'temperatureL2': 0.2750097935666716, 'excludedVolumeFraction': 0.00102626920560267}
Scalar differences (%): {'pressureDrop_Pa': 0.15313836699646513, 'peakWallRise_K': 38.511576537267715, 'wallMeanRise_K': 2.6659491254996732, 'bulkRise_K': 0.04113658051153024, 'rmsVelocity_m_s': 0.07223021798741827}

QUALIFIED: NO

Full wall gradient gate remains 1%; the fixed 100 µm corner exclusion is diagnostic only. A sector solve cannot assess non-axisymmetric branches. Timings are not a speedup claim.
