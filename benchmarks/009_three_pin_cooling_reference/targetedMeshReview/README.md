# Targeted mesh-only study

**No steady or transient CFD solution was attempted.** Mesh acceptance refers only to geometric and quality gates.

| Level | Prisms | Nodes | Stations | Min physical q | Min metric q | Min scaled J | Max skew | Wall residual (µm) | Gap probes met | Mesh gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| L0 | 108836 | 63342 | 27 | 0.056487 | 0.028346 | 0.40605 | 0.91306 | 114.23 | 84/84 | False |
| L1 | 176384 | 99000 | 33 | 0.066168 | 0.016823 | 0.38046 | 0.91718 | 88.706 | 85/85 | False |
| L2 | 398094 | 217316 | 44 | 0.039216 | 0.011767 | 0.1838 | 0.97768 | 71.002 | 82/82 | False |
| L3 | — | — | — | — | — | — | — | — | 0/0 | False |

The physical mean ratio, scaled Jacobian, and exact planar-wedge determinant are independent of the target metric. Skewness = max absolute cosine between sampled equilateral-reference Jacobian columns (0 best). Metric mean ratio uses prescribed directional target sizes. Ring prism reference columns now start on a same-row edge, consistently for every stagger variant; scaled Jacobian and Jacobian nonorthogonality are reference-orientation dependent and not directly comparable to the older diagonal-first ordering. Determinant, mean ratio and physical internal angles are invariant. No thermal convergence or wall-normal y+ qualification is claimed.

## Mesh refinement quality trends

![Mesh quality versus cell count](qualityTrends.png)

## L0

| Pin | Angular nodes | Radial rows | Normal-offset blend | Gap / inflation stagger |
|---|---:|---:|---:|---:|
| pin-r1-p1 | 128 | 4 | 0.85 | 0.50 / 0.50 |
| pin-r2-p1 | 128 | 4 | 0.85 | 0.50 / 0.50 |
| pin-r2-p2 | 128 | 4 | 0.85 | 0.50 / 0.50 |

| Pin | Transition iterations | Contour blend | Displacement blend | Min transition q | p01 transition q | Sampled metric q | Selected |
|---|---:|---:|---:|---:|---:|---:|---|
| pin-r1-p1 | 0 | 0.0 | 0.0 | 0.14307 | 0.1636 | 0.028346 | False |
| pin-r1-p1 | 24 | 0.0 | 1.0 | 0.14735 | 0.17104 | 0.028346 | True |
| pin-r1-p1 | 24 | 0.5 | 1.0 | 0.14735 | 0.17104 | 0.028346 | False |
| pin-r2-p1 | 0 | 0.0 | 0.0 | 0.14307 | 0.1636 | 0.028346 | False |
| pin-r2-p1 | 24 | 0.0 | 1.0 | 0.14735 | 0.17104 | 0.028346 | True |
| pin-r2-p1 | 24 | 0.5 | 1.0 | 0.14735 | 0.17104 | 0.028346 | False |
| pin-r2-p2 | 0 | 0.0 | 0.0 | 0.14307 | 0.1636 | 0.028346 | False |
| pin-r2-p2 | 24 | 0.0 | 1.0 | 0.14735 | 0.17104 | 0.028346 | False |
| pin-r2-p2 | 24 | 0.5 | 1.0 | 0.14735 | 0.17104 | 0.028346 | True |


**pin-r1-p1: phase-aware topology trials**

| Arc blend | Transition blend | Inflation blend | Min inflation q | Min transition q | Metric q | Wall chord (µm) | Selected |
|---|---:|---:|---:|---:|---:|---:|---|
| 0 | 0 | 0.85 | 0.12944 | 0.23571 | 0.022252 | 26.038 | False |
| 0 | 0 | 0.85 | 0.12944 | 0.23571 | 0.022252 | 26.038 | False |
| 0.5 | 0 | 0.85 | 0.13698 | 0.098696 | 0.038512 | 24.665 | False |
| 1 | 0 | 0.85 | 0.30679 | 0.064487 | 0.011558 | 39.936 | False |
| 1 | 0.5 | 0.85 | 0.30679 | 0.12292 | 0.028346 | 39.936 | False |
| 1 | 1 | 0.85 | 0.30679 | 0.14601 | 0.028346 | 39.936 | True |
| 1 | 0.5 | 1 | 0.044663 | 0.1259 | 0 | 39.936 | False |
| 1 | 0.5 | 0.85 | 0.30679 | 0.12292 | 0.028346 | 39.936 | False |


**pin-r2-p1: phase-aware topology trials**

| Arc blend | Transition blend | Inflation blend | Min inflation q | Min transition q | Metric q | Wall chord (µm) | Selected |
|---|---:|---:|---:|---:|---:|---:|---|
| 0 | 0 | 0.85 | 0.12944 | 0.23571 | 0.022252 | 26.038 | False |
| 0 | 0 | 0.85 | 0.12944 | 0.23571 | 0.022252 | 26.038 | False |
| 0.5 | 0 | 0.85 | 0.13698 | 0.098696 | 0.038512 | 24.665 | False |
| 1 | 0 | 0.85 | 0.30679 | 0.064487 | 0.011558 | 39.936 | False |
| 1 | 0.5 | 0.85 | 0.30679 | 0.12292 | 0.028346 | 39.936 | False |
| 1 | 1 | 0.85 | 0.30679 | 0.14601 | 0.028346 | 39.936 | True |
| 1 | 0.5 | 1 | 0.044663 | 0.1259 | 0 | 39.936 | False |
| 1 | 0.5 | 0.85 | 0.30679 | 0.12292 | 0.028346 | 39.936 | False |


**pin-r2-p2: phase-aware topology trials**

| Arc blend | Transition blend | Inflation blend | Min inflation q | Min transition q | Metric q | Wall chord (µm) | Selected |
|---|---:|---:|---:|---:|---:|---:|---|
| 0 | 0 | 0.85 | 0.12944 | 0.23571 | 0.022252 | 26.038 | False |
| 0 | 0 | 0.85 | 0.12944 | 0.23571 | 0.022252 | 26.038 | False |
| 0.5 | 0 | 0.85 | 0.13698 | 0.098696 | 0.038512 | 24.665 | False |
| 1 | 0 | 0.85 | 0.30679 | 0.064487 | 0.011558 | 39.936 | False |
| 1 | 0.5 | 0.85 | 0.30679 | 0.12292 | 0.028346 | 39.936 | False |
| 1 | 1 | 0.85 | 0.30679 | 0.14601 | 0.028346 | 39.936 | True |
| 1 | 0.5 | 1 | 0.044663 | 0.1259 | 0 | 39.936 | False |
| 1 | 0.5 | 0.85 | 0.30679 | 0.12292 | 0.028346 | 39.936 | False |

| Region | Physical min angle p01 (deg) | Metric min angle p01 (deg) | Metric near-equilateral fraction |
|---|---:|---:|---:|
| all | 6.1246 | 2.583 | 0.070371 |
| wireTip | 8.8228 | 4.3279 | 0.042289 |
| junction | 5.5199 | 2.1484 | 0.0011312 |
| nearWire | 5.8254 | 2.2433 | 0.021714 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin-r1-p1 | 2 | 51.064 | 47.22 – 92.237 | 120 | 99.849 – 216.76 |
| wire-r1-p1 | 2 | 21.277 | 29.045 – 38.898 | 50 | 70.639 – 91.215 |
| pin-r2-p1 | 2 | 51.064 | 47.22 – 92.237 | 120 | 99.849 – 216.76 |
| wire-r2-p1 | 2 | 21.277 | 29.045 – 38.898 | 50 | 70.639 – 91.215 |
| pin-r2-p2 | 2 | 51.064 | 47.22 – 92.237 | 120 | 99.849 – 216.76 |
| wire-r2-p2 | 2 | 21.277 | 29.045 – 38.898 | 50 | 70.639 – 91.215 |

### Actual transverse planes and smallest gaps

![Actual transverse planes and smallest gaps](L0/gapPlanes.png)

### Near-wall node placement

![Near-wall node placement](L0/inflationDetail.png)

### Wire-relative physical and metric triangle angles

![Wire-relative physical and metric triangle angles](L0/wireTriangleAngles.png)

### Matched-count row offset comparison

![Matched-count row offset comparison](L0/staggerComparison.png)

### Matched-count transition strip optimization

![Matched-count transition strip optimization](L0/transitionComparison.png)

### Phase-aware topology trials

![Phase-aware topology trials](L0/phaseRingComparison.png)

### Actual local helical node trajectories

![Actual local helical node trajectories](L0/localSwirl.png)

### Physical and metric quality, Jacobian, skew and aspect

![Physical and metric quality, Jacobian, skew and aspect](L0/metricPlanes.png)

### 3D quality hotspots

![3D quality hotspots](L0/hotspots3D.png)

### Axial quality distributions

![Axial quality distributions](L0/axialQuality.png)

### Actual gap interval measurements

![Actual gap interval measurements](L0/gapCounts.png)

## L1

| Pin | Angular nodes | Radial rows | Normal-offset blend | Gap / inflation stagger |
|---|---:|---:|---:|---:|
| pin-r1-p1 | 120 | 6 | 0.50 | 0.50 / 0.50 |
| pin-r2-p1 | 120 | 6 | 0.50 | 0.50 / 0.50 |
| pin-r2-p2 | 120 | 6 | 0.50 | 0.50 / 0.50 |

| Pin | Transition iterations | Contour blend | Displacement blend | Min transition q | p01 transition q | Sampled metric q | Selected |
|---|---:|---:|---:|---:|---:|---:|---|
| pin-r1-p1 | 0 | 0.0 | 0.0 | 0.24499 | 0.27562 | 0.016823 | False |
| pin-r1-p1 | 24 | 0.0 | 1.0 | 0.24088 | 0.27701 | 0.016823 | False |
| pin-r1-p1 | 24 | 0.0 | 0.5 | 0.24613 | 0.27745 | 0.016823 | False |
| pin-r1-p1 | 24 | 0.5 | 1.0 | 0.24088 | 0.27701 | 0.016823 | False |
| pin-r1-p1 | 24 | 0.5 | 0.5 | 0.24613 | 0.27745 | 0.016823 | True |
| pin-r2-p1 | 0 | 0.0 | 0.0 | 0.24499 | 0.27562 | 0.016823 | False |
| pin-r2-p1 | 24 | 0.0 | 1.0 | 0.24088 | 0.27701 | 0.016823 | False |
| pin-r2-p1 | 24 | 0.0 | 0.5 | 0.24613 | 0.27745 | 0.016823 | False |
| pin-r2-p1 | 24 | 0.5 | 1.0 | 0.24088 | 0.27701 | 0.016823 | False |
| pin-r2-p1 | 24 | 0.5 | 0.5 | 0.24613 | 0.27745 | 0.016823 | True |
| pin-r2-p2 | 0 | 0.0 | 0.0 | 0.24499 | 0.27562 | 0.016823 | False |
| pin-r2-p2 | 24 | 0.0 | 1.0 | 0.24088 | 0.27701 | 0.016823 | False |
| pin-r2-p2 | 24 | 0.0 | 0.5 | 0.24613 | 0.27745 | 0.016823 | True |
| pin-r2-p2 | 24 | 0.5 | 1.0 | 0.24088 | 0.27701 | 0.016823 | False |
| pin-r2-p2 | 24 | 0.5 | 0.5 | 0.24613 | 0.27745 | 0.016823 | False |


**pin-r1-p1: phase-aware topology trials**

| Arc blend | Transition blend | Inflation blend | Min inflation q | Min transition q | Metric q | Wall chord (µm) | Selected |
|---|---:|---:|---:|---:|---:|---:|---|
| 0 | 0 | 0.5 | 0.019997 | 0.10212 | 0.011452 | 53.24 | False |
| 0 | 0 | 0.5 | 0.019997 | 0.27297 | 0.011452 | 53.24 | False |
| 0.5 | 0 | 0.5 | 0.071982 | 0.12407 | 0.021754 | 36.996 | False |
| 1 | 0 | 0.5 | — | — | — | — | False |
| 1 | 0.5 | 0.5 | 0.15476 | 0.17401 | 0.017394 | 45.986 | False |
| 1 | 1 | 0.5 | 0.15476 | 0.24499 | 0.017394 | 45.986 | True |
| 1 | 0.5 | 1 | — | — | — | — | False |
| 1 | 0.5 | 0.85 | — | — | — | — | False |


**pin-r2-p1: phase-aware topology trials**

| Arc blend | Transition blend | Inflation blend | Min inflation q | Min transition q | Metric q | Wall chord (µm) | Selected |
|---|---:|---:|---:|---:|---:|---:|---|
| 0 | 0 | 0.5 | 0.019997 | 0.10212 | 0.011452 | 53.24 | False |
| 0 | 0 | 0.5 | 0.019997 | 0.27297 | 0.011452 | 53.24 | False |
| 0.5 | 0 | 0.5 | 0.071982 | 0.12407 | 0.021754 | 36.996 | False |
| 1 | 0 | 0.5 | — | — | — | — | False |
| 1 | 0.5 | 0.5 | 0.15476 | 0.17401 | 0.017394 | 45.986 | False |
| 1 | 1 | 0.5 | 0.15476 | 0.24499 | 0.017394 | 45.986 | True |
| 1 | 0.5 | 1 | — | — | — | — | False |
| 1 | 0.5 | 0.85 | — | — | — | — | False |


**pin-r2-p2: phase-aware topology trials**

| Arc blend | Transition blend | Inflation blend | Min inflation q | Min transition q | Metric q | Wall chord (µm) | Selected |
|---|---:|---:|---:|---:|---:|---:|---|
| 0 | 0 | 0.5 | 0.019997 | 0.10212 | 0.011452 | 53.24 | False |
| 0 | 0 | 0.5 | 0.019997 | 0.27297 | 0.011452 | 53.24 | False |
| 0.5 | 0 | 0.5 | 0.071982 | 0.12407 | 0.021754 | 36.996 | False |
| 1 | 0 | 0.5 | — | — | — | — | False |
| 1 | 0.5 | 0.5 | 0.15476 | 0.17401 | 0.017394 | 45.986 | False |
| 1 | 1 | 0.5 | 0.15476 | 0.24499 | 0.017394 | 45.986 | True |
| 1 | 0.5 | 1 | — | — | — | — | False |
| 1 | 0.5 | 0.85 | — | — | — | — | False |

| Region | Physical min angle p01 (deg) | Metric min angle p01 (deg) | Metric near-equilateral fraction |
|---|---:|---:|---:|
| all | 10.132 | 5.9187 | 0.072673 |
| wireTip | 14.593 | 10.677 | 0.056 |
| junction | 9.4762 | 2.6473 | 0 |
| nearWire | 10.023 | 3.9428 | 0.026553 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin-r1-p1 | 3 | 28.76 | 44.95 – 89.158 | 120 | 164.54 – 372.01 |
| wire-r1-p1 | 3 | 11.983 | 22.556 – 37.66 | 50 | 107.05 – 157.45 |
| pin-r2-p1 | 3 | 28.76 | 44.95 – 89.158 | 120 | 164.54 – 372.01 |
| wire-r2-p1 | 3 | 11.983 | 22.556 – 37.66 | 50 | 107.05 – 157.45 |
| pin-r2-p2 | 3 | 28.76 | 44.95 – 89.158 | 120 | 164.54 – 372.01 |
| wire-r2-p2 | 3 | 11.983 | 22.556 – 37.66 | 50 | 107.05 – 157.45 |

### Actual transverse planes and smallest gaps

![Actual transverse planes and smallest gaps](L1/gapPlanes.png)

### Near-wall node placement

![Near-wall node placement](L1/inflationDetail.png)

### Wire-relative physical and metric triangle angles

![Wire-relative physical and metric triangle angles](L1/wireTriangleAngles.png)

### Matched-count row offset comparison

![Matched-count row offset comparison](L1/staggerComparison.png)

### Matched-count transition strip optimization

![Matched-count transition strip optimization](L1/transitionComparison.png)

### Phase-aware topology trials

![Phase-aware topology trials](L1/phaseRingComparison.png)

### Actual local helical node trajectories

![Actual local helical node trajectories](L1/localSwirl.png)

### Physical and metric quality, Jacobian, skew and aspect

![Physical and metric quality, Jacobian, skew and aspect](L1/metricPlanes.png)

### 3D quality hotspots

![3D quality hotspots](L1/hotspots3D.png)

### Axial quality distributions

![Axial quality distributions](L1/axialQuality.png)

### Actual gap interval measurements

![Actual gap interval measurements](L1/gapCounts.png)

## L2

| Pin | Angular nodes | Radial rows | Normal-offset blend | Gap / inflation stagger |
|---|---:|---:|---:|---:|
| pin-r1-p1 | 160 | 8 | 0.25 | 0.50 / 0.50 |
| pin-r2-p1 | 160 | 8 | 0.25 | 0.50 / 0.50 |
| pin-r2-p2 | 160 | 8 | 0.25 | 0.50 / 0.50 |

| Pin | Transition iterations | Contour blend | Displacement blend | Min transition q | p01 transition q | Sampled metric q | Selected |
|---|---:|---:|---:|---:|---:|---:|---|
| pin-r1-p1 | 0 | 0.0 | 0.0 | 0.23107 | 0.26333 | 0.011767 | False |
| pin-r1-p1 | 24 | 0.0 | 1.0 | 0.22998 | 0.26517 | 0.011767 | False |
| pin-r1-p1 | 24 | 0.0 | 0.5 | 0.23118 | 0.26398 | 0.011767 | True |
| pin-r1-p1 | 24 | 0.5 | 1.0 | 0.22998 | 0.26517 | 0.011767 | False |
| pin-r1-p1 | 24 | 0.5 | 0.5 | 0.23118 | 0.26398 | 0.011767 | False |
| pin-r2-p1 | 0 | 0.0 | 0.0 | 0.23107 | 0.26333 | 0.011767 | False |
| pin-r2-p1 | 24 | 0.0 | 1.0 | 0.22998 | 0.26517 | 0.011767 | False |
| pin-r2-p1 | 24 | 0.0 | 0.5 | 0.23118 | 0.26398 | 0.011767 | False |
| pin-r2-p1 | 24 | 0.5 | 1.0 | 0.22998 | 0.26517 | 0.011767 | False |
| pin-r2-p1 | 24 | 0.5 | 0.5 | 0.23118 | 0.26398 | 0.011767 | True |
| pin-r2-p2 | 0 | 0.0 | 0.0 | 0.23107 | 0.26333 | 0.011767 | False |
| pin-r2-p2 | 24 | 0.0 | 1.0 | 0.22998 | 0.26517 | 0.011767 | False |
| pin-r2-p2 | 24 | 0.0 | 0.5 | 0.23118 | 0.26398 | 0.011767 | False |
| pin-r2-p2 | 24 | 0.5 | 1.0 | 0.22998 | 0.26517 | 0.011767 | False |
| pin-r2-p2 | 24 | 0.5 | 0.5 | 0.23118 | 0.26398 | 0.011767 | True |


**pin-r1-p1: phase-aware topology trials**

| Arc blend | Transition blend | Inflation blend | Min inflation q | Min transition q | Metric q | Wall chord (µm) | Selected |
|---|---:|---:|---:|---:|---:|---:|---|
| 0 | 0 | 0.25 | 0.052939 | 0.16734 | 0.010356 | 41.658 | False |
| 0 | 0 | 0.25 | 0.052939 | 0.22687 | 0.010356 | 41.658 | False |
| 0.5 | 0 | 0.25 | 0.06777 | 0.024639 | 0 | 26.853 | False |
| 1 | 0 | 0.25 | — | — | — | — | False |
| 1 | 0.5 | 0.25 | 0.13545 | 0.16928 | 0.013355 | 34.387 | False |
| 1 | 1 | 0.25 | 0.13545 | 0.23193 | 0.013355 | 34.387 | True |
| 1 | 0.5 | 1 | — | — | — | — | False |
| 1 | 0.5 | 0.85 | — | — | — | — | False |


**pin-r2-p1: phase-aware topology trials**

| Arc blend | Transition blend | Inflation blend | Min inflation q | Min transition q | Metric q | Wall chord (µm) | Selected |
|---|---:|---:|---:|---:|---:|---:|---|
| 0 | 0 | 0.25 | 0.052939 | 0.16734 | 0.010356 | 41.658 | False |
| 0 | 0 | 0.25 | 0.052939 | 0.22687 | 0.010356 | 41.658 | False |
| 0.5 | 0 | 0.25 | 0.06777 | 0.024639 | 0 | 26.853 | False |
| 1 | 0 | 0.25 | — | — | — | — | False |
| 1 | 0.5 | 0.25 | 0.13545 | 0.16928 | 0.013355 | 34.387 | False |
| 1 | 1 | 0.25 | 0.13545 | 0.23193 | 0.013355 | 34.387 | True |
| 1 | 0.5 | 1 | — | — | — | — | False |
| 1 | 0.5 | 0.85 | — | — | — | — | False |


**pin-r2-p2: phase-aware topology trials**

| Arc blend | Transition blend | Inflation blend | Min inflation q | Min transition q | Metric q | Wall chord (µm) | Selected |
|---|---:|---:|---:|---:|---:|---:|---|
| 0 | 0 | 0.25 | 0.052939 | 0.16734 | 0.010356 | 41.658 | False |
| 0 | 0 | 0.25 | 0.052939 | 0.22687 | 0.010356 | 41.658 | False |
| 0.5 | 0 | 0.25 | 0.06777 | 0.024639 | 0 | 26.853 | False |
| 1 | 0 | 0.25 | — | — | — | — | False |
| 1 | 0.5 | 0.25 | 0.13545 | 0.16928 | 0.013355 | 34.387 | False |
| 1 | 1 | 0.25 | 0.13545 | 0.23193 | 0.013355 | 34.387 | True |
| 1 | 0.5 | 1 | — | — | — | — | False |
| 1 | 0.5 | 0.85 | — | — | — | — | False |

| Region | Physical min angle p01 (deg) | Metric min angle p01 (deg) | Metric near-equilateral fraction |
|---|---:|---:|---:|
| all | 9.7311 | 5.3184 | 0.069654 |
| wireTip | 12.859 | 12.423 | 0.070582 |
| junction | 8.8625 | 3.2216 | 0 |
| nearWire | 9.5145 | 4.047 | 0.030893 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin-r1-p1 | 4 | 18.092 | 37.1 – 60.85 | 120 | 174.96 – 403.61 |
| wire-r1-p1 | 4 | 7.5382 | 14.113 – 26.11 | 50 | 111.87 – 171.49 |
| pin-r2-p1 | 4 | 18.092 | 37.1 – 60.85 | 120 | 174.96 – 403.61 |
| wire-r2-p1 | 4 | 7.5382 | 14.113 – 26.11 | 50 | 111.87 – 171.49 |
| pin-r2-p2 | 4 | 18.092 | 37.1 – 60.85 | 120 | 174.96 – 403.61 |
| wire-r2-p2 | 4 | 7.5382 | 14.113 – 26.11 | 50 | 111.87 – 171.49 |

### Actual transverse planes and smallest gaps

![Actual transverse planes and smallest gaps](L2/gapPlanes.png)

### Near-wall node placement

![Near-wall node placement](L2/inflationDetail.png)

### Wire-relative physical and metric triangle angles

![Wire-relative physical and metric triangle angles](L2/wireTriangleAngles.png)

### Matched-count row offset comparison

![Matched-count row offset comparison](L2/staggerComparison.png)

### Matched-count transition strip optimization

![Matched-count transition strip optimization](L2/transitionComparison.png)

### Phase-aware topology trials

![Phase-aware topology trials](L2/phaseRingComparison.png)

### Actual local helical node trajectories

![Actual local helical node trajectories](L2/localSwirl.png)

### Physical and metric quality, Jacobian, skew and aspect

![Physical and metric quality, Jacobian, skew and aspect](L2/metricPlanes.png)

### 3D quality hotspots

![3D quality hotspots](L2/hotspots3D.png)

### Axial quality distributions

![Axial quality distributions](L2/axialQuality.png)

### Actual gap interval measurements

![Actual gap interval measurements](L2/gapCounts.png)

## L3

Generation/plot error: No positive swept candidate within budget: []

