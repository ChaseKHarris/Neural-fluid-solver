# Targeted mesh-only study

**No steady or transient CFD solution was attempted.** Mesh acceptance refers only to geometric and quality gates.

| Level | Prisms | Nodes | Stations | Min physical q | Min metric q | Min scaled J | Max skew | Wall residual (µm) | Gap probes met | Mesh gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| L0 | 108836 | 63342 | 27 | 0.049651 | 0.020971 | 0.11497 | 0.98834 | 138.86 | 84/84 | False |
| L1 | 176384 | 99000 | 33 | 0.022593 | 0.011229 | 0.13355 | 0.98097 | 104.31 | 85/85 | False |
| L2 | 398094 | 217316 | 44 | 0.037253 | 0.00854 | 0.052082 | 0.99702 | 81.663 | 83/83 | False |
| L3 | — | — | — | — | — | — | — | — | 0/0 | False |

The physical mean ratio, scaled Jacobian, and exact planar-wedge determinant are independent of the target metric. Skewness = max absolute cosine between sampled equilateral-reference Jacobian columns (0 best). Metric mean ratio uses prescribed directional target sizes. Ring prism reference columns now start on a same-row edge, consistently for every stagger variant; scaled Jacobian and Jacobian nonorthogonality are reference-orientation dependent and not directly comparable to the older diagonal-first ordering. Determinant, mean ratio and physical internal angles are invariant. No thermal convergence or wall-normal y+ qualification is claimed.

## Mesh refinement quality trends

![Mesh quality versus cell count](qualityTrends.png)

## L0

| Pin | Angular nodes | Radial rows | Normal-offset blend | Gap / inflation stagger |
|---|---:|---:|---:|---:|
| pin-r1-p1 | 128 | 4 | 0.85 | 0.25 / 0.25 |
| pin-r2-p1 | 128 | 4 | 0.85 | 0.25 / 0.25 |
| pin-r2-p2 | 128 | 4 | 0.85 | 0.25 / 0.25 |

| Pin | Transition iterations | Contour blend | Displacement blend | Min transition q | p01 transition q | Sampled metric q | Selected |
|---|---:|---:|---:|---:|---:|---:|---|
| pin-r1-p1 | 0 | 0.0 | 0.0 | 0.23565 | 0.24578 | 0.020971 | False |
| pin-r1-p1 | 24 | 0.0 | 1.0 | 0.2461 | 0.26413 | 0.020971 | False |
| pin-r1-p1 | 24 | 0.5 | 1.0 | 0.24628 | 0.26666 | 0.020971 | True |
| pin-r2-p1 | 0 | 0.0 | 0.0 | 0.23565 | 0.24578 | 0.020971 | False |
| pin-r2-p1 | 24 | 0.0 | 1.0 | 0.2461 | 0.26413 | 0.020971 | False |
| pin-r2-p1 | 24 | 0.5 | 1.0 | 0.24628 | 0.26666 | 0.020971 | True |
| pin-r2-p2 | 0 | 0.0 | 0.0 | 0.23565 | 0.24578 | 0.020971 | False |
| pin-r2-p2 | 24 | 0.0 | 1.0 | 0.2461 | 0.26413 | 0.020971 | False |
| pin-r2-p2 | 24 | 0.5 | 1.0 | 0.24628 | 0.26666 | 0.020971 | True |

| Region | Physical min angle p01 (deg) | Metric min angle p01 (deg) | Metric near-equilateral fraction |
|---|---:|---:|---:|
| all | 8.6361 | 6.0489 | 0.081223 |
| wireTip | 8.8495 | 5.1264 | 0.037152 |
| junction | 4.4437 | 3.2877 | 0.011889 |
| nearWire | 4.8142 | 3.5446 | 0.03288 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin-r1-p1 | 2 | 51.064 | 47.179 – 92.237 | 120 | 100.64 – 216.76 |
| wire-r1-p1 | 2 | 21.277 | 29.027 – 38.889 | 50 | 70.644 – 91.22 |
| pin-r2-p1 | 2 | 51.064 | 47.179 – 92.237 | 120 | 100.64 – 216.76 |
| wire-r2-p1 | 2 | 21.277 | 29.027 – 38.889 | 50 | 70.644 – 91.22 |
| pin-r2-p2 | 2 | 51.064 | 47.179 – 92.237 | 120 | 100.64 – 216.76 |
| wire-r2-p2 | 2 | 21.277 | 29.027 – 38.889 | 50 | 70.644 – 91.22 |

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
| pin-r1-p1 | 0 | 0.0 | 0.0 | 0.10212 | 0.38142 | 0.011229 | False |
| pin-r1-p1 | 24 | 0.0 | 1.0 | 0.43087 | 0.45207 | 0.011229 | True |
| pin-r1-p1 | 24 | 0.5 | 1.0 | 0.41946 | 0.44603 | 0.011229 | False |
| pin-r2-p1 | 0 | 0.0 | 0.0 | 0.10212 | 0.38142 | 0.011229 | False |
| pin-r2-p1 | 24 | 0.0 | 1.0 | 0.43087 | 0.45207 | 0.011229 | True |
| pin-r2-p1 | 24 | 0.5 | 1.0 | 0.41946 | 0.44603 | 0.011229 | False |
| pin-r2-p2 | 0 | 0.0 | 0.0 | 0.10212 | 0.38142 | 0.011229 | False |
| pin-r2-p2 | 24 | 0.0 | 1.0 | 0.43087 | 0.45207 | 0.011229 | True |
| pin-r2-p2 | 24 | 0.5 | 1.0 | 0.41946 | 0.44603 | 0.011229 | False |

| Region | Physical min angle p01 (deg) | Metric min angle p01 (deg) | Metric near-equilateral fraction |
|---|---:|---:|---:|
| all | 9.1215 | 6.0516 | 0.091178 |
| wireTip | 9.1308 | 3.7895 | 0.026406 |
| junction | 4.3305 | 1.5569 | 0.014606 |
| nearWire | 5.3335 | 2.3642 | 0.032789 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin-r1-p1 | 3 | 28.76 | 41.117 – 89.158 | 120 | 162.32 – 372.01 |
| wire-r1-p1 | 3 | 11.983 | 22.9 – 37.448 | 50 | 107.13 – 156.23 |
| pin-r2-p1 | 3 | 28.76 | 41.117 – 89.158 | 120 | 162.32 – 372.01 |
| wire-r2-p1 | 3 | 11.983 | 22.9 – 37.448 | 50 | 107.13 – 156.23 |
| pin-r2-p2 | 3 | 28.76 | 41.117 – 89.158 | 120 | 162.32 – 372.01 |
| wire-r2-p2 | 3 | 11.983 | 22.9 – 37.448 | 50 | 107.13 – 156.23 |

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
| pin-r1-p1 | 160 | 8 | 0.25 | 0.25 / 0.25 |
| pin-r2-p1 | 160 | 8 | 0.25 | 0.25 / 0.25 |
| pin-r2-p2 | 160 | 8 | 0.25 | 0.25 / 0.25 |

| Pin | Transition iterations | Contour blend | Displacement blend | Min transition q | p01 transition q | Sampled metric q | Selected |
|---|---:|---:|---:|---:|---:|---:|---|
| pin-r1-p1 | 0 | 0.0 | 0.0 | 0.16401 | 0.37626 | 0.00854 | False |
| pin-r1-p1 | 24 | 0.0 | 1.0 | 0.40737 | 0.43176 | 0.00854 | True |
| pin-r1-p1 | 24 | 0.5 | 1.0 | 0.39627 | 0.42114 | 0.00854 | False |
| pin-r2-p1 | 0 | 0.0 | 0.0 | 0.16401 | 0.37626 | 0.00854 | False |
| pin-r2-p1 | 24 | 0.0 | 1.0 | 0.40737 | 0.43176 | 0.00854 | True |
| pin-r2-p1 | 24 | 0.5 | 1.0 | 0.39627 | 0.42114 | 0.00854 | False |
| pin-r2-p2 | 0 | 0.0 | 0.0 | 0.16401 | 0.37626 | 0.00854 | False |
| pin-r2-p2 | 24 | 0.0 | 1.0 | 0.40737 | 0.43176 | 0.00854 | True |
| pin-r2-p2 | 24 | 0.5 | 1.0 | 0.39627 | 0.42114 | 0.00854 | False |

| Region | Physical min angle p01 (deg) | Metric min angle p01 (deg) | Metric near-equilateral fraction |
|---|---:|---:|---:|
| all | 8.0141 | 8.7603 | 0.087569 |
| wireTip | 7.4043 | 5.6558 | 0.021178 |
| junction | 3.1519 | 1.5322 | 0.012652 |
| nearWire | 3.9631 | 2.2829 | 0.029936 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin-r1-p1 | 4 | 18.092 | 29.837 – 60.85 | 120 | 174.43 – 403.61 |
| wire-r1-p1 | 4 | 7.5382 | 14.353 – 25.919 | 50 | 111.87 – 171.73 |
| pin-r2-p1 | 4 | 18.092 | 29.837 – 60.85 | 120 | 174.43 – 403.61 |
| wire-r2-p1 | 4 | 7.5382 | 14.353 – 25.919 | 50 | 111.87 – 171.73 |
| pin-r2-p2 | 4 | 18.092 | 29.837 – 60.85 | 120 | 174.43 – 403.61 |
| wire-r2-p2 | 4 | 7.5382 | 14.353 – 25.919 | 50 | 111.87 – 171.73 |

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

