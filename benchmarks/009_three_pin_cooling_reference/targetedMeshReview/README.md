# Targeted mesh-only study

**No steady or transient CFD solution was attempted.** Mesh acceptance refers only to geometric and quality gates.

| Level | Prisms | Nodes | Stations | Min physical q | Min metric q | Min scaled J | Max skew | Wall residual (µm) | Gap probes met | Mesh gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| L0 | 108836 | 63342 | 27 | 0.049651 | 0.020971 | 0.11497 | 0.98834 | 138.86 | 84/84 | False |
| L1 | 176384 | 99000 | 33 | 0.022593 | 0.011229 | 0.09955 | 0.99257 | 104.31 | 85/85 | False |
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

| Region | Physical min angle p01 (deg) | Metric min angle p01 (deg) | Metric near-equilateral fraction |
|---|---:|---:|---:|
| all | 8.3165 | 5.5278 | 0.083373 |
| wireTip | 8.8495 | 4.5601 | 0.034161 |
| junction | 4.4437 | 3.2877 | 0.0091623 |
| nearWire | 4.8142 | 3.5138 | 0.036556 |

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

| Region | Physical min angle p01 (deg) | Metric min angle p01 (deg) | Metric near-equilateral fraction |
|---|---:|---:|---:|
| all | 9.0404 | 5.7057 | 0.091333 |
| wireTip | 8.9032 | 3.7895 | 0.028571 |
| junction | 4.3305 | 1.5569 | 0.0075117 |
| nearWire | 5.0876 | 2.2508 | 0.031454 |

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

| Region | Physical min angle p01 (deg) | Metric min angle p01 (deg) | Metric near-equilateral fraction |
|---|---:|---:|---:|
| all | 7.8986 | 8.2889 | 0.090115 |
| wireTip | 7.2945 | 5.2224 | 0.040053 |
| junction | 3.1544 | 1.5329 | 0.010955 |
| nearWire | 3.9631 | 2.2829 | 0.038595 |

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

