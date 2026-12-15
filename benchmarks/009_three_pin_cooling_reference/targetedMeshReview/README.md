# Targeted mesh-only study

**No steady or transient CFD solution was attempted.** Mesh acceptance refers only to geometric and quality gates.

| Level | Prisms | Nodes | Stations | Min physical q | Min metric q | Min scaled J | Max skew | Wall residual (µm) | Gap probes met | Mesh gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| L0 | 55640 | 33129 | 27 | 0.10287 | 0.0093672 | 0.10628 | 0.99082 | 102.28 | 84/84 | False |
| L1 | 117312 | 66561 | 33 | 0.046495 | 0.0024593 | 0.043899 | 0.99841 | 81.269 | 84/84 | False |
| L2 | — | — | — | — | — | — | — | — | 0/0 | False |
| L3 | — | — | — | — | — | — | — | — | 0/0 | False |

The physical mean ratio, scaled Jacobian, and exact planar-wedge determinant are independent of the target metric. Skewness = max absolute cosine between sampled equilateral-reference Jacobian columns (0 best). Metric mean ratio uses prescribed directional target sizes. No thermal convergence or wall-normal y+ qualification is claimed.

## Mesh refinement quality trends

![Mesh quality versus cell count](qualityTrends.png)

## L0

| Pin | Angular nodes | Radial rows | Normal-offset blend |
|---|---:|---:|---:|
| pin-r1-p1 | 64 | 4 | 0.50 |
| pin-r2-p1 | 64 | 4 | 0.50 |
| pin-r2-p2 | 64 | 4 | 0.50 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin-r1-p1 | 2 | 51.064 | 128.81 – 188.31 | 120 | 259 – 442.52 |
| wire-r1-p1 | 2 | 21.277 | 37.634 – 172.01 | 50 | 103.28 – 440.41 |
| pin-r2-p1 | 2 | 51.064 | 128.81 – 188.31 | 120 | 259 – 442.52 |
| wire-r2-p1 | 2 | 21.277 | 37.634 – 172.01 | 50 | 103.28 – 440.41 |
| pin-r2-p2 | 2 | 51.064 | 128.81 – 188.31 | 120 | 259 – 442.52 |
| wire-r2-p2 | 2 | 21.277 | 37.634 – 172.01 | 50 | 103.28 – 440.41 |

### Actual transverse planes and smallest gaps

![Actual transverse planes and smallest gaps](L0/gapPlanes.png)

### Near-wall node placement

![Near-wall node placement](L0/inflationDetail.png)

### Physical and metric quality, Jacobian, skew and aspect

![Physical and metric quality, Jacobian, skew and aspect](L0/metricPlanes.png)

### 3D quality hotspots

![3D quality hotspots](L0/hotspots3D.png)

### Axial quality distributions

![Axial quality distributions](L0/axialQuality.png)

### Actual gap interval measurements

![Actual gap interval measurements](L0/gapCounts.png)

## L1

| Pin | Angular nodes | Radial rows | Normal-offset blend |
|---|---:|---:|---:|
| pin-r1-p1 | 80 | 6 | 0.50 |
| pin-r2-p1 | 80 | 6 | 0.50 |
| pin-r2-p2 | 80 | 6 | 0.50 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin-r1-p1 | 3 | 28.76 | 55.233 – 89.158 | 120 | 218.64 – 372.01 |
| wire-r1-p1 | 3 | 11.983 | 18.097 – 79.92 | 50 | 81.031 – 350.58 |
| pin-r2-p1 | 3 | 28.76 | 55.233 – 89.158 | 120 | 218.64 – 372.01 |
| wire-r2-p1 | 3 | 11.983 | 18.097 – 79.92 | 50 | 81.031 – 350.58 |
| pin-r2-p2 | 3 | 28.76 | 55.233 – 89.158 | 120 | 218.64 – 372.01 |
| wire-r2-p2 | 3 | 11.983 | 18.097 – 79.92 | 50 | 81.031 – 350.58 |

### Actual transverse planes and smallest gaps

![Actual transverse planes and smallest gaps](L1/gapPlanes.png)

### Near-wall node placement

![Near-wall node placement](L1/inflationDetail.png)

### Physical and metric quality, Jacobian, skew and aspect

![Physical and metric quality, Jacobian, skew and aspect](L1/metricPlanes.png)

### 3D quality hotspots

![3D quality hotspots](L1/hotspots3D.png)

### Axial quality distributions

![Axial quality distributions](L1/axialQuality.png)

### Actual gap interval measurements

![Actual gap interval measurements](L1/gapCounts.png)

## L2

Generation/plot error: No positive swept candidate within budget: [{'intervals': 43, 'positive': False}, {'intervals': 65, 'positive': False}, {'intervals': 86, 'positive': False}]

## L3

Generation/plot error: No positive swept candidate within budget: [{'intervals': 57, 'positive': False}]

