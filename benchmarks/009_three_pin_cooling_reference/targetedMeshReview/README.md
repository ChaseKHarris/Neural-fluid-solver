# Targeted mesh-only study

**No steady or transient CFD solution was attempted.** Mesh acceptance refers only to geometric and quality gates.

| Level | Prisms | Nodes | Stations | Min physical q | Min metric q | Min scaled J | Max skew | Wall residual (µm) | Gap probes met | Mesh gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| L0 | 85072 | 49707 | 27 | 0.050064 | 0.0091019 | 0.24648 | 0.95889 | 138.46 | 83/83 | False |
| L1 | 229440 | 128337 | 33 | 0.03524 | 0.0070657 | 0.17538 | 0.97396 | 89.91 | 84/84 | False |
| L2 | 601770 | 325974 | 66 | 0.049878 | 0.005024 | 0.021745 | 0.99957 | 58.971 | 82/82 | False |
| L3 | — | — | — | — | — | — | — | — | 0/0 | False |

The physical mean ratio, scaled Jacobian, and exact planar-wedge determinant are independent of the target metric. Skewness = max absolute cosine between sampled equilateral-reference Jacobian columns (0 best). Metric mean ratio uses prescribed directional target sizes. No thermal convergence or wall-normal y+ qualification is claimed.

## Mesh refinement quality trends

![Mesh quality versus cell count](qualityTrends.png)

## L0

| Pin | Angular nodes | Radial rows | Normal-offset blend |
|---|---:|---:|---:|
| pin-r1-p1 | 96 | 4 | 1.00 |
| pin-r2-p1 | 96 | 4 | 1.00 |
| pin-r2-p2 | 96 | 4 | 1.00 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin-r1-p1 | 2 | 51.064 | 27.469 – 51.064 | 120 | 57.325 – 120 |
| wire-r1-p1 | 2 | 21.277 | 21.253 – 21.58 | 50 | 49.94 – 51.278 |
| pin-r2-p1 | 2 | 51.064 | 27.469 – 51.064 | 120 | 57.325 – 120 |
| wire-r2-p1 | 2 | 21.277 | 21.253 – 21.58 | 50 | 49.94 – 51.278 |
| pin-r2-p2 | 2 | 51.064 | 27.469 – 51.064 | 120 | 57.325 – 120 |
| wire-r2-p2 | 2 | 21.277 | 21.253 – 21.58 | 50 | 49.94 – 51.278 |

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
| pin-r1-p1 | 160 | 6 | 1.00 |
| pin-r2-p1 | 160 | 6 | 1.00 |
| pin-r2-p2 | 160 | 6 | 1.00 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin-r1-p1 | 3 | 28.76 | 28.727 – 28.76 | 120 | 88.922 – 120 |
| wire-r1-p1 | 3 | 11.983 | 11.969 – 11.983 | 50 | 49.941 – 50 |
| pin-r2-p1 | 3 | 28.76 | 28.727 – 28.76 | 120 | 88.922 – 120 |
| wire-r2-p1 | 3 | 11.983 | 11.969 – 11.983 | 50 | 49.941 – 50 |
| pin-r2-p2 | 3 | 28.76 | 28.727 – 28.76 | 120 | 88.922 – 120 |
| wire-r2-p2 | 3 | 11.983 | 11.969 – 11.983 | 50 | 49.941 – 50 |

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

| Pin | Angular nodes | Radial rows | Normal-offset blend |
|---|---:|---:|---:|
| pin-r1-p1 | 160 | 8 | 1.00 |
| pin-r2-p1 | 160 | 8 | 1.00 |
| pin-r2-p2 | 160 | 8 | 1.00 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin-r1-p1 | 4 | 18.092 | 10.44 – 18.092 | 120 | 54.471 – 120 |
| wire-r1-p1 | 4 | 7.5382 | 7.5299 – 7.5382 | 50 | 49.941 – 50 |
| pin-r2-p1 | 4 | 18.092 | 10.44 – 18.092 | 120 | 54.471 – 120 |
| wire-r2-p1 | 4 | 7.5382 | 7.5299 – 7.5382 | 50 | 49.941 – 50 |
| pin-r2-p2 | 4 | 18.092 | 10.44 – 18.092 | 120 | 54.471 – 120 |
| wire-r2-p2 | 4 | 7.5382 | 7.5299 – 7.5382 | 50 | 49.941 – 50 |

### Actual transverse planes and smallest gaps

![Actual transverse planes and smallest gaps](L2/gapPlanes.png)

### Near-wall node placement

![Near-wall node placement](L2/inflationDetail.png)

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

