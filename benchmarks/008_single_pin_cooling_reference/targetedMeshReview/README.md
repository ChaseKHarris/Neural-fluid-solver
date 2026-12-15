# Targeted mesh-only study

**No steady or transient CFD solution was attempted.** Mesh acceptance refers only to geometric and quality gates.

| Level | Prisms | Nodes | Stations | Min physical q | Min metric q | Min scaled J | Max skew | Wall residual (µm) | Gap probes met | Mesh gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| L0 | 13312 | 8640 | 27 | 0.066245 | 0.076455 | 0.25323 | 0.95341 | 43.902 | 14/14 | False |
| L1 | 30720 | 18480 | 33 | 0.051926 | 0.070553 | 0.22408 | 0.96584 | 53.28 | 14/14 | False |
| L2 | 71552 | 41184 | 44 | 0.069855 | 0.056573 | 0.28648 | 0.9422 | 23.613 | 14/14 | False |
| L3 | 145920 | 81664 | 58 | 0.067218 | 0.065552 | 0.26696 | 0.95148 | 34.117 | 14/14 | False |

The physical mean ratio, scaled Jacobian, and exact planar-wedge determinant are independent of the target metric. Skewness = max absolute cosine between sampled equilateral-reference Jacobian columns (0 best). Metric mean ratio uses prescribed directional target sizes. No thermal convergence or wall-normal y+ qualification is claimed.

## Mesh refinement quality trends

![Mesh quality versus cell count](qualityTrends.png)

## L0

| Pin | Angular nodes | Radial rows | Normal-offset blend |
|---|---:|---:|---:|
| pin | 64 | 4 | 1.00 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 2 | 51.064 | 51.064 – 51.064 | 120 | 120 – 120 |
| wire | 2 | 21.277 | 21.277 – 21.277 | 50 | 50 – 50 |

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
| pin | 80 | 6 | 1.00 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 3 | 28.76 | 28.76 – 28.76 | 120 | 119.86 – 120 |
| wire | 3 | 11.983 | 11.983 – 11.983 | 50 | 50 – 50 |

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
| pin | 104 | 8 | 0.75 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 4 | 18.092 | 42.664 – 47.712 | 120 | 159.65 – 316.47 |
| wire | 4 | 7.5382 | 12.782 – 19.078 | 50 | 88.074 – 126.54 |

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

| Pin | Angular nodes | Radial rows | Normal-offset blend |
|---|---:|---:|---:|
| pin | 128 | 10 | 0.75 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 5 | 12.055 | 31.606 – 31.732 | 120 | 158.04 – 315.87 |
| wire | 5 | 5.0229 | 8.2369 – 12.879 | 50 | 87.621 – 128.2 |

### Actual transverse planes and smallest gaps

![Actual transverse planes and smallest gaps](L3/gapPlanes.png)

### Near-wall node placement

![Near-wall node placement](L3/inflationDetail.png)

### Physical and metric quality, Jacobian, skew and aspect

![Physical and metric quality, Jacobian, skew and aspect](L3/metricPlanes.png)

### 3D quality hotspots

![3D quality hotspots](L3/hotspots3D.png)

### Axial quality distributions

![Axial quality distributions](L3/axialQuality.png)

### Actual gap interval measurements

![Actual gap interval measurements](L3/gapCounts.png)

