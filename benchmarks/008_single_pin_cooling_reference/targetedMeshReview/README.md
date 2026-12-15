# Targeted mesh-only study

**No steady or transient CFD solution was attempted.** Mesh acceptance refers only to geometric and quality gates.

| Level | Prisms | Nodes | Stations | Min physical q | Min metric q | Min scaled J | Max skew | Wall residual (µm) | Gap probes met | Mesh gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| L0 | 16640 | 10800 | 27 | 0.07696 | 0.0082735 | 0.15651 | 0.98298 | 52.227 | 14/14 | False |
| L1 | 30720 | 18480 | 33 | 0.070419 | 0.0042955 | 0.12044 | 0.98996 | 53.28 | 14/14 | False |
| L2 | 93568 | 53856 | 44 | 0.045996 | 0.0029193 | 0.068917 | 0.99674 | 14.631 | 14/14 | False |
| L3 | 182400 | 102080 | 58 | 0.06546 | 0.0031525 | 0.10162 | 0.99291 | 16.943 | 14/14 | False |

The physical mean ratio, scaled Jacobian, and exact planar-wedge determinant are independent of the target metric. Skewness = max absolute cosine between sampled equilateral-reference Jacobian columns (0 best). Metric mean ratio uses prescribed directional target sizes. No thermal convergence or wall-normal y+ qualification is claimed.

## Mesh refinement quality trends

![Mesh quality versus cell count](qualityTrends.png)

## L0

| Pin | Angular nodes | Radial rows | Normal-offset blend |
|---|---:|---:|---:|
| pin | 80 | 4 | 0.75 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 2 | 51.064 | 88.871 – 135.02 | 120 | 241.84 – 317.29 |
| wire | 2 | 21.277 | 35.716 – 50.541 | 50 | 85.03 – 129.99 |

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
| pin | 80 | 6 | 0.50 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 3 | 28.76 | 82.303 – 123.33 | 120 | 255.32 – 514.58 |
| wire | 3 | 11.983 | 28.248 – 44.947 | 50 | 125.24 – 187.54 |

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
| pin | 136 | 8 | 0.75 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 4 | 18.092 | 46.119 – 47.712 | 120 | 202.74 – 316.47 |
| wire | 4 | 7.5382 | 12.556 – 19.001 | 50 | 87.971 – 132.62 |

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
| pin | 160 | 10 | 0.50 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 5 | 12.055 | 28.008 – 51.408 | 120 | 229.35 – 511.74 |
| wire | 5 | 5.0229 | 11.563 – 21.512 | 50 | 125.07 – 214.13 |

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

