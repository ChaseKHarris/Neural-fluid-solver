# Targeted mesh-only study

**No steady or transient CFD solution was attempted.** Mesh acceptance refers only to geometric and quality gates.

| Level | Prisms | Nodes | Stations | Min physical q | Min metric q | Min scaled J | Max skew | Wall residual (µm) | Gap probes met | Mesh gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| L0 | 26624 | 17280 | 27 | 0.048283 | 0.09537 | 0.20557 | 0.97 | 25.264 | 14/14 | True |
| L1 | 61440 | 36960 | 33 | 0.038278 | 0.12507 | 0.19 | 0.97559 | 22.91 | 14/14 | True |
| L2 | 110080 | 63360 | 44 | 0.053048 | 0.096751 | 0.25212 | 0.955 | 14.279 | 14/14 | True |
| L3 | 182400 | 102080 | 58 | 0.0442 | 0.049666 | 0.24559 | 0.95971 | 12.031 | 14/14 | False |

The physical mean ratio, scaled Jacobian, and exact planar-wedge determinant are independent of the target metric. Skewness = max absolute cosine between sampled equilateral-reference Jacobian columns (0 best). Metric mean ratio uses prescribed directional target sizes. No thermal convergence or wall-normal y+ qualification is claimed.

## Mesh refinement quality trends

![Mesh quality versus cell count](qualityTrends.png)

## L0

| Pin | Angular nodes | Radial rows | Normal-offset blend |
|---|---:|---:|---:|
| pin | 128 | 4 | 1.00 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 2 | 51.064 | 51.024 – 51.064 | 120 | 105.62 – 120 |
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
| pin | 160 | 6 | 1.00 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 3 | 28.76 | 28.76 – 28.76 | 120 | 72.184 – 120 |
| wire | 3 | 11.983 | 11.973 – 11.983 | 50 | 49.945 – 50 |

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
| pin | 160 | 8 | 0.85 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 4 | 18.092 | 35.66 – 35.864 | 120 | 123.58 – 237.88 |
| wire | 4 | 7.5382 | 10.296 – 15.076 | 50 | 72.699 – 99.998 |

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
| pin | 160 | 10 | 1.00 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 5 | 12.055 | 12.033 – 12.055 | 120 | 72.285 – 120 |
| wire | 5 | 5.0229 | 5.0229 – 5.0229 | 50 | 49.945 – 50 |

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

