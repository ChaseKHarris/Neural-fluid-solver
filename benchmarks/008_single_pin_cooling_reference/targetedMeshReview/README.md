# Targeted mesh-only study

**No steady or transient CFD solution was attempted.** Mesh acceptance refers only to geometric and quality gates.

| Level | Prisms | Nodes | Stations | Min physical q | Min metric q | Min scaled J | Max skew | Wall residual (µm) | Gap probes met | Mesh gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| L0 | 19968 | 12960 | 27 | 0.0605 | 0.14823 | 0.29419 | 0.93949 | 42.316 | 14/14 | True |
| L1 | 61440 | 36960 | 33 | 0.036457 | 0.11169 | 0.29502 | 0.94001 | 22.91 | 14/14 | True |
| L2 | 93568 | 53856 | 44 | 0.050416 | 0.11395 | 0.25282 | 0.95543 | 36.693 | 14/14 | True |
| L3 | 291840 | 163328 | 58 | 0.056421 | 0.19624 | 0.3115 | 0.93347 | 22.164 | 14/14 | True |

The physical mean ratio, scaled Jacobian, and exact planar-wedge determinant are independent of the target metric. Skewness = max absolute cosine between sampled equilateral-reference Jacobian columns (0 best). Metric mean ratio uses prescribed directional target sizes. Ring prism reference columns now start on a same-row edge, consistently for every stagger variant; scaled Jacobian and Jacobian nonorthogonality are reference-orientation dependent and not directly comparable to the older diagonal-first ordering. Determinant, mean ratio and physical internal angles are invariant. No thermal convergence or wall-normal y+ qualification is claimed.

## Mesh refinement quality trends

![Mesh quality versus cell count](qualityTrends.png)

## L0

| Pin | Angular nodes | Radial rows | Normal-offset blend | Gap / inflation stagger |
|---|---:|---:|---:|---:|
| pin | 96 | 4 | 0.85 | 0.50 / 0.50 |

| Region | Physical min angle p01 (deg) | Metric min angle p01 (deg) | Metric near-equilateral fraction |
|---|---:|---:|---:|
| all | 7.3172 | 19.728 | 0.47154 |
| wireTip | 3.8229 | 19.728 | 0.35931 |
| junction | 2.9305 | 7.5679 | 0.20432 |
| nearWire | 3.8229 | 9.5074 | 0.34967 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 2 | 51.064 | 97.088 – 101.44 | 120 | 151.99 – 238.38 |
| wire | 2 | 21.277 | 29.655 – 41.883 | 50 | 72.626 – 95.586 |

### Actual transverse planes and smallest gaps

![Actual transverse planes and smallest gaps](L0/gapPlanes.png)

### Near-wall node placement

![Near-wall node placement](L0/inflationDetail.png)

### Wire-relative physical and metric triangle angles

![Wire-relative physical and metric triangle angles](L0/wireTriangleAngles.png)

### Matched-count row offset comparison

![Matched-count row offset comparison](L0/staggerComparison.png)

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
| pin | 160 | 6 | 0.85 | 0.50 / 0.50 |

| Region | Physical min angle p01 (deg) | Metric min angle p01 (deg) | Metric near-equilateral fraction |
|---|---:|---:|---:|
| all | 7.475 | 23.738 | 0.47686 |
| wireTip | 7.5377 | 17.03 | 0.39042 |
| junction | 4.2171 | 8.9632 | 0.22177 |
| nearWire | 4.7652 | 14.873 | 0.37458 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 3 | 28.76 | 56.67 – 57.13 | 120 | 157.86 – 238.38 |
| wire | 3 | 11.983 | 16.896 – 23.589 | 50 | 72.476 – 98.426 |

### Actual transverse planes and smallest gaps

![Actual transverse planes and smallest gaps](L1/gapPlanes.png)

### Near-wall node placement

![Near-wall node placement](L1/inflationDetail.png)

### Wire-relative physical and metric triangle angles

![Wire-relative physical and metric triangle angles](L1/wireTriangleAngles.png)

### Matched-count row offset comparison

![Matched-count row offset comparison](L1/staggerComparison.png)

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
| pin | 136 | 8 | 0.50 | 0.50 / 0.50 |

| Region | Physical min angle p01 (deg) | Metric min angle p01 (deg) | Metric near-equilateral fraction |
|---|---:|---:|---:|
| all | 8.3173 | 11.551 | 0.46796 |
| wireTip | 5.2764 | 11.687 | 0.32827 |
| junction | 4.3319 | 7.3386 | 0.19364 |
| nearWire | 4.927 | 9.4242 | 0.32972 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 4 | 18.092 | 69.397 – 77.332 | 120 | 264.86 – 512.94 |
| wire | 4 | 7.5382 | 17.22 – 32.543 | 50 | 124.83 – 206.27 |

### Actual transverse planes and smallest gaps

![Actual transverse planes and smallest gaps](L2/gapPlanes.png)

### Near-wall node placement

![Near-wall node placement](L2/inflationDetail.png)

### Wire-relative physical and metric triangle angles

![Wire-relative physical and metric triangle angles](L2/wireTriangleAngles.png)

### Matched-count row offset comparison

![Matched-count row offset comparison](L2/staggerComparison.png)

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

| Pin | Angular nodes | Radial rows | Normal-offset blend | Gap / inflation stagger |
|---|---:|---:|---:|---:|
| pin | 256 | 10 | 0.50 | 0.50 / 0.50 |

| Region | Physical min angle p01 (deg) | Metric min angle p01 (deg) | Metric near-equilateral fraction |
|---|---:|---:|---:|
| all | 10.733 | 11.778 | 0.43719 |
| wireTip | 10.844 | 15.705 | 0.34054 |
| junction | 5.822 | 11.409 | 0.20703 |
| nearWire | 6.626 | 12.686 | 0.326 |

| Patch | Requested layers | First target (µm) | Measured first distance min–max (µm) | Thickness target (µm) | Measured layer extent min–max (µm) |
|---|---:|---:|---:|---:|---:|
| pin | 5 | 12.055 | 26.88 – 51.408 | 120 | 225.39 – 511.74 |
| wire | 5 | 5.0229 | 11.321 – 20.298 | 50 | 125.11 – 202.05 |

### Actual transverse planes and smallest gaps

![Actual transverse planes and smallest gaps](L3/gapPlanes.png)

### Near-wall node placement

![Near-wall node placement](L3/inflationDetail.png)

### Wire-relative physical and metric triangle angles

![Wire-relative physical and metric triangle angles](L3/wireTriangleAngles.png)

### Matched-count row offset comparison

![Matched-count row offset comparison](L3/staggerComparison.png)

### Actual local helical node trajectories

![Actual local helical node trajectories](L3/localSwirl.png)

### Physical and metric quality, Jacobian, skew and aspect

![Physical and metric quality, Jacobian, skew and aspect](L3/metricPlanes.png)

### 3D quality hotspots

![3D quality hotspots](L3/hotspots3D.png)

### Axial quality distributions

![Axial quality distributions](L3/axialQuality.png)

### Actual gap interval measurements

![Actual gap interval measurements](L3/gapCounts.png)

