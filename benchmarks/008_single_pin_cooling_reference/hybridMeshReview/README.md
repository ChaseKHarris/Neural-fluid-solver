# Hybrid swept-element feasibility study

Actual phase-aware source meshes from [workflow 49604054824](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49604054824). No CFD solve.
The same nodes and wall/interface edges are retained. Qualified quad pairs are chosen jointly across all axial intervals. No mixed flow solver is claimed.

| Level | Source wedges | Hex8 | Remaining Wedge6 | Total cells | Reduction | Nodes |
|---|---:|---:|---:|---:|---:|---:|
| L0 | 19,968 | 9,672 | 624 | 10,296 | 48.4% | 12,960 |
| L1 | 61,440 | 30,176 | 1,088 | 31,264 | 49.1% | 36,960 |
| L2 | 93,568 | 45,924 | 1,720 | 47,644 | 49.1% | 53,856 |
| L3 | 291,840 | 145,179 | 1,482 | 146,661 | 49.7% | 163,328 |

## L0

![Actual mixed transverse quality](L0/hybridPlanes.png)

![Mixed 3D quality hotspots](L0/hybridHotspots3D.png)

### Assembly proxy and geometry-only curvature

![Matched scalar assembly](L0/assemblyComparison.png)

Median assembly ratio (wedge/hybrid): **0.915x**. No global DOF reduction; no fluid solver timing.

![Measured Q4/Q8 wall residual](L0/curvedWall.png)

RMS wall residual: Q4 17.8 µm, Q8 5 µm. Midside coordinates are geometry only. No curved volume Jacobian check or solver acceptance.

## L1

![Actual mixed transverse quality](L1/hybridPlanes.png)

![Mixed 3D quality hotspots](L1/hybridHotspots3D.png)


## L2

![Actual mixed transverse quality](L2/hybridPlanes.png)

![Mixed 3D quality hotspots](L2/hybridHotspots3D.png)


## L3

![Actual mixed transverse quality](L3/hybridPlanes.png)

![Mixed 3D quality hotspots](L3/hybridHotspots3D.png)

