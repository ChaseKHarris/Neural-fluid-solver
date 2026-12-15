# Hybrid swept-element feasibility study

Actual phase-aware source meshes from [workflow 49604054824](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49604054824). No CFD solve.
The same nodes and wall/interface edges are retained. Qualified quad pairs are chosen jointly across all axial intervals. No mixed flow solver is claimed.

| Level | Source wedges | Hex8 | Remaining Wedge6 | Total cells | Reduction | Nodes |
|---|---:|---:|---:|---:|---:|---:|
| L0 | 108,836 | 24,882 | 59,072 | 83,954 | 22.9% | 63,342 |
| L1 | 176,384 | 47,904 | 80,576 | 128,480 | 27.2% | 99,000 |
| L2 | 398,094 | 116,745 | 164,604 | 281,349 | 29.3% | 217,316 |

## L0

![Actual mixed transverse quality](L0/hybridPlanes.png)

![Mixed 3D quality hotspots](L0/hybridHotspots3D.png)

### Assembly proxy and geometry-only curvature

![Matched scalar assembly](L0/assemblyComparison.png)

Median assembly ratio (wedge/hybrid): **0.979x**. No global DOF reduction; no fluid solver timing.

![Measured Q4/Q8 wall residual](L0/curvedWall.png)

RMS wall residual: Q4 15.5 µm, Q8 5.83 µm. Midside coordinates are geometry only. No curved volume Jacobian check or solver acceptance.

## L1

![Actual mixed transverse quality](L1/hybridPlanes.png)

![Mixed 3D quality hotspots](L1/hybridHotspots3D.png)


## L2

![Actual mixed transverse quality](L2/hybridPlanes.png)

![Mixed 3D quality hotspots](L2/hybridHotspots3D.png)

