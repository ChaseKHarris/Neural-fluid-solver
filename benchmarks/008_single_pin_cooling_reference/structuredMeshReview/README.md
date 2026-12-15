# Structured sweep and curved volume research

Measured L0 phase-aware meshes from workflow 49604054824. No CFD solve. All physical wall and support nodes retained for the structured trials.
The source target metric is sampled from the nearest source strip cell at each axial interval; no fitting to new edges. Positive geometric candidates may still fail the unchanged shape gate.

## Curved volume geometry

| Projection fraction | Nonpositive sampled cells | Minimum sampled determinant | RMS wall residual (µm) |
|---:|---:|---:|---:|
| 0.0 | 0 | 4.351e-12 | 17.844 |
| 1.0 | 70 | -1.807e-11 | 4.999 |
| 0.75 | 26 | -5.546e-12 | 4.532 |
| 0.5 | 0 | 2.975e-12 | 8.244 |
| 0.25 | 0 | 3.663e-12 | 12.932 |

The edge-corrected volume has six solution nodes. Positivity is sampled, not certified. Geometry-only correction is not used in the production solver.

## Exact screw geometry, reduced axial stations

| Axial coarsening | Stations | Nodes | Chord RMS (µm) | Mapped RMS (µm) |
|---:|---:|---:|---:|---:|
| 1 | 27 | 12960 | 17.832 | 11.041 |
| 2 | 14 | 6720 | 42.603 | 11.041 |
| 4 | 8 | 3840 | 126.897 | 11.041 |

Exact screw integration retains the polygonal transverse contour. It does not demonstrate flow accuracy at reduced axial resolution.

## Variable-count and directly generated quadrilateral strips

| Trial | Nodes | Hexes | Wedges | Minimum metric q | Gate | Scalar assembly (s) | AMG-CG solve (s) |
|---|---:|---:|---:|---:|---|---:|---:|
| Source | 12960 | 0 | 19968 | — | — | 0.1129 | 0.09083 |
| directKeep | 12960 | 4992 | 9984 | 0.1482 | True | 0.1185 | 0.08875 |
| direct | 12960 | 9984 | 0 | 0.1153 | True | 0.1223 | 0.09943 |
| transition80 | 12447 | 0 | 18980 | 0.1482 | True | 0.1074 | 0.09081 |
| transition65 | 12069 | 0 | 18252 | 0.1482 | True | 0.1028 | 0.08884 |
| mixed80 | 12447 | 0 | 18980 | 0.1482 | True | 0.1073 | 0.09196 |
| mixed65 | 12069 | 0 | 18252 | 0.1482 | True | 0.1016 | 0.09067 |
| inflation85 | 11691 | 0 | 17524 | 0.1482 | False | 0.09832 | 0.08947 |

CG solves a scalar manufactured discrete linear axial field with end-plane Dirichlet conditions and its implied load; setup and residual are retained in study.json. It is not momentum-pressure solve timing.


### directKeep

![Measured planes](directKeep/planes.png)

![Measured 3D quality hotspots](directKeep/hotspots3D.png)

### direct

![Measured planes](direct/planes.png)

![Measured 3D quality hotspots](direct/hotspots3D.png)

### transition80

![Measured planes](transition80/planes.png)

![Measured 3D quality hotspots](transition80/hotspots3D.png)

### transition65

![Measured planes](transition65/planes.png)

![Measured 3D quality hotspots](transition65/hotspots3D.png)

### mixed80

![Measured planes](mixed80/planes.png)

![Measured 3D quality hotspots](mixed80/hotspots3D.png)

### mixed65

![Measured planes](mixed65/planes.png)

![Measured 3D quality hotspots](mixed65/hotspots3D.png)

### inflation85

![Measured planes](inflation85/planes.png)

![Measured 3D quality hotspots](inflation85/hotspots3D.png)

## Independent axial geometry and field resolution

![Measured axial field reduction](axialFieldReduction.svg)

The fine positive swept geometry retains all 27 planes. Only the linear field basis is reduced. Direct scalar stiffness matches independent global Galerkin projection to about 1e-16 relative norm; mass/linear-axial energy checks pass. These measurements were made in the local research container with one BLAS thread, not on the Mac or CI. The fine local operator cost remains unchanged; no CFD solution accuracy or speedup is claimed.

| Field planes | Nodes | Scalar stiffness nonzeros | Restriction + sparse scatter (s) |
|---:|---:|---:|---:|
| 27 | 12960 | 235104 | 0.04598 |
| 14 | 6720 | 119040 | 0.01818 |
| 8 | 3840 | 65472 | 0.01283 |

[Full measured data](axialFieldReduction.json).
