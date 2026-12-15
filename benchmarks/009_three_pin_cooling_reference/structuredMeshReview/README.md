# Structured sweep and curved volume research

Measured L0 phase-aware meshes from workflow 49604054824. No CFD solve. All physical wall and support nodes retained for the structured trials.
The source target metric is sampled from the nearest source strip cell at each axial interval; no fitting to new edges. Positive geometric candidates may still fail the unchanged shape gate.

## Curved volume geometry

| Projection fraction | Nonpositive sampled cells | Minimum sampled determinant | RMS wall residual (µm) |
|---:|---:|---:|---:|
| 0.0 | 0 | 3.11e-12 | 15.466 |
| 1.0 | 66 | -4.685e-13 | 5.835 |
| 0.75 | 0 | 1.199e-12 | 5.813 |
| 0.5 | 0 | 2.493e-12 | 8.250 |
| 0.25 | 0 | 2.939e-12 | 11.692 |

The edge-corrected volume has six solution nodes. Positivity is sampled, not certified. Geometry-only correction is not used in the production solver.

## Variable-count and directly generated quadrilateral strips

| Trial | Nodes | Hexes | Wedges | Minimum metric q | Gate | Scalar assembly (s) | AMG-CG solve (s) |
|---|---:|---:|---:|---:|---|---:|---:|
| Source | 63342 | 0 | 108836 | — | — | 0.626 | 0.4069 |
| directKeep | 63342 | 0 | 108836 | 0.02835 | False | 0.6297 | 0.4127 |
| direct | 63342 | 9984 | 88868 | 0.02821 | False | 0.6447 | 0.4365 |
| transition80 | 61317 | 0 | 104936 | 0.02835 | False | 0.6125 | 0.3995 |
| transition65 | 59778 | 0 | 101972 | 0.02835 | False | 0.5912 | 0.372 |
| mixed80 | 61317 | 0 | 104936 | 0.02835 | False | 0.6051 | 0.3889 |
| mixed65 | 59778 | 0 | 101972 | 0.02835 | False | 0.5866 | 0.373 |
| inflation85 | 58239 | 0 | 99008 | 0.02835 | False | 0.5732 | 0.4002 |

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
| 27 | 63342 | 1217706 | 0.21592 |
| 14 | 32844 | 616560 | 0.13838 |
| 8 | 18768 | 339108 | 0.08245 |

[Full measured data](axialFieldReduction.json).
