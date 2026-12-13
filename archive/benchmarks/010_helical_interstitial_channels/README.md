# 010 — Helical interstitial channels

**Status: revised geometry and independent section/short-span prism meshes executed. Full-length prism mesh and CFD reference pending.**

![Revised seven-pin geometry](case.svg)

The geometry is now identical to [Benchmark 011](../011_helical_mesh_quality/README.md), including the 50% primary junction fill.

| Parameter | Value |
|---|---:|
| Pin diameter / pin pitch | 7.62 / 10.944 mm |
| Number of pins | 7 |
| Wire diameter / helical pitch | 1.5 / 101.6 mm |
| Duct ID / length | 37 / 101.6 mm |
| Wire overlap / primary fill | 0.15 mm / 0.5 |
| Conservative minimum clearance | 1.974 mm |

Flow inputs retained: constant-property water, prescribed oscillatory inlet velocity, outlet pressure, no-slip walls, 500 W/m² inward pin/wire heat flux, adiabatic duct. Proposed unsteady RANS k–ω SST remains unimplemented. These are prescribed problem inputs, not results.

## Mesh approach

Use geometry-derived core size, independent pin/wire circumference seeds, graded wall layers and a uniform sequence of Z-normal node planes. Corresponding triangles are connected into **six-node prisms**. Planes normal to X or Y are generated independently by contouring the geometry and remeshing it, not by extracting a 3D mesh slice. The benchmark uses the same mesh-quality methods as 011. The full-turn domain remains unqualified; the executed mesh checks use only a 1 mm axial sweep.

| Mesh | Elements | Minimum shape quality |
|---|---:|---:|
| Z=0 mm, triangle | 16,724 | 0.13754 |
| X=4 mm, triangle | 41,866 | 0.00583 |
| Y=1 mm, triangle | 29,059 | 0.10731 |
| 0–1 mm, 9 planes, prism | 133,792 | 0.25508 |

Core gap divisor=6, core spacing=0.329 mm for these runs. X/Y sample spacing 0.5 mm. The X-normal mesh fails the provisional q≥0.05 shape threshold; finer geometry resolution and targeted improvement are required. Prism mesh connected and positive Jacobians, wall centroid residual max 4.94 µm. All four exported meshes reloaded with exact coordinates and connectivity. No CFD qualification. The older 50.8 mm pin / 2 m domain results are superseded and are accessible in repository history only as previous-case evidence.

```bash
python benchmarks/010_helical_interstitial_channels/run.py --output flow-mesh-results
```

[Inputs](case.json) · [Mesh screening summary](meshVerification.json) · [Parameter graphs](../011_helical_mesh_quality/README.md)


The newer periodic fixed-ray prism strategy in Benchmark 011 now completes a full wire pitch with exact end matching. The numerical results above remain the previous short-span harmonic-mesh screening; regenerate with the new strategy before treating a full-turn mesh as a flow reference.
