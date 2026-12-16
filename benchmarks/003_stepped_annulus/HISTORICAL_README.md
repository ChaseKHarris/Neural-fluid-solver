# Benchmark 003 — historical investigations (not active steady verification)

See the [active steady-only benchmark](README.md) for the current reference-first process.

**Current steady verification:** [76.2 mm matched independent 2D and mixed quadratic 3D study](steadyVerification/README.md). Fine fields agree within 0.1%, but sharp-corner gradient and final independent refinement gates remain open. Earlier axisymmetric, full 3D and compact periodic research is retained below.

## 1. Geometry and boundary conditions

![Annular contraction, expansion and heated shoulders](case.svg)

| Radius: pin / step / duct | Span / step length | Mean inlet speed | Pin + shoulder heat flux |
|---|---|---:|---:|
| 7.62 / 10.16 / 12.70 mm | 25.4 / 5.08 mm | 0.05 m/s | 20 kW/m² (graded) |

Water; developed inlet at 293.15 K, adiabatic duct, no slip, zero outlet modified pressure. The original orthogonal study used **5 kW/m²**, so its temperatures are not directly interchangeable with the later studies.

## 2. Mesh and spatial quality

![Actual graded meridional mesh](graded/plots/mesh-meridional.svg)

![Actual graded transverse prism section](graded/plots/mesh-transverse.svg)

![Angular spacing effect on prism quality](graded/plots/angular-quality.svg)

![Measured minimum prism shape quality across mesh and angular refinement](graded/refined/next/plots/quality-minQ.svg)

![First-percentile quality across refinements](graded/refined/next/plots/quality-q01.svg)

![Spatial location and shape of worst prism triangle](graded/refined/next/plots/worstTriangle.svg)

Inflation thickness 0.35 mm, growth 1.25. Latest L4 has five layers, 42.65 µm first height, 40 radial and 148 axial subdivisions. L5 is a **mesh-only** screen. Angular A192 L4 minimum q = 0.1170; positive Jacobians. The periodic formulation restricts allowed azimuthal modes.

## 3. Mesh convergence — latest 20 kW/m² study

![Pressure sensitivity](graded/refined/next/plots/mesh-dp.svg)

![Outlet heating sensitivity](graded/refined/next/plots/mesh-bulkRise.svg)

![Peak heated wall sensitivity](graded/refined/next/plots/mesh-wallMax.svg)

![RMS velocity sensitivity](graded/refined/next/plots/mesh-rmsU.svg)

![Spatial versus temporal full-field sensitivity](graded/refined/next/plots/fieldConvergence.svg)

![Spatial temperature difference between meshes](graded/refined/next/plots/meshTemperatureDifference.svg)

L3→L4 at fixed 192 angular divisions: velocity field changes ≈7.5%; thermal-rise field ≈13.6%; outlet rise ≈19%. No accepted thermally converged mesh.

## 4. Solver comparisons and transient fields

![Matched meridional and full 3D solution comparison](graded/plots/dimension-comparison.svg)

![Spatial velocity difference by formulation](graded/plots/dimension-velocity.svg)

![Spatial temperature difference by formulation](graded/plots/dimension-temperature.svg)

![Heated wall temperature histories](graded/refined/next/plots/history-wallMean.svg)

![Pressure loss histories](graded/refined/next/plots/history-dp.svg)

![Laminar versus SST velocity fields](graded/refined/next/plots/modelVelocityDifference.svg)

![Laminar versus SST temperature fields](graded/refined/next/plots/modelTemperatureDifference.svg)

## 5. Retained study sequence

| Study | Evidence |
|---|---|
| Original orthogonal FV, 5 kW/m² | [Original figures and detailed report](DETAILS.md#original-orthogonal-grid-study) |
| Graded 2D and full 3D, 20 kW/m² | [Mesh and field gallery](graded/README.md) |
| Compact periodic refinement | [Angular and timestep gallery](graded/refined/README.md) |
| Latest compact periodic extension | [Full mesh, convergence and results gallery](graded/refined/next/README.md) |

## Reproduce and inspect data

```bash
python -m pip install -e '.[dev,amg,compiled]'
python -u benchmarks/003_stepped_annulus/run.py
```

[Current runner](run.py) · [Original input](case.json) · [Latest quality CSV](graded/refined/next/meshQuality.csv) · [Latest results CSV](graded/refined/next/finalResults.csv) · [Detailed numerical record](DETAILS.md)


Set the editable solver controls in `run.py`; the original orthogonal runner remains under `orthogonal/`. Historical command-line examples in detailed records may predate the current Python settings.
