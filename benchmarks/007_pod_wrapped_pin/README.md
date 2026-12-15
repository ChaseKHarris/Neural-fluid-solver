# 007 — Wrapped pin: POD-Galerkin and transient solver acceleration

**Executed steady study:** 21 numerically converged ROM cases, five passing physical and accuracy gates. The full refined transient FOM/POD comparison remains unverified.

## 1. Geometry and method

![Common full-pitch wire-wrapped geometry and boundary conditions](../004_heated_wrapped_pin/figures/setup.svg)

![Offline transverse POD training and projected online equations](figures/podWorkflow.svg)

Same 004 physical inputs: 50 kW/m², 0.8 m/s, full pitch. Modal coefficients solve projected governing equations; full-order assembly and thermal graph flux correction remain.

## 2. Mesh and quality

![Common steady comparison mesh](../004_heated_wrapped_pin/figures/common3Dmesh.svg)

![Common steady mesh prism quality hotspots](../004_heated_wrapped_pin/reviewFigures/poorCells3D.svg)

![Refined transient Cartesian mesh](figures/refinedTransientMesh.svg)

| Study | Prisms | Stations | Min prism q |
|---|---:|---:|---:|
| Steady POD | 15,104 | 65 | 0.30852 |
| Refined transient | 120,832 | 129 | 0.30874 |

The refined transient mesh has fixed polygonal chords; neither mesh is a qualified thermal reference. The rank study changes the approximation space, not the mesh.

## 3. Steady ROM rank sensitivity and results

![Measured rank fraction, field error and solver timing](figures/rankSweep.svg)

![Fastest passing steady POD settings compared to original full-order solution](reviewFigures/selectedComparison.svg)

Measured solve-time ratios: laminar 0.96×, prescribed SST 1.62×, transported SST 2.50×. Basis training is excluded. Training includes the comparison geometry and closures; not an unseen-input validation.

## 4. Transient workflow and acceleration

![Global transient POD training window and independent replay](figures/transientWorkflow.svg)

64 × 1 ms steps on the refined mesh. The local driver currently uses conservation-aware nested SST, compiled assembly and Schur-ILU GMRES. Earlier outputs and timings belong to different revisions and are preserved in [the historical detailed record](DETAILS.md).

| Script | Purpose |
|---|---|
| `runLocalTransient.py` | Current restartable FOM/ROM run; output `localConservativeTransientResults` |
| `recoverLocalTransient.py` | Import accepted original CPU checkpoints without overwriting them |
| `compareMomentumSolvers.py`, `compareMomentumSensitivity.py` | Matched matrix and warm replay comparisons |
| `compareNonlinearSolvers.py`, `compareNestedTurbulence.py` | Matched physical step comparisons |
| `compareAssembly.py`, `checkLocalCPU.py` | CPU assembly and restart verification |
| `plotTransientFields.py` | Plot saved transient fields |

No complete refined trajectory or trained transient result is asserted. Small verification runs are not a substitute for the full case.

## Measured spatial fields

<!-- archived-field-gallery:start -->
[All three closure field plots and provenance](fieldGallery/README.md).

![Wire-relative wall temperature](fieldGallery/wallMaps.png)

![Transported SST velocity, axial curl and temperature](fieldGallery/k_omega_sst.png)

![Transported SST matched-mesh POD error](fieldGallery/k_omega_sstError.png)
<!-- archived-field-gallery:end -->

## Reproduce and inspect data

```bash
python -m pip install -e '.[dev,amg,compiled]'
python -u benchmarks/007_pod_wrapped_pin/runLocalTransient.py
```

[Steady rank results](resultsSummary.json) · [Inputs](case.json) · [Uniform rank workflow](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49337895386) · [Mixed rank workflow](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49338656039) · [Detailed numerical record](DETAILS.md)


For the steady rank study run `run.py` after extracting the 004 solution archives.
