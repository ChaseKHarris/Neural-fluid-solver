# 002 — Heated bare annulus: laminar versus SST

**Preliminary:** seven completed transient runs; fine SST timed out. Thermal convergence and boundedness not established.

## 1. Geometry and boundary conditions

![Executed heated annulus geometry and boundary conditions](case.svg)

| Pin OD / duct ID | Span | Nominal inlet mean | Pin heat flux |
|---|---:|---:|---:|
| 7.62 / 16 mm | 25.4 mm | 0.05 m/s | 5 kW/m² |

Developed analytical inlet velocity, 293.15 K; no-slip adiabatic duct; zero outlet traction. Laminar and transported SST to 1 s. The discrete inlet is not flow-renormalized, so mass flow varies with geometric refinement.

## 2. Mesh and quality

![Executed transverse triangle meshes reconstructed from radial and angular counts](reviewFigures/meshPlanes.svg)

![Measured prism and transverse quality versus cell count](reviewFigures/quality.svg)

![Fine prism mesh with high quality cells transparent](reviewFigures/poorCells3D.svg)

| Mesh | Radial × angular × axial | Cells | Min prism q |
|---|---|---:|---:|
| Coarse | 2 × 16 × 4 | 256 | 0.47739 |
| Medium | 3 × 24 × 6 | 864 | 0.48437 |
| Fine | 4 × 28 × 7 | 1,568 | 0.45786 |

The geometry is reconstructed using the recorded structured annular discretization. No cells are removed by quality visualization.

## 3. Mesh sensitivity

![Outlet velocity sensitivity](plots/mesh-velocity.svg)

![Pressure loss sensitivity](plots/mesh-pressure.svg)

![Bulk temperature sensitivity](plots/mesh-bulkTemperature.svg)

![Heated-wall temperature sensitivity](plots/mesh-wallTemperature.svg)

## 4. Transient and closure comparison

![Transient outlet speed](plots/history-velocity.svg)

![Transient pressure drop](plots/history-pressure.svg)

![Transient bulk temperature](plots/history-bulkTemperature.svg)

![Transient heated wall temperature](plots/history-wallTemperature.svg)

![Measured velocity differences between closures](plots/velocityDifference.svg)

![Measured temperature differences between closures](plots/temperatureDifference.svg)

Temperature undershoot, the old approximate outlet bulk metric and the missing fine SST run preclude an accepted reference. The retained analytical pressure scale is 0.860336 Pa; nominal steady bulk rise is 0.093573 K, not an exact transient result.

## Reproduce and inspect data

```bash
python -m pip install -e '.[dev,amg,compiled]'
python -u benchmarks/002_heated_annulus/run.py
```

[Inputs](case.json) · [Histories](histories.csv) · [Measured summary](resultsSummary.json) · [Ring fields](ringFields.json) · [Detailed numerical record](DETAILS.md)


## Steady laminar reference

[Measured independent steady axisymmetric reference, wall-gradient convergence and mesh detail](steadyReference/README.md). The original transient/SST study above remains preliminary.

## Steady 3D quadratic-volume verification

[Measured 3D versus accepted 2D steady reference, mesh planes, field comparisons and solver correction](steady3D/README.md). The original zero-traction calculation and analytically matched outlet diagnostic are distinguished. The full 3D reference remains unqualified pending refinement.
