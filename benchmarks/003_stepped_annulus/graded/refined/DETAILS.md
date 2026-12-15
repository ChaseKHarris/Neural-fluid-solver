> Full numerical provenance; see the [figure-led overview](README.md).

# Benchmark 003 — further 3D prism refinement

**New study:** [2,027,520-prism-equivalent refinement](next/README.md); six additional completed runs, thermal spatial convergence remains pending.

**Status: 12 completed runs, 700 timesteps.** Periodic 3D solution, not an unrestricted fine full-circle solve. Angular convergence substantially improved; radial/axial thermal convergence remains open. This extends the [graded study](../README.md) without changing the geometry, boundary conditions or 20,000 W/m² heating.

## Method

Two angular cells repeat by rotation. Assemble Cartesian prism FE operators on a six-angular-cell stencil, use complete central rows, map scalar fields by periodic node correspondence, and rotate vector components into consistent local frames before solving. Reconstruct the full circumference for output. The reduced problem retains all three velocity components and prism quadrature, not a 2D meridional solve. It excludes long-wavelength azimuthal disturbances. Shared SST coefficients, graded mesher, element operators and graph diffusion; underlying projection/stress approximations unchanged.

| Full prism count | Angular divisions | Independent nodes | First height (µm) | Min q | q01 | % below .05 | Min scaled Jacobian |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10752 | 16 | 774 | 155.56 | 0.02432 | 0.02441 | 20.24 | 0.06222 |
| 36288 | 24 | 1664 | 91.80 | 0.02067 | 0.02398 | 20.11 | 0.05522 |
| 72576 | 48 | 1664 | 91.80 | 0.05196 | 0.06022 | 0.00 | 0.11041 |
| 145152 | 96 | 1664 | 91.80 | 0.12892 | 0.14885 | 0.00 | 0.21711 |
| 366912 | 96 | 4068 | 60.70 | 0.07507 | 0.09983 | 0.00 | 0.14516 |

L2 = .8 mm core spacing, 3 inflation layers; L3 = .4 mm core spacing, 4 layers, both 0.35 mm inflation thickness, growth 1.25. Positive Jacobians throughout. All new runs use alternating angular diagonals. The earlier full-circle 10,752-prism symmetric solution is reproduced across the saved time history with relative L2 differences of 1.75e−7 velocity / 1.84e−7 temperature rise (laminar), and 5.56e−6 / 4.22e−6 (SST). [CI source run](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49176845545): 88 tests, 6 subtests passed.

## Final results (1 s)

| Case | Prisms | Δp (Pa) | Outlet rise (K) | Mean heated wall rise (K) | Peak heated wall rise (K) | RMS speed (m/s) |
|---|---:|---:|---:|---:|---:|---:|
| L1_A16_laminar_0.02 | 10752 | 5.25457 | 0.317857 | 9.02169 | 24.34127 | 0.066381 |
| L1_A16_sst_0.02 | 10752 | 5.25786 | 0.317920 | 9.01918 | 24.34076 | 0.066378 |
| L2_A24_laminar_0.02 | 36288 | 4.59126 | 0.283709 | 9.58343 | 24.76253 | 0.065801 |
| L2_A24_sst_0.02 | 36288 | 4.59527 | 0.283820 | 9.58025 | 24.76212 | 0.065795 |
| L2_A48_laminar_0.02 | 72576 | 4.45099 | 0.284043 | 9.57970 | 24.79469 | 0.065262 |
| L2_A48_sst_0.02 | 72576 | 4.45496 | 0.284160 | 9.57642 | 24.79432 | 0.065256 |
| L2_A96_laminar_0.01 | 145152 | 4.41791 | 0.285925 | 9.57754 | 24.68980 | 0.065153 |
| L2_A96_laminar_0.02 | 145152 | 4.41777 | 0.284837 | 9.55717 | 24.56575 | 0.065109 |
| L2_A96_sst_0.01 | 145152 | 4.42226 | 0.286072 | 9.57393 | 24.68939 | 0.065147 |
| L2_A96_sst_0.02 | 145152 | 4.42208 | 0.284986 | 9.55349 | 24.56532 | 0.065103 |
| L3_A96_laminar_0.02 | 366912 | 4.15301 | 0.249136 | 9.87682 | 25.08152 | 0.065735 |
| L3_A96_sst_0.02 | 366912 | 4.15842 | 0.249405 | 9.87310 | 25.08164 | 0.065726 |

![Angular pressure](plots/angular-pressure.svg)
![Angular wall](plots/angular-wall.svg)
![Angular outlet](plots/angular-bulk.svg)
![Angular peak](plots/angular-peak.svg)

## Spatial and time refinement

| Refinement | Laminar U RMS (%) | Laminar T rise RMS (%) | SST U RMS (%) | SST T rise RMS (%) |
|---|---:|---:|---:|---:|
| angular 24→48 | 0.991 | 0.922 | 0.991 | 0.923 |
| angular 48→96 | 0.308 | 0.730 | 0.310 | 0.739 |
| radial/axial L2→L3 at 96 | 5.420 | 12.536 | 5.408 | 12.521 |
| dt .02→.01 at L2 A96 | 0.370 | 1.180 | 0.370 | 1.180 |

![Field sensitivities](plots/field-sensitivity.svg)

Angular means are interpolated on a common 250×100 interior meridional midpoint grid using linear triangles; cylindrical weights, finer denominator. The 48→96 angular refinement yields <1% changes in these fields. At fixed 96 angular divisions, L2→L3 still yields ~5.4% velocity and 12.5% temperature field changes. Laminar pressure, bulk rise, mean wall and peak wall changes relative to finer are 6.38%, 14.33%, 3.24%, 2.06%. The two-level .02→.01 s comparison at L2 A96 gives ~0.37% velocity and 1.18% thermal field change at 1 s, with maximum ~1.51% / 2.83% over t≥0.2 s. L3 time convergence and L3 angular convergence not established; no GCI or reference acceptance.

Matched L2 A96 vs 1,512-triangle axisymmetric calculation (same radial/axial layers, dt=.02 s): 3.439% velocity and 13.119% temperature RMS difference for laminar, 3.447% and 13.146% for SST. At L3, SST vs laminar meridional RMS differences only 0.130% / 0.091%. Therefore discretization and dimension effects dominate closure differences.

## Histories

![Pressure history](plots/history-pressure.svg)
![Wall history](plots/history-wall.svg)
![Peak history](plots/history-peak.svg)
![Outlet history](plots/history-bulk.svg)

The full-circle equivalent fields are reconstructed at 0.1 s intervals; separate raw archive contains all 12 NPZ solutions and full-resolution difference contours, worst-prism triangle highlights, and complete local histories. Repo CSV and JSON provide compact evidence and the runner regenerates raw fields.

## Verification and remaining limits

Sampled global flux error ≤0.247% of prescribed flow; finest final RMS divergence 4.87 s⁻¹ (not locally conservative). Sampled algebraic heat budget residual ≤2.06e−15, including inlet Dirichlet reaction; this is not independent physical energy validation. Minimum temperature rise zero. SST finest cumulative 69 positivity floor activations per periodic sector, not full-circle counts. At unchanged Re≈508/452, turbulence remains weak. Steady bulk-rise scale ≈0.4665 K, compared with transient fine ≈0.249 K at 1 s; heat is still accumulating. Pressure remains above the approximate fully developed friction plus expansion scale 2.066 Pa; the scale omits contraction and developing-flow losses. Retain earlier benchmark limitations (componentwise stress, first-order advection/time, weak continuity, outlet proximity). Next: radial/axial refinement and higher-order bounded transport, with corresponding angular quality checks and unrestricted full-circle comparison when computationally feasible.

## Reproduce

```bash
python benchmarks/003_stepped_annulus/run.py --backend periodic --level 3 --angular 96 --mode laminar --dt .02
python benchmarks/003_stepped_annulus/run.py --backend periodic --level 3 --angular 96 --mode sst --dt .02
python -m pytest -q tests/testPeriodicPrismFlow.py
```

[Final results](finalResults.csv) · [Finest histories](finestHistories.csv) · [Summary](summary.json). Local executed calculations used the same periodic equations with a local facet adapter; CI verifies the published shared-topology implementation on small full/reduced cases, not the entire large sweep.
