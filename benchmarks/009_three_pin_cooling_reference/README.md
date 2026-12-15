# 009 — Three-pin triangular lattice: local cooling reference

**Active reference qualification.** The current gap-resolved steady study must pass mesh, conservation and local-cooling criteria before a transient reference can be accepted.

## 1. Geometry and boundary conditions

![Three-pin triangular lattice at three wire phases, with boundary conditions](reviewFigures/setup.svg)

| Pin / wire OD | Wire pitch / span | Inlet | Pin heat flux |
|---|---|---|---:|
| 7.62 / 1.50 mm | 50.8 / 25.4 mm | 0.8 m/s, 293.15 K | 250 kW/m² |

Addresses (1,1), (2,1), (2,2); 12.7 mm pin pitch, hexagonal duct with 1.2 mm conservative envelope clearance. Water, 5% turbulence intensity, equal 0° initial phase, right-handed wire, no slip, adiabatic wire/duct and zero outlet traction. Constant-property single-phase approximation.

## 2. Mesh controls and spatial quality

| Level | Gap intervals requested | Pin/wire inflation rows | Pin/wire thickness |
|---|---:|---:|---|
| L0 | 4 | 2 | 120 / 50 µm |
| L1 | 6 | 3 | 120 / 50 µm |
| L2 | 8 | 4 | 120 / 50 µm |
| L3 | 10 | 5 | 120 / 50 µm |

Fixed-angular radial neighborhoods, stationary graded core with 1.5× core size factor; actual gaps audited at seven axial stations. Inflation growth 1.35; requested radial dimensions may be relaxed to preserve shape. Gap intersections and coincident node counts are distinct. Min prism q ≥ 0.30 and positive Jacobians required.

### [Open the measured mesh gallery and quality plots →](review/README.md)

The generated gallery embeds actual 2D node planes, 3D poor-quality cells with high-quality cells transparent, gap counts, radial inflation heights and quality metrics. It reports failed candidates, not just accepted ones.

## 3. Steady convergence

[Measured convergence plots and tables](review/README.md#steady-convergence) when available. Two consecutive increasing-resolution comparisons must pass 2% pressure and bulk rise, 5% peak wall rise, 10% near-wire/crossflow/vorticity/local wall field, and mass/energy imbalance below 10⁻⁶. No qualified mesh is implied by generating plots.

## 4. Solver results

[Measured steady velocity, vorticity and wire-relative wall maps](review/README.md). Wall-map vertical coordinate is angle from the local wire at elevation z; gray denotes unmeasured surface bins. Velocity plots use actual physical sections at several elevations. SST represents coherent URANS flow structures, not individually resolved turbulent eddies.

The transient starts from the qualified steady state by default. Strouhal 0.2, 50 steps per estimated shedding cycle, nominal maximum dt = 170.45 µs after accounting for the 10% inlet modulation; steady near-wire speed can reduce it further. No transient result until the steady gate passes.

## 5. Reproduction

```bash
python -m pip install -e '.[dev,amg,compiled]'
python -u benchmarks/009_three_pin_cooling_reference/run.py
```

Then, only after mesh qualification:

```bash
python -u benchmarks/009_three_pin_cooling_reference/runTransient.py
```

[Measured gallery](review/README.md) · [Physical setup and previous development record](DETAILS.md) · [Steady workflow](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49560598916)

The current output folders are `steadyHighHeatResults` and `transientHighHeatResults`; the former contains the local `review/README.md` even if a study fails its convergence gate.

