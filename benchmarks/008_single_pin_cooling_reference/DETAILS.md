> Historical detailed record retained for numerical provenance. The [figure-led overview](README.md) describes the current benchmark; old run paths, defaults, and study status below may describe prior revisions.

# High-heating half-pitch wire-induced cooling reference

## Model setup

Both independent benchmarks use water with the existing constant-property material model, heated exposed pin walls, and no-slip adiabatic wires/duct. No heat-transfer or wire-mixing correlation is fitted. The 250 kW/m² heat flux is five times the original 50 kW/m². This is a numerical stress test; check absolute wall temperature and pressure before interpreting it as physically single-phase water. SST-URANS represents coherent mean/URANS vortices, not individually resolved turbulent eddies.

| Input | Single pin (008) | Three pins (009) |
|---|---|---|
| Pin diameter | 7.62 mm | 7.62 mm |
| Wire transverse diameter | 1.50 mm | 1.50 mm |
| Wire pitch | 50.8 mm | 50.8 mm |
| Axial span | 25.4 mm (180°) | 25.4 mm (180°) |
| Wire overlap / tangent fill | 0.10 mm / 0.7 | 0.10 mm / 0.7 |
| Pin lattice | Centered (1,1) | (1,1), (2,1), (2,2), 12.7 mm pitch |
| Duct | Circular, 0.40 mm tip gap | Hexagonal, 1.2 mm conservative all-phase envelope clearance |
| Wire phase / handedness | 0°, right-handed | Equal 0°, right-handed |
| Mean axial inlet speed | 0.8 m/s | 0.8 m/s |
| Inlet temperature | 293.15 K | 293.15 K |
| Pin heat flux | 250 kW/m² | 250 kW/m² |
| Inlet turbulence intensity | 5% | 5% |
| Outlet | Zero gauge traction | Zero gauge traction |

The three-pin cluster centroid is translated to the duct center. The skewed inlet shape is clearance-tapered and normalized by the actual inlet face integration to the specified mean axial speed. The heating is prescribed flux, not a prescribed temperature. Local wall-to-bulk temperature and derived heat-transfer coefficient are therefore the local cooling metrics.

## Step 1: steady mesh convergence

```sh
python -m pip install -e '.[compiled,amg]'
python -u benchmarks/008_single_pin_cooling_reference/run.py
python -u benchmarks/009_three_pin_cooling_reference/run.py
```

These scripts run only steady mesh qualification by default. The initial 50 kW/m² single-pin study generated a valid coarse mesh (7,080 prisms, minimum quality 0.30769); independently re-seeded L1–L3 sections did not pass triangle quality and were never solved. See workflow 49555943457. The revised single-pin strategy starts from the valid gap-graded section, uses conforming red refinement, and independently searches axial counts against the actual positive-Jacobian prism quality gate. New midpoints on demonstrably circular arc edges are projected onto the analytic circle, with quality-preserving backtracking. Existing tangent bridges and subdivided chord segments are retained. The audit reports projection blends, residuals, counts and quality. This is not full independent wall-geometry convergence. L3 can exceed the element budget; a failed level remains explicitly rejected.

The three-pin strategy retains quality-balanced radial rings and stationary core, wire inflation and graded gaps; successive levels independently reduce target transverse/axial spacing, increase surface/ring seeds and tighten chord tolerances. A refinement candidate is not guaranteed to pass.

Each candidate must cover the physical half-pitch, have named boundaries, positive Jacobians, connected fluid, min prism quality ≥0.30 and wall residual ≤75 µm. All use the same transported SST equations and solver settings. The existing conservative graph thermal scheme is monotone and may be numerically diffusive. Wall-normal y+ qualification remains outstanding. Two successive valid increasing-cell refinements must meet: pressure loss, mass flow, bulk rise 2%; peak wall rise 5%; crossflow and axial vorticity RMS, near-wire metrics and local wall-temperature map L2 10%; common wet area ≥99%. Mass/energy errors must be <1e-6. Choose the finest member of the first passing sequence. If no such sequence exists, the transient driver refuses to run. This is a refinement sensitivity gate, not a formal GCI.

Outputs in each benchmark's `steadyHighHeatResults`: study.json (including failed candidates and mesh settings), meshConvergence.png, each L*/mesh.npz, meshSections.png, steady.npz, progress.csv, velocityProfiles.png and wallMaps.png. All results are written separately from the earlier 50 kW/m² study.

## Wire-relative heating maps and velocity profiles

The map's horizontal axis is physical elevation z (mm). The vertical axis is the angle in degrees measured **from the wire centerline at that same elevation**, counterclockwise around that pin:

```
phi = (atan2(y-y_pin,x-x_pin) - phi_wire(0) - 2*pi*z/pitch) mod 2*pi
```

Thus 0° and 360° are the wire direction at every z, not fixed global azimuth. For each individual pin, face-quadrature weighted bins (12 azimuth × 4 axial) report wall rise above inlet, wall minus local mass-flow-weighted bulk temperature, and derived h=q''/(Twall-Tbulk) where positive. Dry/missing bins are masked, not interpolated. Bins are intended for common-mesh convergence comparisons; finer plot bins can be investigated separately.

At approximately 10%, 50% and 90% of the span, plot physical Cartesian axial velocity, transverse speed with scaled transverse arrows, and signed axial vorticity computed exactly from the linear triangular velocity profile. Vorticity is the in-plane curl d(v_y)/dx - d(v_x)/dy, not vortex identification by itself. These plots show crossflow circulation and changes along z; transient frames reveal evolution over physical time.

## Step 2: initialize transient from qualified steady state

```sh
python -u benchmarks/008_single_pin_cooling_reference/runTransient.py
python -u benchmarks/009_three_pin_cooling_reference/runTransient.py
```

Each standalone script reads the selected mesh settings and accepted steady checkpoint, checks the physical setup, steady solver settings, refinement gate and exact mesh fingerprint, then reuses velocity, pressure, temperature, k and omega at time zero. No steady solution is recomputed. `initializeFromSteady=False` selects the prescribed inlet-like initial condition instead, still on a qualified mesh. Existing results are never overwritten.

The inlet speed is perturbed sinusoidally by ±10% over one nominal flow-through period. Heating remains constant. The transient extends two flow-through times (63.5 ms at half pitch). Set the Strouhal assumption and minimum samples in the script:

```python
SETTINGS = ReferenceSettings(
    initializeFromSteady=True, strouhal=0.2, samplesPerShedding=50
)
```

The initial shedding estimate is f=St*U/D_wire = 106.67 Hz at 0.8 m/s, period 9.375 ms. Accounting for the +10% inlet speed gives 117.33 Hz and dt <= 170.45 µs at 50 samples per period. The actual characteristic speed is max(nominal inlet speed, maximum steady near-wire speed normal to local helical tangent) times (1+inletPulse). Near-wire sampling uses volume quadrature within two wire diameters of the wire centerline. The time increment is additionally limited by an optional dt cap, and rounded down to exactly cover the requested duration. The estimate is a conservative planning assumption, not proof of a shedding mode; temporal/CFL sensitivity and SST validity must be checked separately. With only nominal speed the interval requires 373 steps.

After a two-step comparison of ILU-GMRES (50/100), AMG-GMRES (100) and AMG/short-recurrence BiCGSTAB, choose the fastest physically accepted configuration meeting field/cooling agreement. Use the existing parallel CSR assembly, warm starts, cached preconditioners, inexact startup, Anderson, nested SST, conservation gate and bounded retry. No PISO, BDF2 or adaptive timestep is implied.

Transient outputs in `transientHighHeatResults`: study.json with the actual timestep derivation and selected method, solverComparison diagnostics, transient/history.json, accepted NPZ states at every step, velocityProfiles/step*.png, wallMaps/step*.png and corresponding GIF animations. Frames are approximately eight per estimated shedding cycle, with color/arrow scales fixed to the first plotted state and over-range colors indicated by extended colorbars. GIF playback speed is illustrative; titles report physical time. A separate temporal convergence study is needed before claiming a reference transient is grid/time converged.

## Verification status

See the [steady high-heat workflow](../../actions/workflows/coolingReference.yml). No optimized mesh or transient solution is claimed before measured acceptance. The revised workflow runs steady studies only; it does not automatically start transient solving.

## Gap-counted mesh review (current development)

[Measured mesh plots, gap counts, inflation dimensions and steady convergence README](review/README.md) is generated from actual runs and published by the verification workflow when results are available. The previous nested red-refinement description above is historical; the current single-pin benchmark uses a rigidly rotated staggered annulus with a fixed number of radial subdivisions, not global red refinement. The three-pin mesh uses separate stationary support neighborhoods with fixed angular connectivity and a graded central core. Four levels target 4, 6, 8, 10 gap intervals and 2, 3, 4, 5 radial inflation rows. Pin and wire total thickness targets are 120 and 50 µm, growth 1.35. These are initial sensitivity inputs, not qualified wall-normal layer dimensions. The three-pin ring search allocates at least half the target across each local ring and permits the stationary core target to be 1.5 times coarser. A fixed row count stretches as local clearance changes; it does not guarantee an exact full-gap count along every path. Measured shortest open gap probes at seven actual axial stations report length, intersected cell intervals, coincident nodes, largest interval, and target attainment. Contact/overlapping solids are not meshed as open gaps. Same-phase wires and 12.7 mm pin pitch do not constitute a wire-wire contact benchmark.

Every generated level includes actual 2D plane plots with a shared 0–1 triangle-quality colorbar and annotated minimum-gap probe, a full 3D poor-cell plot (q ≥ 0.45 transparent unless the rendering budget requires an explicitly labelled lower threshold), gap-spacing plots, inflation audit and steady CFD plots where solved. Filtering is for visualization only. The generated review README embeds the plots; no example illustrations are presented as numerical results. Mesh and flow gates are unchanged. Gap and inflation target failures are visible and must be reviewed; the radial target is not a guarantee of wall-normal y+ or exact 10-cell spacing.
