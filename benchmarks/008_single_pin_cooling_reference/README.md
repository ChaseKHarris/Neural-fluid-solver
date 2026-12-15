# Half-pitch wire-induced local cooling reference

Status: implementation and verification workflow, **no selected mesh or transient result is asserted until the study passes**.

Run the independent scripts from the repository root:
```sh
python -m pip install -e '.[compiled,amg]'
python -u benchmarks/008_single_pin_cooling_reference/run.py
python -u benchmarks/009_three_pin_cooling_reference/run.py
```

Both cases use water, 7.62 mm pins, 1.50 mm wire, 0.10 mm overlap, 0.7 tangent fill, 50.8 mm wire pitch, 25.4 mm span (180 degrees), 0.8 m/s asymmetric mean inlet, 293.15 K inlet, 50 kW/m² heat flux on exposed pins and adiabatic no-slip wires/duct. The single pin retains the circular duct, 0.40 mm minimum wire-tip clearance. The three-pin case uses one-based ring-position addresses (1,1), (2,1), (2,2) of a triangular lattice with 12.7 mm pitch; the cluster centroid is translated to the duct center. All wires have equal pitch and phase. A hex duct provides at least 1.2 mm conservative all-phase envelope clearance. These are declared benchmark assumptions, not a model of a specific apparatus.

## Steady mesh qualification

Independently generate up to four geometry-conforming meshes with smaller transverse sizing, tighter chord tolerances, and finer axial spacing. Single pin uses the rigid swept gap-graded section; three pins use quality-balanced local radial rings and stationary core, with protected wire inflation and axial quality search. No assumption that a quality metric alone validates wall heat transfer. Reject disconnected/inverted meshes, quality <0.30, wall residual >75 µm, missing named surfaces or incorrect span. Record measured cell count, quality distribution, wall residual, and near-wall metrics. Wall-normal y+ qualification is not established.

All mesh levels solve the same steady transported SST equations with common convergence and physical acceptance criteria. Compare two successive refinements against the finer solution: pressure loss, mass flow and bulk rise 2%, peak wall rise 5%, crossflow and axial vorticity RMS 10%, near-wire RMS metrics 10%, wall-temperature map L2 10%, shared wet wall area >=99%. Mass/energy conservation must be within 1e-6. A passing sequence chooses the finest member of that sequence; absent a pass, transient solving is blocked. This is a provisional refinement-sensitivity gate, not a formal GCI or turbulence validation. The current monotone graph thermal scheme may require further refinement or a higher-order flux limiter for local cooling.

Wall maps use fixed 12 azimuth × 4 axial bins in the individual wire-relative coordinate. Section bulk temperature is mass-flow weighted. Near-wire vorticity and crossflow are volume-weighted within two wire diameters of the helical centerline. At prescribed heat flux, report local wall-to-bulk temperature and derived h where positive; vorticity is URANS/coherent mean vorticity rather than resolved turbulent eddies.

## Acceleration and transient

Existing compiled CSR assembly, block Schur preconditioning, AMG, warm starts, inexact solves, Anderson, nested SST, and conservation-aware retry are reused. New BiCGSTAB provides a short-recurrence alternative; compare against ILU-GMRES (restart 50 and 100) and AMG-GMRES (100) on identical selected-mesh steady initial conditions. Retain the fastest configuration passing original physical and matched-field/cooling gates. Two-step timing is a screening measurement, not an end-to-end speed claim. All four candidates are optional algorithm choices, not changes to equations.

The transient starts from the qualified steady state, with a 10% sinusoidal inlet-speed perturbation over a nominal flow-through period, 0.5 ms time increment, and two flow-through times (~64 ms, 127 steps for half pitch). Heat flux stays constant. Full accepted states and metrics are saved; rejected states remain separate. No empirical fitting. Temporal convergence is a separate required study before claiming transient truth.

PISO/SIMPLEC, non-iterative advancement, BDF2, adaptive timestepping, higher-order bounded thermal fluxes and PETSc distributed solves are not implemented by this change. Do not substitute unverified acceleration for a qualified reference.

Outputs: study.json, each L*/mesh.npz, steady.npz, progress.csv, solverComparison/*, transient/history.json and per-step states. A new output directory is required for a repeated study. 
