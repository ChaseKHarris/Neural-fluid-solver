> Historical detailed record retained for numerical provenance. The [figure-led overview](README.md) describes the current benchmark; old run paths, defaults, and study status below may describe prior revisions.

# 007 — POD-Galerkin heated wrapped pin

**Status: 21 numerically converged POD-Galerkin solves, including five passing all acceptance and accuracy gates.**

![Geometry and boundary conditions](../004_heated_wrapped_pin/figures/setup.svg)

![Common full-order mesh](../004_heated_wrapped_pin/figures/common3Dmesh.svg)

Same water, pin and wire dimensions, 0.7 infill, full 50.8 mm pitch, asymmetric
0.8 m/s mean inlet, 20 °C inlet temperature, 50 kW/m² pin heating, no-slip
adiabatic wire/duct and zero outlet traction as [004](../004_heated_wrapped_pin).
The 15,104-prism mesh and its 65 axial stations are unchanged. No additional
helical-coordinate reduction or flow symmetry assumption is applied.

## Concept

![Offline and online POD workflow](figures/podWorkflow.svg)

The existing three solutions supply transverse snapshots at all stations.
For each variable, compute a section-area-weighted POD basis on free nodes.
Use uncentered POD after extracting an exact conservation enrichment.
Start at half the empirical numerical rank and halve again four times.
Velocity retains all three Cartesian components. Pressure, temperature and
transported turbulence quantities have their own bases. The physical inlet
and wall values are imposed exactly rather than approximated by modes.

At each nonlinear iteration, assemble the same discrete momentum and
pressure equations as 004, project both the equations and their unknowns
into the trial/test space, and solve the coupled modal system. Repeat for
the two transported SST equations when applicable. Solve the thermal
equation on its own modal basis. Reconstruct the nodal fields for evaluating
the next iteration and for plotting. No snapshot interpolation or reference
solution is used as an online initial guess. The auxiliary thermal flux
projection remains full order. Constant pressure and thermal modes retain
the summed continuity and thermal-energy equations; the reduced turbulence
solver reports positivity corrections and any resulting projected residual.

The first implementation deliberately retains full-order quadrature and
operator assembly. Reducing the equation count can increase matrix density;
actual wall-clock time and memory are measured, not inferred from DOF count.
Further hyper-reduction would require a separate conservation/accuracy study.

## Reproduction and metrics

Extract the three 004 workflow solution archives into 004/results, then run
`python benchmarks/007_pod_wrapped_pin/run.py`. Each case saves its solution
fields, section plots, progress and summary. Compare to the same Cartesian
004 closure, using weighted relative L2 velocity, pressure and temperature
rise errors, pressure loss, peak pin rise, bulk rise, outlet velocity and
global continuity/energy. Also compare with [006](../006_coupled_plane_wrapped_pin)
as a finer but not thermally grid-converged reference. Basis training includes
the same problem and closures, so this is a reproduction test, not unseen
inlet generalization. Nonlinear convergence, conservation, and accuracy
acceptance are distinct.

## Measured rank study

Uniform rank fractions reduce each active variable independently to the ceiling of the specified fraction of its empirical rank. Ranks after extracting conservation modes are 193 velocity, 158 pressure, 158 temperature, 58 k, and 64 omega. Add one conservation/enrichment mode per variable. All 65 axial stations are retained. Timings exclude training and setup and are observed on separate workflow runners. The full-order free unknown counts are 25,119 for coupled momentum/pressure, 10,176 temperature and 4,928 each for transported k and omega. Counts are sums across systems, not the dimension of a single matrix.

![Measured errors and timings](figures/rankSweep.svg)

| Closure | Rank retained | Momentum DOF | T DOF | Velocity error % | Temperature-rise error % | Pressure-drop error % | Peak-wall-rise error % | s | Gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| laminar | 50% | 11472 | 5120 | 0.242 | 4.922 | 0.009 | 1.954 | 74.08 | PASS |
| laminar | 25% | 5865 | 2624 | 0.266 | 12.911 | 0.053 | 0.240 | 31.50 | Accuracy fail |
| laminar | 12.5% | 3029 | 1344 | 0.336 | 16.562 | 0.017 | 5.002 | 32.79 | Physical/numerical fail |
| laminar | 6.25% | 1611 | 704 | 0.527 | 11.661 | 0.003 | 0.509 | 19.43 | Physical/numerical fail |
| laminar | 3.125% | 902 | 384 | 2.510 | 23.753 | 0.411 | 12.656 | 23.14 | Physical/numerical fail |
| prescribed_sst | 50% | 11472 | 5120 | 0.253 | 4.915 | 0.013 | 1.129 | 75.29 | PASS |
| prescribed_sst | 25% | 5865 | 2624 | 0.233 | 5.712 | 0.032 | 3.104 | 34.02 | Accuracy fail |
| prescribed_sst | 12.5% | 3029 | 1344 | 0.216 | 3.704 | 0.024 | 0.720 | 23.31 | Physical/numerical fail |
| prescribed_sst | 6.25% | 1611 | 704 | 0.553 | 6.719 | 0.168 | 7.306 | 19.83 | Physical/numerical fail |
| prescribed_sst | 3.125% | 902 | 384 | 2.492 | 14.012 | 0.572 | 1.011 | 13.09 | Physical/numerical fail |
| k_omega_sst | 50% | 11472 | 5120 | 0.062 | 2.318 | 0.004 | 1.560 | 179.99 | PASS |
| k_omega_sst | 25% | 5865 | 2624 | 0.025 | 0.710 | 0.004 | 0.311 | 62.62 | PASS |
| k_omega_sst | 12.5% | 3029 | 1344 | 0.178 | 11.211 | 0.040 | 1.984 | 46.42 | Physical/numerical fail |
| k_omega_sst | 6.25% | 1611 | 704 | 0.457 | 10.163 | 0.031 | 3.744 | 57.45 | Physical/numerical fail |
| k_omega_sst | 3.125% | 902 | 384 | 2.501 | 25.407 | 0.353 | 18.879 | 49.59 | Physical/numerical fail |

Acceptance requires nonlinear convergence, no temperature below the inlet by more than 1e-6 K, global mass/energy balance and final projected residual below 1e-5. Accuracy then requires <=2% pressure drop error and <=5% velocity-field, bulk rise, peak-wall rise and temperature-rise-field errors relative to 004. Every uniform case converged numerically, but low-rank scalar undershoots (about 0.0001–0.011 K) and, for some SST cases, positivity corrections prevent acceptance. Do not treat every successful workflow job as an accepted model.

## Mixed-rank follow-up

Hold temperature rank at 50%, and transported turbulence at 25%, while reducing velocity and pressure to 6.25% or 12.5%. All six pass the physical/numerical gate; only prescribed SST at 12.5% passes the accuracy gate. Raising thermal rank removes the undershoot but does not consistently reduce field error, indicating sensitivity to the flow/thermal coupling rather than simple thermal truncation alone.

| Closure | Momentum fraction | Velocity error % | Temperature rise error % | Peak wall rise error % | s | Accuracy |
|---|---:|---:|---:|---:|---:|---|
| laminar | 12.5% | 0.336 | 16.562 | 5.005 | 15.86 | Fail |
| laminar | 6.25% | 0.527 | 11.675 | 0.497 | 20.30 | Fail |
| prescribed_sst | 12.5% | 0.216 | 3.703 | 0.721 | 30.97 | PASS |
| prescribed_sst | 6.25% | 0.553 | 6.732 | 7.373 | 30.61 | Fail |
| k_omega_sst | 12.5% | 0.179 | 11.270 | 1.981 | 83.89 | Fail |
| k_omega_sst | 6.25% | 0.457 | 10.184 | 3.733 | 56.84 | Fail |

## Fastest passing configuration for each closure

| Closure | Method | Pressure drop (Pa) | Peak pin (°C) | Bulk rise (K) | Solve s |
|---|---|---:|---:|---:|---:|
| laminar | 004 full order | 1375.62 | 26.425 | 0.322082 | 70.92 |
| laminar | 007 POD (50% momentum, 50% thermal) | 1375.73 | 26.551 | 0.322083 | 74.08 |
| laminar | 006 helical, 257 planes | 1328.83 | 23.985 | 0.324272 | 251.98 |
| prescribed_sst | 004 full order | 1423.95 | 23.788 | 0.322078 | 50.25 |
| prescribed_sst | 007 POD (12.5% momentum, 50% thermal) | 1423.60 | 23.815 | 0.322080 | 30.97 |
| prescribed_sst | 006 helical, 257 planes | 1376.94 | 22.622 | 0.324269 | 193.24 |
| k_omega_sst | 004 full order | 1377.20 | 26.603 | 0.322076 | 156.58 |
| k_omega_sst | 007 POD (25% momentum, 25% thermal) | 1377.25 | 26.582 | 0.322076 | 62.62 |
| k_omega_sst | 006 helical, 257 planes | 1329.12 | 23.975 | 0.324268 | 310.51 |

The observed 004-to-POD solve-time ratios are laminar 0.96x, prescribed_sst 1.62x, k_omega_sst 2.50x. High-rank dense reduced blocks can cost more than the sparse full-order factorization; full nonlinear assembly and graph flux correction remain. The 257-plane result is a different axial discretization and is not a validated fine-grid truth for wall temperature. POD reproduces the 004 discretization, including its thermal errors. No claim of out-of-sample generalization, hyper-reduction or thermally converged CFD is made.

[Machine-readable measured summary](resultsSummary.json). Individual fields, axial section plots and residual histories: [uniform rank workflow](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49337895386) and [mixed rank workflow](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49338656039). [Regression](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49337895366): 143 tests and 6 subtests passed.


## Refined transient SST comparison

**Remote execution canceled; no numerical comparison obtained in [workflow 49369915214](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49369915214).** No measured transient accuracy or speedup is claimed until both trajectories have completed.

The new study compares exactly two physical model configurations: Cartesian 3D transported SST and global POD transported SST, both on the same refined mesh. Geometry, asymmetric 0.8 m/s inlet, water, 5% inlet turbulence intensity, 50 kW/m² pin heating and outlet conditions are unchanged from 004. Initial conditions are the same prescribed clearance-tapered velocity and turbulence fields, with initially uniform 293.15 K water. All time samples use the same backward-Euler temporal discretization and nonlinear stopping criteria.

![Common geometry and boundary conditions](../004_heated_wrapped_pin/figures/setup.svg)

The reference mesh is the measured 236-triangle section red-refined once (944 triangles) and swept through 128 physical intervals (129 stations). This requests 120,832 prisms, eight times the original 15,104. It is still a Cartesian straight-sided prism FE mesh; no helical equation approximation is used. Quality and positive Jacobian checks are enforced. Fixed transverse boundary chords mean geometric convergence and wall-resolved SST qualification are not established. The existing axial convergence studies are not a substitute for a transient spatial and temporal convergence study.

![Refined shared Cartesian mesh](figures/refinedTransientMesh.svg)

The default time increment is 0.001 s, with 64 increments over 0.064 s, approximately one flow-through time. The previous suggested 0.32 s / 0.0005 s (640 increments) is a configurable longer study, not the current measured run. Every accepted time increment is stored. The first 75% of snapshots are used to train separate global velocity, modified pressure, temperature, k and omega POD bases; the remainder is withheld. Unlike the earlier transverse modal formulation, one basis covers the entire volume. This avoids a dense modal block for each plane. The online solve restarts from the same physical initial conditions and advances independently. It does not interpolate amplitudes from the reference. Global pressure and scalar constant modes preserve the summed equations; any positivity shift is reported as a perturbation of the reduced equations.

![Conceptual global transient POD workflow](figures/transientWorkflow.svg)

### Editable Python API

`runTransient.py` exposes mesh refinement, physical time, SST flow tolerances, per-field POD fractions and training window, and full-order linear factorization reuse. The source classes `RefinedSingleHelixSettings`, `ReuseSettings`, and `GlobalPODSettings` can be imported into any implementation script. Example:

```python
from numericalResearch.meshing.refinedHelix import RefinedSingleHelixSettings
from numericalResearch.reduction.globalGalerkin import GlobalPODSettings
from numericalResearch.solvers import ReuseSettings
# In runTransient.py:
MESH = RefinedSingleHelixSettings(transverseLevels=1, axialFactor=2)
TIME = TimeSettings(dt=.001, steps=64, outputEvery=1)
POD = GlobalPODSettings(velocityFraction=.5, pressureFraction=.5,
    temperatureFraction=.75, kFraction=.5, omegaFraction=.5,
    maxModes=64, trainingFraction=.75)
REUSE = ReuseSettings(relativeTolerance=1e-8, restart=25, maxCycles=2)
```

Run `python benchmarks/007_pod_wrapped_pin/runTransient.py`. Full-order matrices use prior LU factors as GMRES preconditioners, with a fresh factorization if the independently computed residual does not meet tolerance. POD projects the original equations at each iteration and solves small dense systems. This is not hyper-reduction: nonlinear quadrature, full-order assembly and thermal mass-flux projection remain in the online cost. The output includes separate offline training and online solve costs, accepted-step histories of k, omega, eddy viscosity, pressure, temperature and mass/energy balance, complete field arrays and weighted field errors for each common physical time. No target wall-clock runtime or grid independence is assumed.

The independent [startup verification workflow](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49370428543) has passed the linear/POD and refined mesh gates. Its eight-step transient comparison is not the full 64-step study. After downloading the transient results, run `python benchmarks/007_pod_wrapped_pin/plotTransientFields.py` to generate shared-scale time-dependent cross-section contours of k, omega, temperature and axial velocity, plus spatial differences and held-out maximum field errors.

### Local restartable execution (recommended after remote cancellation)

GitHub run 49369915214 verified 120,832 prisms, 71,466 nodes, minimum quality 0.308738665 and positive Jacobians, but the runner received a shutdown signal before any completed time step was logged. The shorter run was canceled too. No reference/POD transient accuracy or runtime claim is justified.

From repository root, install the editable package and run:

```bash
python -m pip install -e ".[dev,amg]"
python -u benchmarks/007_pod_wrapped_pin/runLocalTransient.py
```

Edit the settings at the top of runLocalTransient.py. Defaults preserve the 120,832-cell mesh, 64 time increments at 1 ms and the original SST conditions. The local default is block-Schur GMRES for momentum/pressure, with ILU-GMRES for scalar transport. The velocity ILU and sparse approximate pressure Schur complement are independently preconditioned; pressure ILU is the initial default, and pressureMethod="amg" is optional. Warm starts reuse the preceding accepted linear solution. Original-system residual and physical acceptance gates are unchanged. Choose ReuseSettings(method="ilu-gmres", warmStart=False, console=True, restart=50, maxCycles=12) for the prior iterative baseline, or method="lu" for direct LU. The default output is localSchurTransientResults, separate from existing localTransientResults. No full-refined-mesh speedup has been measured. The local script prints iteration residuals and writes progress.csv, history.json, and individual atomic step checkpoints. Restart the same command with identical settings to resume, or use a different OUTPUT when changing settings. Rejected or nonconverged states are not silently accepted. The reference is required to pass the physical gate before POD training.

The script exports localSchurTransientResults_summary.zip (settings, summaries, histories, errors, logs and plots) even after a Python exception or Ctrl-C. Set EXPORT_RAW=True or call export(OUTPUT, raw=True) to include the raw NPZ fields and checkpoints for independent postprocessing. SAVE_COMPATIBLE_FIELDS controls creation of the combined fields.npz archives and contour plots; these require additional memory/disk. The local comparison and new iterative backend have not been executed end-to-end on the full mesh. On a limited-memory machine, reduce THREADS or disable combined-field export before changing the mesh.

On an interrupted write, temporary checkpoint files are ignored on restart. If a reduced run fails after producing common time samples, `partialErrors.json` is exported when possible. These partial errors are diagnostic, not acceptance of a rejected solution. The full raw archive may be large; send the summary ZIP first.

### Compare linear backends without a full transient

`python -u benchmarks/007_pod_wrapped_pin/compareMomentumSolvers.py` assembles
one actual momentum matrix and runs monolithic ILU, block Schur with pressure
ILU, and block Schur with pressure AMG against the identical matrix and
boundary data. Set CHECKPOINT to an accepted NPZ (e.g. the previous local
run's step000001.npz) to test the second physical step. The report contains
assembly time, original-system residuals, iteration counts, preconditioner
setup and solve times, and relative solution differences. Cold-start
measurements exclude reuse across Picard iterations. The full local run
also persists linearDiagnostics.json after each step or failed solve.
The thermal graph's auxiliary flux projection still uses its existing solver.

### Accelerated nonlinear iteration

The local script now uses a separate localAcceleratedTransientResults output.
Its FLOW settings enable limited-memory safeguarded Anderson acceleration,
inexact startup linear solves, and a previous-state temporal predictor.
The latter uses the prior two accepted checkpoints on restart. The
original physical timestep and mesh, nonlinear tolerance, final linear
tolerance and physical gates are unchanged. Per-field nonlinear updates
are written to progress.csv, and nonlinearDiagnostics.json and history.json
report strict/inexact evaluations and accepted/rejected Anderson trials.
For baseline behavior set the three policy enabled flags to False and choose
a separate OUTPUT. The general solver defaults are unchanged. POD uses the
original nonlinear iteration (no Anderson/inexact solves).

Run `python -u benchmarks/007_pod_wrapped_pin/compareNonlinearSolvers.py` for a two-step comparison on the original smaller wrapped-pin mesh using identical Schur settings. It reports field differences and physical metrics against baseline, nonlinear map evaluations, linear iterations and wall time.

CPU assembly comparison: install `pip install -e '.[compiled,amg]'` and run `python -u benchmarks/007_pod_wrapped_pin/compareAssembly.py`. Compares reference COO, cached CSR and compiled CPU kernels at 1/2/4 threads, with identical assembled matrices and two physical timesteps for the reference and compiled case. First-call (JIT or cache load if needed) and warm assembly times are reported separately.


### Local Mac / shared-memory CPU execution

Install the optional compiled CPU dependencies in the activated environment:

```bash
python -m pip install -e '.[compiled,amg]'
python -u benchmarks/007_pod_wrapped_pin/runLocalTransient.py
```

The local script selects ExecutionSettings.macOS(assemblyThreads=4,
blasThreads=4), with cached CSR assembly and compiled FP64 element
integration. It retains the Schur ILU pressure backend, strict final
linear tolerance, Anderson settings, mesh and timestep. The new
localCPUTransientResults folder is independent of previous checkpoints.
Execution settings are part of the restart manifest. execution.json and
per-step executionDiagnostics.json record machine, thread pools, Numba
threading layer and peak process RSS; assemblyDiagnostics.json records
per-operation timings and persistent plan storage. Peak RSS is cumulative
for the current process, not per-step memory. The first step includes JIT
compilation; subsequent steps use compiled kernels.

For hardware sensitivity, THREADS in compareAssembly.py defaults to 1,2,4,6,10 where the allocation permits. BLAS is fixed at one thread for these assembly comparisons, including macOS Accelerate. The comparison defaults to the original
smaller mesh; use MESH=B["MESH"] for the refined case, and set
TRANSIENT_STEPS=0 to limit it to captured momentum assembly. The script
reports cold vs warm assembly, field errors, and timings. Run the reference
and optimized settings with different output directories.

For a single Azure CPU node edit EXECUTION to
ExecutionSettings.sharedMemory(assemblyThreads=16,blasThreads=1) and
request one Slurm task with 16 CPUs per task. No distributed MPI or GPU
backend is implemented. A multi-rank launch is explicitly rejected.

`python -u benchmarks/007_pod_wrapped_pin/checkLocalCPU.py` exercises the actual local script's full-order two-step checkpoint and restart workflow on the coarse mesh. It does not train or validate POD.


### Nested SST convergence

The local Mac script selects nested turbulence iteration, with up to ten
SST map evaluations per momentum solve, inner tolerance 5e-4, safeguarded
inner Anderson depth 4, and positivity-preserving temporal prediction.
Momentum forcing is based on velocity/pressure updates; SST linear solves
remain strict. The final state must pass the original coupled fixed-point
gate at strict linear tolerance. The new output directory is
localNestedTransientResults. Existing checkpoint directories are preserved;
do not overwrite their manifests to mix algorithms.

```bash
python -u benchmarks/007_pod_wrapped_pin/compareNestedTurbulence.py
python -u benchmarks/007_pod_wrapped_pin/compareMomentumSensitivity.py
python -u benchmarks/007_pod_wrapped_pin/runLocalTransient.py
```

The first comparison defaults to the original smaller mesh, three timesteps,
and compares the prior local nonlinear algorithm, nested Picard and nested
Anderson. For a matched comparison of a difficult refined timestep, set
MESH=B["MESH"], STEPS=1, CHECKPOINT to the accepted step000001.npz and
PREVIOUS_CHECKPOINT to step000000.npz in localCPUTransientResults/cartesian.
Each method uses exactly the same physical old-time state and predictor
history. The second comparison defaults to the refined mesh, comparing Schur ILU and AMG at GMRES restarts 50, 100, 150, with an equal 600-iteration budget. It captures three successive actual momentum matrices from a strict Picard trajectory once, then replays the same changing systems for every configuration. Set CHECKPOINT to use the same difficult timestep. The first solve has a cold preconditioner and a common physical initial guess; subsequent solves reuse the factors and accepted linear solutions. The report includes per-system iterations, residuals, setup/Krylov time, warm/cold elapsed time and field agreement. CAPTURE_COUNT controls memory and capture cost. This is a linear replay, not an end-to-end transient speed prediction. The local script retains ILU/restart 50 pending refined-mesh sensitivity.

### Conservation-aware restart and bounded retry

Benchmark 007 enables the original 1e-6 mass threshold inside nonlinear convergence. The actual returned candidate and strict original map must both pass. A failed full-order step is retried once from its unchanged accepted old-time state, disabling inexact solves, prediction, Anderson and nesting, allowing twice the nonlinear iteration budget and rebuilding factors. No acceptance limits or timestep changes. Rejected diagnostic states are saved only as failedStep.npz/json, not numbered checkpoints. POD failures are not retried with the full-order backend.

For the CPU run that stopped at step 23, execute `python -u benchmarks/007_pod_wrapped_pin/recoverLocalTransient.py`. This imports only the contiguous accepted prefix (expected steps 0–22) into localConservativeRecoveryTransientResults, records source settings and validates mesh, physical timestep, original discretization/tolerances and acceptance. The old directory is unchanged. Repeat the same command to resume. To start from scratch use runLocalTransient.py (localConservativeTransientResults). Imported timings are not an independent performance benchmark.
