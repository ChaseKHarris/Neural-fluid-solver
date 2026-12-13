# Numerical research toolkit: verification, model reduction and computational performance

> Historical findings through the original V0.61 / operator-consolidation phase. This report records earlier research, not the present physical solver API. See the [research index](README.md) for later work and the [active project documentation](../README.md) for current capabilities.

**Research progress report | 13 December 2026 | Development through V0.61**

**Status:** Internal research synthesis published as repository documentation; not a peer-reviewed paper, a validated CFD product, or a qualification report. This report describes independent numerical and structural benchmarks and earlier exploratory scientific-computing results. Its conclusions concern the tested problems only.

[Repository overview](../README.md) · [Architecture](../archive/documentation/architecture.md) · [Provenance](../archive/documentation/provenance.md) · [Historical plotting notebook](notebooks/04HistoricalVerification.ipynb)

## Abstract

This research investigates whether mathematical compression, machine learning and efficient conventional numerical algorithms can reduce the cost of engineering simulation without unacceptable loss of accuracy. Early studies considered reduced representations of scalar transport, structural response and nonlinear time histories. Their principal limitation was the mismatch between good average-field agreement and poor prediction of fluctuating quantities. Subsequent work therefore emphasized conservation, independently recomputed equation residuals, full-system correction and comparison with strong conventional numerical baselines.

For a manufactured symmetric positive definite system of 65,025 unknowns, Galerkin multigrid reduced median conjugate-gradient iterations from 807 to 7 and solve time from 719.76 to 23.53 ms (30.6×). A reused sparse direct factorization was faster still (13.94 ms). Learned low-dimensional warm starts did not improve the strongest multigrid baseline. A manufactured three-dimensional steady Stokes case demonstrated approximately second-order spatial convergence, with velocity and pressure errors of 0.0542% and 0.2718% on a 262,144-cell grid. Matrix-free stencil multigrid improved pressure-solve time by 1.44–1.56× relative to an otherwise equivalent assembled hierarchy at that resolution, while reducing stored hierarchy arrays by 30.9%. Conversely, on a separate slender cylindrical scalar Poisson problem, conventional geometric multigrid reduced iterations but increased solve time by 2.58× for the largest manufactured case. Independent dry-beam verification also demonstrated accurate static, modal and transient linear mechanical response.

The principal conclusion is that mathematical correctness, physical fidelity, compression ratio and measured runtime are distinct criteria. Efficient conventional algorithms are the most strongly supported result to date. Pure learned prediction and application-specific physical reductions remain unvalidated.

## 1. Research questions and assessment philosophy

The study asks four questions:

1. Can fewer coordinates represent a high-dimensional numerical state without losing important outputs?
2. Can a reduced representation accelerate a conventional solver while retaining the accuracy of its discrete equations?
3. Can more efficient implementations reduce runtime and memory without modifying those equations?
4. Can the associated independent structural calculations be verified against analytical solutions?

The initial hypothesis was that learned local representations could replace substantial portions of a fine numerical calculation. The evidence led to a narrower hypothesis: numerical acceleration is credible when accuracy is measured on the original system and independently verified. A small latent state is not itself evidence of fast execution, accurate future evolution, or validated physical behavior.

### 1.1 Evidence categories

| Evidence class | Meaning |
|---|---|
| **Archived verification** | Source and numerical results are present in the repository, with documented reference and acceptance criteria. |
| **Earlier exploratory finding** | Result was reported during development; original source/data may not be included in the current repository. Useful for understanding decisions, not a reproducible validation claim. |
| **External literature** | Published or documented work by others; not a result reproduced by this project. |
| **Unresolved** | Proposed or discussed work without demonstrated equivalent-accuracy performance or physical validation. |

Verification asks whether a mathematical model is solved correctly. Validation asks whether the model represents the physical phenomenon adequately [1, 2]. Manufactured solutions address the former; they do not substitute for the latter.

### 1.2 Measures of success

For a linear system $A x=b$, the relative residual is

$$
r=\frac{\|Ax-b\|_2}{\|b\|_2}.
$$

When an exact solution is available, the relative solution error is measured separately. A small residual need not imply a small error for an ill-conditioned system. Pressure fields with a nullspace are compared in a common zero-mean gauge. Spatial convergence is estimated from the change in error with mesh spacing; time convergence, modal truncation and conservation require separate checks.

All timing comparisons in this report are within a benchmark, not between unrelated physical models. Unless explicitly stated, values are historical single-CPU measurements with setup excluded. Memory figures are numerical array storage, not process peak resident memory. No comparison is a measured speedup over a commercial CFD solver.

For unsteady fields, mean, fluctuation RMS, frequency content and temporal or spatial agreement are different metrics. A favorable mean can coexist with large errors in all of the fluctuation measures.

## 2. Development history and benchmark inventory

| Development stage | Independent problem or method | Main outcome | Evidence |
|---|---|---|---|
| Early V0.01–0.43 | Scalar diffusion/transport, elementary linear fluid verification, dry structural response and mathematical dynamical systems | Reduced representations can be effective in simple problems; nonlinear evolution is substantially harder than reconstruction. | Exploratory; dry structural subset archived |
| V0.44–0.48 | Separate heated backward-facing-step pilot and reduced representations of its snapshots | Average outputs did not establish transient fidelity; reference was neither converged nor physically validated. | Exploratory |
| V0.49–0.52 | Independent nonlinear solid thermal systems, conservation, spatial/rank refinement studies | Conservation and target-oriented approximation matter; larger models and richer datasets do not automatically resolve prediction error. | Exploratory |
| V0.53–0.54 | Manufactured sparse algebra systems, reduced initial guesses and multigrid | Conventional multigrid and reused sparse direct factorization substantially outperformed simple CG. | V0.54 archived |
| V0.56 | Static condensation of an independent sparse system | Fewer global unknowns did not guarantee faster solution; matrix fill-in and recovery cost mattered. | Exploratory |
| V0.57 | Manufactured steady 3D Stokes flow, cubic domain | Second-order convergence; compatible discrete continuity; fast separable direct solution. | Archived |
| V0.58–0.59 | Cubic pressure-equation multigrid and matrix-free comparison | Strong iteration scaling; memory reduction and measured runtime improvement from matrix-free operators. | Archived |
| V0.60–0.61 | Slender circular-cylinder scalar Poisson equation | Second-order convergence, substantial matrix storage reduction, but no multigrid speedup. | Archived |
| Repository consolidation | Maintained Python API, notebooks, regression suite and historical source | Reproducible development foundation, not an integrated production fluid solver. | Archived |

The inventory groups early exploratory iterations rather than presenting an unsupported result for every version number. The archive preserves seven selected versions: V0.25, V0.54 and V0.57–0.61.

## 3. Model reduction and scientific machine learning: exploratory results

### 3.1 Representing a state is not the same as predicting it

Proper orthogonal decomposition (POD), autoencoders, linear reduced dynamics, nonlinear recurrent models and Fourier-based representations were examined during exploratory development. Projection-based model reduction is an established framework [3]; a reduced basis built from snapshots is not necessarily a closed dynamical system.

The recurring observations were:

- Smooth, low-dimensional scalar fields can be compressed effectively.
- A nonlinear representation can improve some reconstruction metrics, but its training and decoding have costs.
- A small instantaneous reconstruction error does not establish stable or accurate multistep prediction.
- The retained coordinates, training distribution and time evolution need separate assessment.
- Local bases reduce storage relative to global dense bases, but independent local reconstructions do not by themselves establish physically consistent interaction or conservation.
- Reconstruction on withheld snapshots is a weaker test than prediction on independent time histories.
- Statistical agreement is not waveform agreement; a model can reproduce a mean or spectrum while failing to track a realization.
- Increasing model complexity is not justified unless an improvement is demonstrated on a fixed, independent reference.

### 3.2 Negative result from the independent heated-step pilot

A three-dimensional heated backward-facing-step experiment was used as a separate exploratory fluid benchmark. It included 145 snapshots from one numerical trajectory and employed approximate flow modeling. Mesh sensitivity and sampling-window sensitivity were substantial; consequently, it was not a mesh-converged turbulence reference. The finest two tested meshes changed the reported mean heat flux by approximately 38% and the cooling fluctuation RMS by approximately 229%. No comparison to independently measured flow or thermal data was completed.

In one V0.45 reduced-model experiment, the reported held-out rollout errors were:

| Quantity | Relative error |
|---|---:|
| Mean wall heat transfer | 1.50% |
| Velocity field | 11.69% |
| Temperature field | 18.78% |
| Cooling fluctuation RMS | 57.59% |
| Temperature fluctuation waveform | 96.65% |

*Source: prior exploratory development results, not an archived or independently rerun experiment in the present repository. Values describe agreement with the nonconverged pilot only; they are not physical prediction errors relative to experiment.*

This is a particularly important failure: the favorable mean heat-transfer error would have been misleading as a sole acceptance criterion. The numerical reference and learned predictor were both insufficient for a claim of accurate transient physical prediction.

Subsequent exploratory reconstruction studies showed that weighting an output of interest and retaining additional coordinates could reduce the measured reconstruction error. However, no equivalent dynamic validation was established. Spatial refinement and increasing the retained rank improved reconstruction in many trials; neither established that the original reference was accurate. The acquisition of large external training datasets was also limited by the download and execution environment. No downloaded independent turbulence dataset was successfully used for a validated comparison.

### 3.3 Independent solid thermal experiments

Separate solid thermal systems were used to investigate reduced dynamics, nonlinearities and energy conservation. Some models achieved small in-distribution errors but degraded under changed inputs or initial conditions. Adding a physics residual did not consistently improve prediction: the quality of the underlying approximation mattered. Conservative numerical experiments reduced energy-balance errors, but conservation alone did not guarantee accurate local fields.

These solid-only results cannot establish fluid or turbulent physical fidelity. They motivated a general emphasis on independent validation, conservation diagnostics and accuracy at equal computational cost.

### 3.4 Static condensation and iterative correction

Earlier independent algebraic studies demonstrated that a reduced initial estimate could be corrected to the full-system tolerance by an iterative solve. Some warm starts helped weak conventional preconditioners but added enough overhead to lose against better baselines.

In the V0.56 exploratory condensation study, a 65,025-unknown system was reduced to 7,425 interface unknowns (88.6% fewer globally solved unknowns). Reported matrix nonzeros increased from 324,105 to 716,625. The condensed iterative solve was faster than the corresponding full-system iterative solve in that test, but reused full sparse LU remained faster than reused condensed LU. Some interface-converged cases did not satisfy the requested full-system residual tolerance. Truncated local approximations required correction and did not provide a consistent net speedup.

This is not an archived benchmark in the current repository. Its engineering conclusion is that dimension, fill-in, setup, local recovery and full residual must all be evaluated. A smaller algebraic system is not necessarily a cheaper system.

## 4. Archived multilevel algebra benchmark (V0.54)

### 4.1 Problem and method

The independent problem is a structured symmetric positive definite matrix with a varying diagonal term and manufactured exact solution vectors. It uses 3,969, 16,129 and 65,025 unknowns. At each size, 256 training vectors were generated for reduced initial guesses. These are independent algebraic samples, not time-dependent fluid trajectories.

Nine methods were evaluated: Jacobi-preconditioned conjugate gradient (CG), multigrid-preconditioned CG, reused sparse LU, and three reduced-basis initial guesses combined with each iterative preconditioner. The reduced bases were global rank 128 or 16 local blocks totaling 128 or 512 coordinates. A symmetric Galerkin hierarchy was used for multigrid. The full iterative system was solved to a requested relative tolerance of $10^{-8}$.

In-range and shifted distributions were tested. The two smaller problems used six independent cases per distribution, two timing repetitions each; the largest used two cases per distribution and one timing due to runtime limitations. All 252 recorded comparisons met the audited residual criterion (1% rounding margin).

### 4.2 Results

**In-range manufactured vectors.** Times include the reduced warm start when used, but exclude setup.

| Unknowns | Jacobi CG iterations | Jacobi CG (ms) | MG CG iterations | MG CG (ms) | MG speedup |
|---:|---:|---:|---:|---:|---:|
| 3,969 | 221 | 8.61 | 7 | 2.26 | 3.81× |
| 16,129 | 425.5 | 94.24 | 7 | 6.08 | 15.51× |
| 65,025 | 807 | 719.76 | 7 | 23.53 | 30.59× |

| Method at 65,025 unknowns | Median iterations | Median time (ms) |
|---|---:|---:|
| Jacobi CG | 807 | 719.76 |
| MG CG | 7 | 23.53 |
| Reused sparse LU | Direct | **13.94** |
| Global rank 128 + MG CG | 6 | 39.42 |
| Local rank 128 + MG CG | 6 | 33.06 |
| Local rank 512 + MG CG | 6 | 39.98 |

The largest in-range multigrid setup was 16.23 ms; sparse LU setup was 286.90 ms. Global rank-128 basis setup was approximately 770 ms, excluding training-vector generation. Thus repeated-RHS economics and one-off solves must be distinguished. The shifted distribution also favored the conventional methods; there is no consistent advantage of the reduced warm start over the strongest baseline.

**Conclusion:** multigrid produced nearly constant iterations over the tested sizes. Adding reduced coordinates reduced some iteration counts but did not make multigrid faster. Sparse LU provided the lowest online time for this fixed matrix, at the cost of more expensive setup. The small largest-grid sample limits statistical confidence. No physical mesh-convergence or CFD claim follows.

**Source:** [benchmark and methodology](../archive/v054_multilevel/README.md), [summary data](../archive/v054_multilevel/summary.csv), [setup data](../archive/v054_multilevel/setup.csv).

## 5. Archived three-dimensional Stokes verification (V0.57)

### 5.1 Problem definition

The independent manufactured flow is steady, incompressible Stokes flow in a unit cube with impermeable, free-slip walls and constant nondimensional viscosity. It has three nonzero analytical velocity components and a prescribed analytical pressure field. Forcing is manufactured consistently with the continuum equations. Compatible staggered discrete gradient and divergence operators are employed. The pressure gauge is zero mean. This test does not include nonlinear advection, turbulence or thermal transport.

The same fine-grid pressure equations are solved using unpreconditioned CG or a direct discrete cosine transform (DCT). Both recover velocity using the same transform-based diffusion inverse. Mesh sizes are $16^3$, $32^3$ and $64^3$.

### 5.2 Mesh and solver verification

| Cells | Velocity relative error (%) | Pressure relative error (%) | CG pressure iterations |
|---:|---:|---:|---:|
| 4,096 | 0.87626 | 4.42299 | 27 |
| 32,768 | 0.21728 | 1.09090 | 55 |
| 262,144 | 0.05421 | 0.27181 | 109 |

The approximately fourfold reduction in errors per mesh doubling demonstrates near-second-order spatial convergence. The largest-grid CG pressure residual was $8.53\times10^{-11}$; DCT residual was $1.74\times10^{-14}$. RMS divergence was $3.47\times10^{-12}$ for CG and $1.73\times10^{-14}$ for DCT in the benchmark's nondimensional units.

| Cells | CG pressure (ms) | DCT pressure (ms) | CG pressure + velocity (ms) | DCT pressure + velocity (ms) |
|---:|---:|---:|---:|---:|
| 4,096 | 0.956 | 0.107 | 1.528 | 0.781 |
| 32,768 | 10.943 | 0.773 | 14.085 | 3.418 |
| 262,144 | 213.012 | 6.201 | 234.377 | 25.863 |

The largest-grid DCT pressure solve was 34.4× faster than CG, but the combined pressure and velocity solve was only 9.1× faster. The direct method depends on separability and boundary conditions in this simple domain; it is not a general-purpose replacement for an iterative solver on arbitrary meshes.

**Conclusion:** the discretization, pressure solution and velocity recovery are numerically verified for the manufactured linear problem. This is not physical validation of a nonlinear flow model.

**Source:** [method and code](../archive/v057_stokes_verification/README.md), [results](../archive/v057_stokes_verification/results.csv).

## 6. Cubic multigrid and matrix-free benchmarks (V0.58–0.59)

### 6.1 V0.58: assembled Galerkin hierarchy

The V0.57 problem was extended with a geometric Galerkin multigrid preconditioner, a Jacobi preconditioner and a second random discrete pressure right-hand side. The latter is an algebraic robustness test, not a turbulent pressure realization. All 24 combinations met the independently recomputed pressure residual and discrete-solution agreement criteria. All manufactured-flow cases met the divergence criterion.

For the manufactured case, multigrid required 10 iterations at each of the three mesh sizes, whereas CG increased from 27 to 109. Jacobi CG required 97, 195 and 392 iterations. This illustrates that even conventional diagonal preconditioning can be detrimental for a particular right-hand side.

| Largest grid, 262,144 cells | CG (ms) | Jacobi CG (ms) | Galerkin MG CG (ms) | DCT (ms) |
|---|---:|---:|---:|---:|
| Manufactured Stokes pressure | 264.57 | 924.56 | 226.28 | 5.89 |
| Random discrete pressure | 767.67 | 948.35 | 260.57 | 5.74 |

Multigrid was 1.17× and 2.95× faster than unpreconditioned CG for the two right-hand sides respectively. Hierarchy construction was 365 ms at the largest grid; stored sparse operator nonzeros totaled 2.58 times the original matrix nonzeros. Iteration reductions were more impressive than runtime improvements.

### 6.2 V0.59: paired matrix-free comparison

Two implementations of the same rediscretized Neumann hierarchy were compared: stored CSR matrices and a compiled stencil evaluation. Both used the same transfers, smoothing rules and direct coarse solve. This is a within-version comparison; V0.59 differs mathematically from the Galerkin hierarchy in V0.58. Transfers and diagonal vectors remain stored.

All 24 solver comparisons passed. Operator action agreement was within $10^{-14}$ relative, the paired V-cycle agreement within $10^{-12}$, and the full residual was below $2\times10^{-10}$. Compilation was excluded from the timing.

| Cells | Assembled MG (ms) | Matrix-free MG (ms) | Paired speedup |
|---:|---:|---:|---:|
| 4,096 | 2.79 | 2.35 | 1.19× |
| 32,768 | 17.07 | 12.30 | 1.39× |
| 262,144 | 169.26 | 117.21 | 1.44× |

*Manufactured pressure case; medians of three warmed timings.*

| Largest-grid method | Manufactured pressure (ms) | Random discrete pressure (ms) |
|---|---:|---:|
| CG | 211.93 | 692.69 |
| Assembled MG | 169.26 | 156.56 |
| Matrix-free MG | 117.21 | 100.59 |
| DCT | 6.25 | 5.81 |

Matrix-free MG achieved 1.81× and 6.89× speedup versus CG, respectively. Against the paired assembled multigrid baseline, the improvements were 1.44× and 1.56×. Both multigrid variants had identical iteration counts for the corresponding case (12 and 11).

| Stored hierarchy arrays, largest grid | MiB |
|---|---:|
| Assembled | 80.25 |
| Matrix-free | 55.49 |

The measured storage reduction was 30.86%; remaining transfers and diagonal arrays dominate storage. These figures exclude temporary arrays, object overhead and total process memory. Matrix-free setup decreased from 89.14 to 62.76 ms in the archived table, excluding compilation and shared reference verification.

**Conclusion:** matrix-free evaluation improved the cost per iteration without changing the tested discrete pressure problem. It did not make multigrid faster than the geometry-specific direct transform. The result is consistent with published matrix-free numerical research [4], but its measured ratios are specific to this hardware, hierarchy and problem.

**Sources:** V0.58 [method](../archive/v058_pressure_multigrid/README.md), [results](../archive/v058_pressure_multigrid/results.csv), [setup](../archive/v058_pressure_multigrid/setup.csv); V0.59 [method](../archive/v059_matrix_free/README.md), [results](../archive/v059_matrix_free/results.csv), [setup](../archive/v059_matrix_free/setup.csv).

## 7. Independent cylindrical scalar Poisson verification (V0.60–0.61)

### 7.1 Problem

A scalar manufactured elliptic problem was defined in a straight circular cylinder of nondimensional radius 1 and length 20 (length/diameter = 10). The scalar vanishes at the curved wall and the two ends, wraps periodically in the angular coordinate and has zero radial face area at the axis. Independent radial, angular and axial discretizations were refined together. The test evaluates numerical geometry and linear algebra only; it is not a calculation of motion or heat transport in a cylinder.

### 7.2 V0.60: assembled and matrix-free CG

| Grid (radial × angular × axial) | Unknowns | Weighted relative error (%) | Iterations | Assembled (ms) | Matrix-free (ms) |
|---|---:|---:|---:|---:|---:|
| 8 × 16 × 32 | 4,096 | 0.7098 | 94 | 3.58 | 6.50 |
| 16 × 32 × 64 | 32,768 | 0.1778 | 199 | 87.76 | 117.10 |
| 24 × 48 × 96 | 110,592 | 0.0791 | 305 | 405.80 | 431.91 |

Both formulations solved the same equations with Jacobi CG. Observed convergence order was approximately 2.00. All six comparisons passed residual, operator agreement and solution-agreement checks. Largest-grid operator storage decreased from 9.15 MiB to 0.84 MiB, a reduction of approximately 90.8%. The matrix-free run remained about 6.4% slower. Wrapper construction time is not a complete setup-cost comparison.

**Conclusion:** matrix-free storage savings do not guarantee faster execution. Geometry and implementation affect performance.

### 7.3 V0.61: conventional Galerkin multigrid

The same discrete scalar system was used with a uniformly coarsened Galerkin hierarchy and a direct coarse solve. A second seeded random discrete solution supplied an algebraic right-hand side. All 12 comparisons met residual and solution-agreement assertions.

| Cells | Jacobi CG iterations | MG CG iterations | Jacobi CG (ms) | MG CG (ms) | MG/CG time |
|---:|---:|---:|---:|---:|---:|
| 4,096 | 94 | 35 | 3.50 | 9.11 | 2.60× |
| 32,768 | 199 | 63 | 104.27 | 221.00 | 2.12× |
| 110,592 | 305 | 92 | 421.95 | 1,088.98 | 2.58× |

At 110,592 unknowns, the random discrete case required 405 iterations for Jacobi CG and 111 for MG CG (72.6% reduction), but runtime increased from 531.91 to 1,223.04 ms. The largest hierarchy stored 46.17 MiB versus 9.15 MiB for the assembled matrix; extra hierarchy setup was 196 ms.

The worst relative residual was $9.86\times10^{-11}$; the largest relative discrete discrepancy was $1.02\times10^{-8}$. The manufactured continuum error was unchanged from V0.60.

**Conclusion:** uniform geometric multigrid was numerically correct but not computationally advantageous on this benchmark. Unlike the cube, its iteration count grew with refinement. Neither lower iteration count nor geometrical elongation alone establishes a faster solution algorithm. No alternative anisotropic hierarchy or AMG performance is established.

**Sources:** V0.60 [method](../archive/v060_cylinder_verification/README.md), [results](../archive/v060_cylinder_verification/results.csv); V0.61 [method](../archive/v061_cylinder_multigrid/README.md), [results](../archive/v061_cylinder_multigrid/results.csv), [setup](../archive/v061_cylinder_multigrid/setup.csv).

## 8. Independent structural mechanics (V0.25 and maintained API)

### 8.1 Problem definition and capabilities

Uniform, solid rectangular linear-elastic Euler–Bernoulli laboratory beams were evaluated with cantilever, pinned-pinned and clamped-clamped supports. The finite-element implementation uses consistent mass and small-deflection bending. Tests include static point loading, frequency extraction, prescribed mechanical force histories, exact modal integration for piecewise-linear loading, and Newmark average acceleration [5]. Energy and work diagnostics are for the retained modal system. No fluid loads, thermal coupling, contact, nonlinear deformation, axial effects or shear deformation are implemented in this module.

### 8.2 Results

| Archived verification measure | Relative/normalized error |
|---|---:|
| Cantilever static displacement | $8.75\times10^{-11}$ |
| Pinned-pinned static displacement | $3.32\times10^{-12}$ |
| Clamped-clamped static displacement | $1.57\times10^{-12}$ |
| Cantilever first three frequencies | $2.51\times10^{-6}$ |
| Pinned-pinned first three frequencies | $5.21\times10^{-6}$ |
| Clamped-clamped first three frequencies | $9.65\times10^{-6}$ |
| Step response displacement against continuum | $6.82\times10^{-7}$ |
| Step response velocity against continuum | $1.65\times10^{-4}$ |
| Exact linear, finest sampled history: modal displacement | $1.85\times10^{-6}$ |
| Newmark, finest sampled history: modal displacement | $4.00\times10^{-4}$ |
| Newmark, finest sampled history: modal velocity | $1.08\times10^{-3}$ |
| Damped normalized energy-balance residual | $1.21\times10^{-4}$ |

All 15 archived static/modal/step measures and 19 archived force-history measures met their recorded thresholds. Initial conditions, equilibrium, support constraints, time-history handling and nonnegative dissipated-energy increments were checked.

**Conclusions:** classical linear beam mechanics is well verified within these idealized cases. Exact integration of the interpolated load is not exact integration of an unknown physical load; sampling, modal truncation and structural assumptions remain separate error sources. The Newmark method introduces time-discretization error even when stable. Energy diagnostics include quadrature effects. These results provide no evidence for coupled or nonlinear structural response.

**Sources:** [archive](../archive/v025DryBeam/README.md), [verification data](../archive/v025DryBeam/results/verification.csv), [history verification data](../archive/v025DryBeam/results/history_verification.csv), [maintained beam notebook](notebooks/02DryBeam.ipynb).

## 9. Consolidated findings and engineering interpretation

| Finding | Strength of evidence | Interpretation |
|---|---|---|
| Strong conventional baselines matter | Archived | Multigrid and reused LU can outperform reduced warm starts; weak CG alone overstates the incremental benefit. |
| Multigrid can deliver favorable iteration scaling | Archived | Verified in the algebraic and cubic examples; not universal. |
| Iteration count is not runtime | Archived | Cylindrical MG and learned warm starts illustrate the counterexample. |
| Matrix-free operators can reduce storage | Archived | Approximately 31% hierarchy reduction in the cube and 91% operator reduction in the scalar cylinder; different memory accounting scopes. |
| Matrix-free operations are not automatically faster | Archived | Faster in the paired cubic hierarchy; slower in the separate cylindrical CG test. |
| Separable direct solutions can dominate | Archived | DCT excels on the cube; reusable LU excels in the fixed SPD example. Generality and setup are limited. |
| Equivalent-discrete-equation acceleration avoids added modeling error | Archived | Residual and solution agreement were independently checked; discretization error remains. |
| Global unknown count is a poor standalone cost metric | Exploratory | Static condensation can increase fill-in; reduced initial guesses and decoder operations incur overhead. |
| Compression is not validated prediction | Exploratory | Static reconstruction and accurate future evolution are different tests. |
| Target metrics matter | Exploratory | Average thermal agreement did not establish fluctuation agreement in the independent pilot. |
| Conservation is necessary but not sufficient | Exploratory | Better balance diagnostics alone cannot establish local accuracy. |
| Model complexity requires a measurable benefit | Archived and exploratory | Extra reduced coordinates or learned models did not consistently improve strongest baselines. |
| Dry structural mechanics can be verified separately | Archived | Linear static, modal and transient tests pass recorded thresholds; no coupled-model claim. |
| Reference quality controls the strength of conclusions | Archived and exploratory | Analytical manufactured references are reliable for verification; nonconverged numerical pilots are not physical truth. |
| Physical fidelity and numerical convergence are distinct | Established methodology [1, 2] | Neither small solver residual nor second-order convergence validates the governing physical assumptions. |

Amdahl's law [6] is a useful check on any isolated optimization. If a fraction $f$ of total runtime is accelerated by a factor $s$, the ideal overall gain is

$$
S=\frac{1}{(1-f)+f/s}.
$$

For example, accelerating an operation by 20× when it accounts for 60% of runtime produces only 2.33× ideal total speedup, before added overhead. Consequently, reports should state whether they time the pressure solve, a full iteration, a full simulation, setup, training or amortized repeated use.

## 10. Relation to published work and established software

The study is consistent with general research on projection-based reduction [3], matrix-free numerical implementation [4] and verification using manufactured solutions [1]. Kochkov et al. [7] reported 40–80× computational improvements in their published two-dimensional turbulence experiments with learned approximations embedded in conventional numerical methods. Those results are external evidence, not a speedup reproduced here. They cannot establish three-dimensional thermal or turbulent fidelity for this toolkit.

PETSc documents mature iterative solvers and geometric/algebraic multigrid options [8]. HYPRE and commercial solver documentation provide additional context for established numerical baselines. The Ansys Fluent theory guide describes pressure–velocity solution strategies; its published cavity verification case is separate from the manufactured Stokes cube in this study [9, 10]. NASA's Turbulence Modeling Resource supplies external verification and validation datasets [2].

The following limitations are material:

- No actual Fluent, MOOSE or OpenFOAM comparison has been executed.
- Earlier retrieval/installation attempts encountered environmental network or dependency limitations.
- Commercial or open-source software documentation is not an executed reference run.
- No algebraic multigrid benchmark has been run in this project.
- No verified full nonlinear transient fluid/thermal solver, validated turbulence model, or validated local fluctuation predictor is contained in the repository.
- Conventional spatial averaging does not directly resolve pointwise turbulent structures; no equivalence to resolved turbulence has been established.

## 11. Implementation and reproducibility at the original report date

| Component | Current maturity |
|---|---|
| Maintained scalar rectangular Poisson API | Implemented; CG/direct example and regression tests |
| Maintained algebraic POD API | Implemented; reconstruction notebook and tests |
| Maintained dry linear beam API | Implemented; static, modal and transient regression tests |
| Cubic Stokes and multigrid | Standalone archived verification scripts and data |
| Cylindrical scalar discretization and multigrid | Standalone archived verification scripts and data |
| General physical validation | Outstanding |
| Large independent training datasets | Not included |
| Application-specific integrated models | Not included |

Install and run the maintained examples:

```bash
python -m pip install -e ".[dev]"
python -m pytest -q
jupyter lab
```

The initial starter package passed 22 local regression tests and executed its first three notebooks. The repository's latest previously verified GitHub Actions test run succeeded. The archived scripts were not rerun for this report. Notebook outputs are not embedded in the repository; run the notebooks to generate figures. [Notebook 04](notebooks/04HistoricalVerification.ipynb) plots historical runtime tables without claiming a new simulation.

Historical code keeps its original naming conventions; maintained physical APIs use documented SI units, camelCase functions and PascalCase classes. See [architecture](../archive/documentation/architecture.md) and [provenance](../archive/documentation/provenance.md) for details. Reconstructed legacy helper code, omitted raw cases, and omitted earlier versions are identified there.

## 12. Research priorities and acceptance gates

The evidence favors the following general research priorities rather than a claim that a specific physical simplification has been established:

1. **Reproducibility first.** Preserve independent references, exact code revisions, setup costs, solver tolerances, hardware descriptions, repeat counts and error metrics.
2. **Strong conventional baselines.** Compare numerical algorithms against mature libraries and applicable direct solvers before assigning value to learned acceleration.
3. **End-to-end benchmarking.** Measure total runtime and memory as well as iteration counts; account for precomputation and repeated-use assumptions.
4. **Separate verification and validation.** Require analytical checks for numerical correctness and independent physical evidence for any future physical model.
5. **Require demonstrated incremental benefit from reduction or learning.** Do not accept a new representation simply because its dimension is small or a plot looks plausible.

No numerical or physical performance target beyond the recorded test criteria is claimed to have been met. Additional physical models, changed geometries, turbulence, thermal coupling and experimental validation are outside the demonstrated scope.

## 13. Conclusion

The research has established a verified collection of independent numerical and structural building blocks, not an integrated high-fidelity CFD replacement. The strongest positive results are conventional multigrid scaling, the accuracy of the manufactured Stokes discretization, reduced operator storage through matrix-free mathematics and verified dry-beam response. Equally important are the negative findings: the exploratory learned models did not adequately predict fluctuating quantities; reduced warm starts failed to beat strong conventional baselines; and conventional cylindrical multigrid increased runtime despite lowering iteration counts.

The appropriate standard for subsequent research is demonstrated accuracy and cost on a credible, independent reference. Claims should be made for a defined benchmark, not inferred from the number of iterations, reduced coordinates or development versions.

## References

1. Salari, K., & Knupp, P. (2000). *Code Verification by the Method of Manufactured Solutions*. Sandia National Laboratories, SAND2000-1444. [OSTI record](https://www.osti.gov/biblio/759450).
2. NASA. *Turbulence Modeling Resource*. [NASA resource overview](https://www.nasa.gov/nasa-turbulence-modeling-resource/) and [verification/validation resource](https://tmbwg.github.io/turbmodels/).
3. Benner, P., Gugercin, S., & Willcox, K. (2015). A survey of projection-based model reduction methods for parametric dynamical systems. *SIAM Review*, 57(4), 483–531. [MIT repository](https://dspace.mit.edu/entities/publication/b7c394a6-4591-4e5b-a7df-7e0fef385dfb).
4. Kronbichler, M., & Ljungkvist, K. *Multigrid for Matrix-Free High-Order Finite Element Computations on Graphics Processors*. [Bibliographic record](https://ouci.dntb.gov.ua/en/works/4wYaYWm9/).
5. Newmark, N. M. (1959). A method of computation for structural dynamics. *Journal of the Engineering Mechanics Division*. [DOI: 10.1061/JMCEA3.0000098](https://doi.org/10.1061/JMCEA3.0000098).
6. Amdahl, G. M. (1967). Validity of the single processor approach to achieving large scale computing capabilities. *AFIPS Spring Joint Computer Conference*, 483–485. [Bibliographic record](https://dblp.org/rec/conf/afips/Amdahl67.html).
7. Kochkov, D., Smith, J. A., Alieva, A., Wang, Q., Brenner, M. P., & Hoyer, S. (2021). Machine learning–accelerated computational fluid dynamics. *PNAS*, 118(21), e2101784118. [DOI: 10.1073/pnas.2101784118](https://doi.org/10.1073/pnas.2101784118).
8. PETSc. *KSP: Linear System Solvers*. [Official documentation](https://petsc.org/release/manual/ksp/); [PCMG documentation](https://petsc.org/release/manualpages/PC/PCMG/).
9. Ansys. *Fluent Theory Guide: Pressure-Velocity Coupling*, 2024 R2. [Documentation](https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_th/flu_th_sec_uns_solve_pv.html).
10. Ansys. *Fluent Verification Manual, VMFL078*, 2024 R2. [Vendor verification case](https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/fbu_vm/Hlp_VMFL078.html).

External references support methodology and context only. Repository CSV files linked in each results section are the primary evidence for archived project measurements. Earlier exploratory results are retained in this synthesis with explicit provenance limitations, not represented as archived or independently reproduced evidence.
