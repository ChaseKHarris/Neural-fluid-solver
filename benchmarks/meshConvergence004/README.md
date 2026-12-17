# 004 — matched three-dimensional steady single heated wire-wrapped pin

**Current quadratic status.** The developing-flow reference remains unqualified. See
[the quadratic-only study](#19-quadratic-only-steady-refinement) for the current
mesh sequence and the independently verified coarse hydraulic state. The common physical case is
[`case.json`](case.json), with canonical hash
`fd9b847d712c50af5b23d0142313b1c6f3c09d902f80c9e17c2a10a188ee87f6`.

## 1. Geometry

| Quantity | Value |
|---|---:|
| Pin outside diameter | 7.62 mm |
| Wire diameter | 1.50 mm |
| Pin/wire overlap | 0.10 mm |
| Tangent bridge fraction | 0.70 |
| Duct inside diameter | 11.22 mm |
| Minimum wire tip–duct clearance | 0.40 mm |
| Wire pitch and model length | 50.80 mm each |

Both geometries use the same pin, wire, bridge and duct analytic dimensions. The legacy linear surface is a polygonal approximation, refined toward the same curved geometry; the quadratic cross-section uses curved Q8/T6 faces with exact screw geometry in the axial direction. No reduced screw-periodic flow solution or end-to-end periodic condition is used. The scalar and velocity fields are functions of all three spatial coordinates.

## 2. Boundary conditions and material

| Boundary or property | Identical specification |
|---|---|
| Inlet | 0.8 m/s area-mean axial velocity, wall-clearance taper 0.20 mm, skew factor `1+0.5 x/R` |
| Inlet temperature | 293.15 K |
| Outlet | 0 gauge pressure traction; natural thermal boundary |
| Pin | No slip, 5,000 W/m² into fluid |
| Wire, duct | No slip, adiabatic |
| Density | 1,000 kg/m³ |
| Dynamic viscosity | 0.001 Pa·s |
| Conductivity | 0.6 W/(m K) |
| Specific heat | 4,180 J/(kg K) |
| Physics | Steady laminar incompressible Navier–Stokes and energy, constant properties |

No change in heat flux, inlet profile, or length between families. The inlet profile is normalized on each mesh's discretized inlet area. The archived velocity/pressure may initialize nonlinear iteration but never supply a reference answer. The wall gradient target is `q/k = 8333.33 K/m` (outward normal of the fluid on the heated boundary). Verify physical integrated end conduction and advective heat balance separately.

## 3. Mesh and refinement

| Family | Transverse levels 0 / 1 / 2 | Axial field planes at 20° / 10° / 5° |
|---|---|---|
| Original six-node prisms | 159 / 554 / 2,052 section nodes; 236 / 944 / 3,776 triangles | 19 / 37 / 73 |
| Quadratic | 608 / 1,664 / 4,224 section nodes; Q8 envelope plus T6 core | 19 / 37 / 73 |

One **nodal interval** is 20°, 10°, or 5° of wire wrap; linear axial elements have two planes, quadratic elements have three planes, so quadratic has 9, 18, or 36 axial elements for these same nodal spacings. Section level refinements independently increase legacy triangle subdivision or quadratic angular sectors/radial layers/core rows. For the latter, requested angular sectors are 32/64/128, inflation layers 3/4/5, core rows 2/3/4, total inflation thickness 285 µm, growth 1.35, wire angular bias 2/3/6, and first-layer factor 0.5 at the wire. The current 3×3 matrix is the *first* refinement window; extend it if the checks fail. Actual total nodes are counted, including all quadratic midside and mid-height nodes.

![Transverse mesh quality](figures/section_quality.jpg)

![Wire junction enlargement](figures/wire_detail.jpg)

![Spatial mesh and nodal planes](figures/spatial_mesh.jpg)

The section plots show sampled scaled Jacobian, not element aspect-ratio or solution error. Boundary refinement uses projected circle midpoints for the linear family and shared curved midside nodes for the quadratic family. The spatial plot shows actual nodal-plane wire/pin intersections and mesh lines connecting them. The existing circular-offset routine also handles a bare pin but this revision does not claim the separate bare-pin benchmark has been converged.

## 4. Steady-state convergence procedure

- Same stabilized full-order momentum equations and boundary conditions in both families. All returned steady nonlinear field updates must be ≤2e-4; no pseudo-time term remains in the accepted equations. True relative linear residual target 1e-9, mass imbalance ≤5e-7.
- Solve the same consistent SUPG energy equation using **temperature excess** rather than absolute temperature. Check positivity (no unheated sink), heat closure ≤2%, and thermal algebraic residual <1e-7. Graph and experimental AFC temperature solves are diagnostics only, not substitutes for a mesh-converged consistent energy solution.
- Independently converge transverse and axial resolutions on the finest cross lines. Require two successive refinement differences, and a diagonal joint refinement. Peak and average wall rise ≤1%, P99 ≤2%, bulk rise, pressure and mean/RMS velocity ≤1%, wall field maximum difference ≤2% of fine peak rise, velocity field RMS difference ≤1%. Wall-normal gradient mean and RMS ≤2% successive differences and independent area-weighted relative L2 error ≤10% from q/k. The prescribed inlet/wall corner discontinuity is included in this test. A tighter wall-gradient metric can be studied once these gates pass.
- Evaluate the pin temperature over a shared 721×145 co-rotating physical surface grid (rather than relying on mesh nodal extrema alone). Compare the common velocity diagnostic grid in the interior, excluding a 0.15 mm wall band; it uses nodal interpolation and is not exact higher-order spatial interpolation.
- Apply `assess.py` to the complete refinement output. Only if both families qualify independently, compare peak temperature, maps, gradients, bulk rise, pressure drop and velocity. After both qualify, repeat the selected meshes on one hardware configuration with identical initialization and solver settings for timing, and separately measure AMG-Schur/BiCGSTAB settings against ILU. Current ILU-Schur work is a robustness diagnostic, not an AMG performance claim.

## 5. Results to date — rejected thermal solutions

| Legacy transverse level 0 | 20° | 10° | 5° |
|---|---:|---:|---:|
| Total nodes | 3,021 | 5,883 | 11,607 |
| Nonlinear hydraulic update | 0.00423 (fail) | 0.000182 | 0.000185 |
| Mass imbalance | — | 3.46e-11 | 2.91e-11 |
| Pressure drop (Pa) | — | 1,470.42 | 1,366.51 |
| Volume-mean speed (m/s) | — | 0.84282 | 0.84155 |
| Consistent SUPG energy balance error | — | 8.72% | 990.4% |
| Minimum SUPG temperature (K) | — | 290.05 | 7.80 |
| AFC gradient relative L2 error | — | 97.39% | 98.43% |

The 10° to 5° legacy hydraulic pressure drop changes by 7.6% relative to the finer result, so the legacy mesh has not independently converged. SUPG is algebraically solved on these two meshes, but its temperatures are physically inadmissible. The AFC alternative was positive and the heat balance was near 1%, but it reached the iteration limit and badly missed the physical wall gradient. These are failed verification runs, not approximations to true peak temperature. A coarse graph solution may conserve bulk heat while missing the thermal boundary layer.

![Rejected thermal fields (not reference)](figures/rejected_thermal.jpg)

See JSON/CSV output and `results/ASSESSMENT.md` for per-run status; the GitHub Actions job downloads the complete refinement matrix and applies the gate. The workflow is marked failed if either family fails convergence or cross-family agreement. It may exhaust runner memory/time at fine resolutions; that is a computational limitation, not evidence of convergence. No final cross-family temperature comparison or speedup is reported until both qualify.

## 6. Reproduce

```bash
pip install -e '.[dev,amg]'
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python benchmarks/meshConvergence004/run.py --family legacy --level 0 --intervals 36 --method schur-bicgstab --pressure ilu --warm --anderson --pseudo 8
python benchmarks/meshConvergence004/run.py --family quadratic --level 0 --intervals 18 --method schur-bicgstab --pressure ilu --warm --anderson --pseudo 8
python benchmarks/meshConvergence004/assess.py
python benchmarks/meshConvergence004/plot.py
```

`rethermal.py` independently re-solves the scalar operator on verified saved hydraulic fields (not suitable for total solve timing). `plot.py` generates PNG figures; reduced JPEGs are committed for convenient README viewing. No transient case is run.


## 7. First full CI matrix — December 16, 2026

[Run 49699541896](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49699541896)
completed with a **failed verification gate**. The actual gate files and every
available case JSON are preserved in [the archive](archive/run-49699541896/).
Field arrays and logs remain available in the original Actions artifacts
(artifact IDs and checksums in the archive manifest). The archived data are
rejected verification evidence, not a reference solution.

| Family | Hydraulic steady states returned | Consistent SUPG accepted | Missing cases |
|---|---:|---:|---|
| Six-node prism | 6 / 9 | 0 / 9 | T2 / 20° and 5° (cancelled) |
| Quadratic | 2 / 9 | 0 / 9 | T2 / 5° (runner shutdown, exit 143) |

The other seven returned cases did not meet the momentum linear residual gate
(one legacy and six quadratic). Some jobs returned success because the driver
records a failed solve in JSON instead of raising; the workflow gate correctly
rejected both families. The initial matrix has no qualifying thermal solution.

The original SUPG advection uses the strong form of the transported scalar
with the stabilized finite element velocity, which need not be pointwise
divergence-free. An algebraically tiny scalar residual does not establish a
physical heat balance: the quadratic T0/20° heat balance error was 50.0%,
and the legacy T0/5° error was 1,017%. The new **experimental conservative
weak advection + streamline stabilization** formulation explicitly integrates
the convective boundary flux and verifies its matrix column-sum identity;
it is not yet a thermal reference. It retains the shared case and existing
physical positivity, energy, wall-gradient, and refinement gates. A focused
unit-segment test with nonzero discrete divergence verifies the conservative
matrix identity; the real 3D replay is a separate test. Candidate metrics are
recorded under `conservative_supg`, leaving original SUPG results intact.
The original momentum relative tolerance (1e-9) is now enforced without the
previous absolute residual floor for these benchmark solves; archived runs
with relative residuals exceeding 1e-9 cannot qualify.

The recovery workflow uses the eight saved hydraulic fields only for scalar
diagnostics, and retries three unresolved lower-cost hydraulic meshes with
Schur-GMRES/AMG initialized from adjacent saved solutions. No timing comparison
will use replay results or these differently initialized cases. More levels
and/or finer axial spacing are required if these screens fail; no transient
or graph-only substitute is introduced.

## 8. Conservative recovery — December 16, 2026

[Run 49748759914](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49748759914)
also failed the strict gate. All twelve available artifact ZIP hashes were
verified; the exact case summaries and gate are [archived here](archive/run-49748759914/).
The following are **rejected diagnostics**, not a reference comparison.

| Mesh | Physical heat imbalance | Minimum rise relative to inlet (K) | Wall gradient L2 relative error |
|---|---:|---:|---:|
| Legacy T1 / 20° | 0.415% | -33.86 | 61.64% |
| Legacy T1 / 10° | 0.139% | -3.91 | 136.68% |
| Legacy T1 / 5° | 0.826% | -85.52 | 279.77% |
| Quadratic T0 / 20° | 0.835% | -8.78 | 221.68% |
| Quadratic T0 / 10° | 0.253% | -3.13 | 225.39% |

Conservative weak advection restored integrated heat closure on several
meshes but produced nonphysical undershoot on every replay. Legacy T0/5°
was catastrophically unstable (peak rise 92,094 K; heat imbalance 9,721%).
The three Schur-GMRES/AMG hydraulic retries failed the true residual
gate: quadratic T1/20° failed at a relative residual of 3.235e-2 on the
first solve; legacy T2/20° failed at 2.067e-6; quadratic T0/5° eventually
failed after prior strict solves. A job's successful exit is not numerical
qualification.

Next candidates, not yet validated on the 3D problem:

- Two-sided equilibration and a same-node 3x3 velocity block inverse
  for the Schur approximation retain local coupling discarded by scalar
  diagonal Schur. The original unscaled linear residual gate is unchanged.
- Metric-aware conservative SUPG uses directional shape derivatives rather
  than the volume-equivalent element length. An additional experimental
  flux-limited variant starts from this same high-order FE matrix and
  conservatively limits pairwise antidiffusion; it must converge its own
  nonlinear residual and pass the independent physical gradient and mesh
  refinement gates. A bounded low-order result is insufficient.
- Positivity now includes quadrature points and the sampled wall in addition
  to nodal values. All existing physical thresholds remain unchanged.
- The focused numerical tests verify exact same-node inverse, original-
  system Krylov residual after balancing, conservative edge diffusion and
  transport column identity. The next workflow screens the same saved
  hydraulics and retries the unresolved hydraulic cases with stronger
  preconditioning; no transient or timing comparisons are attempted.

Neither family qualifies, and the original common case.json is unchanged.

## 9. Metric recovery and wall-graded follow-up — December 16, 2026

[Run 49758699232](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49758699232)
failed both candidate gates. The twelve actual artifact ZIPs were downloaded
and checksummed; [case JSON and both gate outputs](archive/run-49758699232/)
are preserved. None of the three new hydraulics passed the true residual
gate (all failed their first momentum solve). Metric SUPG produced a
catastrophically unstable legacy T0/10° field (peak rise 1.35e6 K; rejected).
Limited SUPG stalled after two iterations on seven cases (relative residuals
0.73–0.97) and reported a nonpositive low-order diagonal on the eighth.
These are failed numerical screens, not physical temperature predictions.
The added quadrature positivity scan also inadvertently counted inactive
padded integration slots as zero Kelvin in quadratic T6 cells. Those slots
are now excluded; actual positive-weight integration points, wall samples,
and nodes are still checked. The prior rejected results remain unchanged.

The next stage adds two deliberately separate improvements:

1. A wall-graded transverse policy uses circular analytic offsets with
   5/7/9 layers and 48/72/108 requested sectors, nominal first offsets
   21.6/11.95/7.18 micrometres, total inflation 285 micrometres, and
   graded/coarsened outer core. The six-node prism family uses only
   analytically sampled corner nodes and conforming P1 triangles;
   quadratic retains curved Q8/T6 and P2 axial field geometry.
   Local geometry-only sampling (standalone analytic fixture) found
   positive transverse quadrature determinants at all three levels.
   This does not establish swept volume quality or solution convergence.
2. The experimental projected FE SUPG operator retains physical diffusion,
   positive streamline diffusion, and signed FE face flux, correcting the
   skew advection matrix to satisfy discrete nodal mass balance. It is
   distinct from graph-only diffusion. Saved velocities exhibit some outlet
   reverse flow; no thermal datum is added there. A separate balanced sparse
   LU path checks and refines the original-system residual, not the scaled
   one, to test whether failure is preconditioning rather than the full
   discrete equations.

The wall-graded lineage is assessed separately from original meshes
(no mixing between convergence sequences). Its initial jobs screen
separate axial and transverse refinements, and the projected scalar replay
tests the new equation on the eight existing hydraulic fields. The shared
case hash and all verification tolerances remain unchanged. No timing
comparison or transient case is authorized before the full gate passes.


## 10. Completed wall recovery: localized inlet error and mixed-pressure follow-up

[Run 49769616773](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49769616773)
completed with a failed verification gate. The wall-graded quadratic T0/20°
LU job was cancelled; T0/10° (42,994 nodes) failed the strict true residual
gate on its third momentum solve, after 1,306 s of ILU setup. Both independent
families remain unqualified. All 13 available ZIPs were downloaded, the
original case JSONs and gate reports retained, and ZIP SHA256 checksums
recorded in [the run archive](archive/run-49769616773/). Full original field
and progress files remain in the linked Actions artifacts; no accepted field
or timing comparison is asserted.

| Wall-graded legacy diagnostic (projected SUPG) | T0/20° | T0/10° | T1/20° |
|---|---:|---:|---:|
| Nodes | 7,087 | 13,801 | 14,402 |
| Hydraulic steady | yes | yes | yes |
| Peak pin rise (K) | 1.27293 | 1.63409 | 2.66765 |
| Pressure drop (Pa) | 898.219 | 777.474 | 764.348 |
| Minimum temperature minus inlet (K) | −0.063870 | −0.169442 | −0.136894 |
| Physical heat imbalance (%) | 0.9192 | 0.7081 | 0.1878 |
| Full pin gradient L2 error (%) | 15.33 | 11.25 | 13.66 |
| Squared gradient error in first 5% of length (%) | 73.95 | 67.40 | 86.54 |
| Squared gradient error in last 5% of length (%) | 0.905 | 1.270 | 0.353 |
| Qualified | no | no | no |

![Physical wall gradient error localization: all three solutions are rejected](archive/run-49769616773/gradient-localization.png)

The discontinuity between uniform inlet temperature and nonzero heated-pin
flux is the primary resolved gradient-error concentration. The next
`wall_inlet_graded` mesh policy preserves every base axial station and
subdivides the first element at fractions 1/64, 1/16 and 1/4. This retains
maximum 20°, 10° or 5° field-node spacing, with minimum 0.3125°, 0.15625°
or 0.078125°, respectively, and the same wall-normal inflation policy.
Geometry-only T0/20° local builds have 8,206 P1-prism nodes/13,776 cells
and 29,050 curved quadratic nodes/4,992 cells (not solved). Axial field
sampling now locates the true nonuniform element by its actual station
coordinates, not an assumed uniform index. The pin gradient still includes
the entire heated surface; no corner or entrance exclusion enters the gate.

The prior quadratic family used equal-order pressure with stabilization.
The new optional mixed formulation uses linear Q1/P1 × P1 pressure with
the existing curved Q8/T6 × P2 velocity elements, following the verified
annulus formulation. This reduces pressure DOFs without changing continuum
physics, heat flux, inlet profile or outlet traction. The gate separates
mixed-pressure results from prior equal-order meshes; legacy remains its
original equal-order stabilized P1-prism formulation. New overlapping
axial Schwarz-GMRES solves the global unchanged coupled matrix with local
coupled LU factors and two directional correction sweeps, retaining all
degrees of freedom. It checks the original unscaled residual at 1e−9,
not merely the preconditioned residual. A small 11,552-node actual mixed
quadratic pilot progressed through three momentum solves on the original
coarse mesh; its full nonlinear result is pending. The 22,078-node
equal-order wall-graded local Schwarz pilot was killed (exit 137) during
the first solve; neither run establishes performance. Subsequent CI uses
smaller overlapping blocks to limit memory. Nine focused test functions
passed locally (direct invocation; pytest is unavailable locally).

Thermal replay on the exact hashed saved mesh connectivity found
streamline-only stabilization insufficient; on the 22,496-node original
quadratic mesh the minimum dropped to 254.54 K, a rejected field. A
residual-driven crosswind FE diffusion screen on wall legacy T0/20°
reduced the undershoot to 4.85 mK but increased gradient error to 25.51%
and failed its nonlinear residual (5.68e−4). Neither is selected.
The strong-residual candidate adds the physical element shape Laplacian
to the projected FE SUPG residual, analogous to the annulus energy
operator; local T0/20° replay still fails the original undershoot and
gradient gates. This is an experimental discretization, not a reference.
The local screening JSON is archived alongside the original CI records.

The next CI campaign is staged: re-evaluate the strong-residual scalar
scheme on saved hydraulic fields, then solve both mesh families with
inlet grading at independent axial and transverse resolutions. The
mixed-pressure path is explicitly identified in the case records. Existing
full-wall, hotspot, temperature, pressure, velocity, heat, mass and
strict residual tolerances are unchanged, and the original case.json
is unchanged. If these screens establish admissible fields, additional
T2 and fine-cross-line jobs are required before the original two-successive-
refinement gate can qualify either family. No transient or timing
comparison is initiated.


## 11. CI preflight correction (2026-12-16)

[Run 49795549129](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49795549129) stopped in the focused test job: eight tests passed, and the Q8-only regression failed because the branch constructor attempted `np.min` on the empty T6 family. Both numerical matrices were skipped and the empty assessment correctly failed. No numerical result was produced by this run. [Gate reports and test failure excerpt](archive/run-49795549129/) are retained.

The mesh constructor now certifies each nonempty cell family, handles an empty wedge array without padding from a nonexistent edge, and explicitly rejects a wholly empty section. The Q8-only, T6-only and empty-section regressions were run against the exact branch constructor locally; all ten focused test functions passed. The original case, mixed-family connectivity, matrix, tolerances and numerical acceptance gate are unchanged. The workflow path filter now includes the constructor and focused test. The full general CI also reported two pre-existing benchmark CLI-configuration tests failing (meshConvergence004 and offsetRegression); those are separate from numerical verification and not waived as part of this correction.


## 12. Entrance-length sensitivity (in progress)

The replacement [inlet-graded run 49801601708](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49801601708) passed its focused preflight. Its first three legacy T0 axial cases completed; other cases are still in progress at this snapshot. Actual numerical records and ZIP checksums are preserved in [the archive](archive/run-49801601708/). Job success is not numerical qualification.

| Nominal axial nodal spacing | Nodes | Steady hydraulic gate | Projected SUPG wall-gradient L2 error | Minimum T (K) | Thermal gate |
|---:|---:|---|---:|---:|---|
| 20° | 8,206 | pass | 8.530% | 293.033654 | fail |
| 10° | 14,920 | pass | 6.946% | 292.977740 | fail |
| 5° | 28,348 | pass | 6.436% | 292.910128 | fail |

The minimum allowed temperature is 293.149 K; strong SUPG also fails in all three cases. Thus inlet grading alone has not cured the nonphysical undershoot, even though the full heated-wall gradient is now within 10%. No cross-family comparison or timing is authorized.

**Entrance diagnosis.** The original asymmetric inlet has developing three-component flow. Archived (rejected) thermal fields on the previous wall-graded legacy T0/20°, T0/10° and T1/20° grids show full physical wall-normal-gradient RMS errors of 15.33%, 11.25% and 13.66%; excluding just the first 5% of the pitch for *diagnostic purposes only* yields 8.05%, 6.61% and 5.16%. The velocity field still changes by 10.36%, 10.21% and 15.99% in RMS relative norm between the final two cross sections separated by one-sixth pitch (common interior grid, rotating components). These observations do not establish fully developed flow or the cause of the scalar undershoot. The hot spot is near the outlet, not the inlet. The cutoff calculations use area-weighted physical FE face quadrature against q/k = 8333.333 K/m; the saved diagnostic arrays include cutoff and velocity development stations. None of these rejected fields is a benchmark reference.

**Separate controlled extension:** [one](caseEntrance1.json) and [two](caseEntrance2.json) adiabatic lead-in pitches precede an unchanged one-pitch heated section. The original case.json remains unchanged. The helical pitch is still 50.8 mm; total physical lengths are 101.6 and 152.4 mm. All other material, geometry parameters, inlet profile/temperature, 5000 W/m² heated pin flux, no-slip walls, and zero outlet traction are unchanged. Both mesh families use identical case files, with separate hashes. Heat flux is zero on the upstream pin. The heat onset is an interior element boundary with geometric axial subdivisions on both sides, in addition to inlet subdivision and the same radial/circumferential inflation. The heated-wall samples cover the entire heated pitch, including the onset; mass, energy, pressure and steady/linear residual checks still cover the full domain. This introduces a physical heat-onset discontinuity rather than imposing kinked inlet temperature and heating at the same boundary.

The extension is a sensitivity experiment, not a replacement reference. A single extended pitch cannot be assumed to develop the flow. Start with coarse 20° pilots of both lengths and both families using matching refinement policy and previous hydraulic fields only as initialization; assess physical admissibility first. Only then refine axial and transverse directions independently, check entrance-length sensitivity on qualified results over the common heated pitch (including velocity profiles and hot spots), and select identical physical geometry for the final pair. Pressure drop across the complete differing lengths is not comparable as an entrance-development metric. If the variants do not cure the undershoot, further consistent bounded scalar discretization work is required; no numerical gate may be bypassed. The original CI campaign remains active independently.

Local regression verified original graded stations are unchanged, phase spacing and both sides of the new break, real legacy and quadratic mesh patch coverage, unchanged helical orientation after each integral pitch, and exact case-parameter invariants. A legacy extended FE setup integrated 5.5536697467 W on the heated surface, matching its specified flux times FE face area. These are geometry/load checks, not solution verification.


## 13. Bounded FE scalar recovery and quadratic mesh repair (2026-12-16)

The entrance pilot workflow [49802992530](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49802992530) completed. The two legacy hydraulic solves passed the steady gate, but neither scalar solution passed the temperature minimum. The quadratic jobs received a runner shutdown/cancellation during their first momentum solve, after assembling meshes of 63,910 and 84,826 nodes; no completed numerical field was produced. The shutdown reason is not confirmed as memory exhaustion. [Both actual legacy records, ZIP checksums and separate gate outputs](archive/run-49802992530/records.json) are retained.

| Rejected coarse legacy pilot | Minimum T (K) | Full heated-wall gradient L2 error | Thermal gate |
|---|---:|---:|---|
| One adiabatic lead pitch | 293.076287 | 6.671% | FAIL |
| Two adiabatic lead pitches | 293.080895 | 8.061% | FAIL |

These are diagnostic values only (projected SUPG). They neither establish entrance development nor provide a qualified comparison of the heated-pitch fields. The heat onset was interior in both; the undershoot persists. The original case and both separate entrance case files remain unchanged.

The continuing inlet-graded campaign has also completed legacy T1/20° and T1/10°; both are rejected (minimum 293.015117 and 292.988352 K, full wall-gradient L2 error 5.372% and 4.474%). The quadratic T1/20° job returned a nonpositive section Jacobian; T0/10° and T0/5° jobs received runner shutdown signals during their first momentum solve. The T0/20° mixed-pressure job was still running at this snapshot. [Partial actual records and independent gates](archive/run-49801601708/followup_records.json) are retained without mixing the original and extended case hashes.

### Experimental extremum-limited projected FE operator

The new candidate retains the projected conservative FE advection, physical diffusion and SUPG terms. It adds symmetric, solution-dependent edge viscosity only to counter positive FE off-diagonal entries near nodal extrema. At a nodal minimum the detector is one; the nonlinear corrected row has nonpositive off-diagonals, providing a discrete minimum principle for nonnegative free source, zero free-row sum and uniform inlet datum. The correction has zero row and column sums; the final nonlinear equation is independently residual-checked after all continuation floors are removed. This is not temperature clipping, not a pure graph reference, and does not guarantee quadratic interpolation positivity between nodes. The original quadrature, wall and nodal minimum, heated-wall gradient, mass, heat and other acceptance tests remain mandatory. Artificial diffusion and accuracy require actual independent mesh refinement.

A local thermal-only replay on the exact archived inlet-graded legacy T0/20° hydraulic mesh and case hashes produced the following **single admissible coarse candidate**, not a reference: minimum T 293.150000 K (roundoff), peak pin rise 1.035629 K, full heated-wall gradient L2 error 9.086%, heat imbalance 0.0564%, mass imbalance 5.65e-15 and final nonlinear scalar residual 5.47e-9. The 124 nonlinear correction iterations converged without a temperature clip. [Full local replay record](archive/run-49801601708/extremum_local_legacy_t0_a18_inlet.json). Its numerical peak is not a qualified physical prediction. The replay used the saved steady velocity; it is not a new hydraulic solve or a timing benchmark.

### Quadratic mesh and memory recovery

The actual T1 section has exactly two T6 core cells with negative certified minimum determinant (section minimum -1.220e-8 m²). Local shared interior midside relaxation toward straight edges repairs both; walls, inflation Q8 nodes, all corners and connectivity remain exactly unchanged. All cells must pass the unchanged quadratic section certification. The reproduced T1 section passed with T6 minimum 5.044e-9 m² and Q8 minimum 1.451e-10 m²; the full 59,900-node T1/20° quadratic sweep constructed successfully. No pressure or temperature solution is implied.

An explicitly optional incomplete local factor within the existing overlapping axial Schwarz preconditioner controls factor fill; the global coupled matrix and original-system 1e-9 residual gate are unchanged. This is a memory-recovery experiment, not a guarantee of hydraulic success. A small regression verified the original-system residual, and two further regressions checked conservative extremum correction and unchanged boundary/corner geometry with positive T1 quadratic certification. All three passed locally using the offline fixture; CI repeats them using the project geometry dependencies.

The next bounded FE workflow screens the saved hydraulic fields (including both separate entrance pilots) and retries selected missing mixed quadratic hydraulics with limited local factor fill. It evaluates each physical case under its own hash and full-domain gate; equal-order/other mesh lineages are not mixed into the inlet-graded mixed-pressure comparison. The original thermal reference remains unqualified. Full 5° and transverse fine-cross lines and cross-family consistency still require demonstration; no timing or transient comparison is attempted.
The previous inlet-graded campaign remains independently available via manual workflow dispatch; its existing running job is not canceled. Automatic repeat of that superseded full matrix is disabled on this research branch to avoid duplicate jobs while the targeted recovery workflow is running.

## 14. Bounded scalar campaign results (2026-12-16)

[Run 49814283945](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49814283945) completed. All twelve numerical artifacts and the independent three-case gate ZIP were downloaded and checksum-verified; [full numerical records, checksums and gate results](archive/run-49814283945/records.json) are retained. The bounded scalar is individually admissible on all five available inlet-graded legacy meshes, but none is independently mesh-converged. The previous inlet-graded campaign [49801601708](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49801601708) also completed; its remaining quadratic T0/20° job received a runner shutdown signal after seven logged momentum assemblies with no final field. Both previous scalar gates failed.

| Legacy level | Axial nodal spacing | Nodes | Peak rise (K) | Wall-gradient L2 error | Heat imbalance | Pressure drop (Pa) |
|---:|---:|---:|---:|---:|---:|---:|
| T0 | 20° | 8,206 | 1.035629 | 9.086% | 0.0564% | 874.47 |
| T0 | 10° | 14,920 | 1.360947 | 7.288% | 0.0228% | 767.50 |
| T0 | 5° | 28,348 | 1.453019 | 6.673% | 0.00675% | 744.70 |
| T1 | 20° | 16,676 | 1.224286 | 6.612% | 0.0833% | 742.72 |
| T1 | 10° | 30,320 | 1.565238 | 4.841% | 0.0333% | 652.72 |

Each minimum was 293.15 K to roundoff; final scalar residuals were below 1e-8. The peak rise still changes substantially in both directions, exceeding the unchanged 1% tolerance. Pressure and field metrics have not converged. Do not use these values as selected references.

The separate entrance1 and entrance2 legacy pilot replays also pass the bounded scalar's individual thermal gates, with minimum temperature 293.15 K to roundoff, wall-gradient L2 error 6.781% and 7.355%, and full physical heat imbalances 0.0161% and 0.0164%, respectively. They are coarse pilots, not qualified entrance-length sensitivity results; no cross-case pressure or hotspot comparison is made.

The two old original-mesh quadratic scalar replays converged their nonlinear equations but failed physical temperature, wall gradient (54.9% and 63.8%) and heat balance (11.0% and 5.50%). Nodal positivity alone is insufficient for quadratic fields. The three new inlet-graded mixed-pressure quadratic retries (49,966; 59,900; and 63,910 nodes) all failed before a preconditioner was successfully constructed: zero Krylov iterations and zero successful setups, despite successful curved mesh/assembly. The new T1 section is valid. The original-system momentum gate is not relaxed. Runner shutdown origin remains unconfirmed.

The bounded scalar now reuses a direct factor as a Krylov preconditioner for changing nonlinear matrices, with explicit strict linear solves and fallback to a fresh LU when needed. A residual-checked Anderson proposal accelerates the same nonlinear FE equation. On exact archived legacy T0/20° hydraulics the accelerated replay returned peak rise 1.035629264835 K versus 1.035629264831 K before acceleration; scalar residual 7.54e-9, maximum strict linear residual 1.91e-10, one factorization and 100 reused solves. [Full local replay record](archive/run-49814283945/accelerated_local_legacy_t0_a18_inlet.json). This is a numerical equivalence check, not a matched-hardware timing comparison. All physical and algebraic acceptance gates remain unchanged.

### Targeted next refinement and hydraulic linear recovery

The next original-case campaign extends legacy T0 to 2.5°, T1 to 5°, and T2 to 20° and 10° without changing its wall grading or physical conditions. More cross-lines are required if these are admissible; the earlier entrance pilots remain separate.

An actual assembled mixed-pressure T0/20° linear-system probe had 75,553 free DOFs and 12,826,056 nonzeros. A pressure-shifted incomplete axial factor screen constructed local factors but stagnated (preconditioned residual above 0.4 after 160 callbacks; stopped); an incomplete global velocity/Schur screen produced nonfinite iterates and was stopped. Neither is a valid solve. The geometric nested-dissection ordering instead formed an exact sparse factor of the identical full matrix, retaining all couplings, and returned an original-system relative residual of 1.46e-14. The factor had 194,651,917 nonzeros. This is a single strict **linear** solve on an archived initialization, not a converged hydraulic result or a performance benchmark.

The new full 3D workflow tries this geometric LU on T0/20° and geometric exact local Schwarz factors with augmented-restart LGMRES on T0/10° and T1/20°. The latter is unverified on the full matrix; a small test checks the original residual for both paths. Local factors and optional checkpoints do not alter the governing equations. The flow checkpoint stores only the most recently evaluated strict-map input as an explicitly unqualified initialization seed, never a thermal replay or physical verification result; a per-job wall budget helps preserve seeds before further retries. Original-system residual thresholds and all independent mesh-convergence criteria are unchanged. No transient or timing comparisons are started.

## 15. Independent refinements: completed gate and next recovery (2026-12-16)

[Run 49827434413](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49827434413) completed. All seven numerical ZIPs and the gate ZIP were downloaded; [actual case records and checksums](archive/run-49827434413/records.json) and the [exact verification summary](archive/run-49827434413/ASSESSMENT.md) are retained. The workflow succeeded as a data collection exercise, **not as a numerical verification**.

| Family | Level / axial nodal spacing | Nodes | Numerical result |
|---|---|---:|---|
| Legacy | T0 / 2.5° | 55,204 | Individually admissible: peak rise 1.310234 K, wall-gradient L2 error 6.616%, physical heat imbalance 0.00195%, pressure drop 748.016 Pa |
| Legacy | T1 / 5° | 57,608 | Hydraulic convergence; scalar correction residual 2.35e-8 exceeds 1e-8, rejected |
| Legacy | T2 / 20° | 31,416 | Wall budget; seed relative update 0.01581 after 44 strict solves |
| Legacy | T2 / 10° | 57,120 | Wall budget; seed relative update 0.03105 after 26 strict solves |
| Quadratic | T0 / 20° | 29,050 | Geometric LU: wall budget, seed relative update 0.06360 after 22 strict solves |
| Quadratic | T0 / 10° | 49,966 | Axial LGMRES failed first original-system residual (0.225); no seed |
| Quadratic | T1 / 20° | 59,900 | Axial LGMRES: four strict solves before wall budget, seed relative update 0.1331 |

The legacy T0/2.5° peak differs from T0/5° by about 10.9% relative to the finer result, so it does not support axial convergence. The T1/5° scalar is bounded but does not satisfy its nonlinear equation to the prescribed tolerance. The full gate still selects neither family. The quadratic T0/20° strict linear residual was at most 1.013e-10, but the nonlinear map stagnated. T1/20° achieved strict residual at most 7.897e-10 but its local factors contained roughly 327 million nonzeros and the Krylov solves were expensive. Linear convergence alone cannot establish a steady benchmark. None of these rejected fields is used for cross-family comparison.

A targeted recovery introduces a damped **steady Newton initializer** of the same assembled momentum/continuity equations, with analytic derivatives of skew convection, outlet flux, grad-div and equal-order SUPG/PSPG terms. The actual assembled FE residual must decrease for each accepted Newton step; the original independent strict fixed-point and physical mass checks must still pass afterward. This adds no time integration and changes neither geometry nor boundary conditions. Local directional finite-difference tests passed for curved mixed/equal-order quadratic and the actual legacy T0/20° mesh. On the previously saved legacy T0/20° hydraulic field a two-step initializer reduced the scaled assembled residual from 1.947e-4 to 3.954e-11; the largest original-system linear residual was 1.478e-11. This is an initializer smoke test, not a newly qualified run or timing comparison.

The next campaign resumes exact saved mesh seeds where available; T0/10° quadratic uses the T0/20° seed only as an interpolated initializer. It tries full geometric LU for the remaining quadratic sizes (factor memory demand is uncertain) and strict axial Krylov for legacy T2. The nonlinear scalar continuation iteration cap increases from 180 to 600 per floor, **not** the 1e-8 acceptance tolerance. The T1/5° thermal replay uses its exact saved steady hydraulics and rechecks all physical metrics. All case files, gate tolerances and required independent finest cross-lines remain unchanged. Entrance-length sensitivity remains unqualified and separate; no timing or transient cases are started.


## 16. Strict Newton recovery — interim results

[Run 49878538414](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49878538414) passed 18 focused tests. It remains active at this snapshot; the remaining legacy T2/10° and quadratic jobs have not returned qualification results. The following completed numerical jobs did **not** qualify. [Original T2 JSON and T1 replay log record](archive/run-49878538414/).

| Original case, inlet-graded | Legacy T1/5° thermal replay | Legacy T2/20° |
|---|---:|---:|
| Nodes | 57,608 | 31,416 |
| Hydraulic steady | saved verified field | pass |
| Peak pin rise (K) | 1.723817 | 1.367905 |
| Pressure drop (Pa) | 634.375 | 689.945 |
| Full pin gradient relative L2 error | 3.386% | 8.518% |
| Physical heat imbalance | 0.0100% | 0.1372% |
| Mass imbalance fraction | 8.15e-12 | 2.95e-13 |
| Final nonlinear scalar residual | 2.357e-8 | 5.588e-5 |
| Scalar continuation gate (1e-8) | FAIL | FAIL |

For T2/20°, the steady Newton initializer took 11 steps and reduced the scaled FE residual to 2.890e-11; the independent strict fixed-point check returned a 2.679e-17 field update. The temperature is bounded to roundoff but the nonlinear scalar equation is not converged, so its results are not an admissible reference. Neither cross-family comparison nor solve-time comparison is authorized.

A matrix-free generalized Newton recovery is now attempted **only if** the original Picard/Anderson continuation has failed its final scalar residual. It differentiates the exact unfloored extremum detector, the symmetric edge viscosity, and the resulting FE residual. The existing frozen corrected FE matrix preconditions the derivative; the original-system derivative residual is strictly checked, fixed temperatures are preserved, and each accepted line-search step decreases the actual nonlinear residual. The previous scalar LU is released before constructing the Newton preconditioner. No clipping, source change, residual threshold change, or geometry change is introduced. The independent physical acceptance and mesh convergence gates remain mandatory.

Two local synthetic regressions passed: central directional differentiation of the assembled nonlinear residual and zero-sum correction derivative; deliberate one-iteration Picard truncation followed by residual-decreasing recovery with unchanged Dirichlet datum, strict linear residual and conservative correction. The original three-node limiter regression was also exercised locally. The dedicated CI replay uses the exact two completed hydraulic artifacts from the active workflow, without repeating momentum or mixing physical cases. It is a scalar numerical experiment, not a timing or mesh-convergence claim. The remaining active workflow is neither canceled nor duplicated.


## 17. Scalar Newton replay completed

[Run 49896459854](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49896459854) passed six focused tests and both replay jobs completed, but both thermal fields failed the strict 1e-8 nonlinear scalar threshold. The [actual CI result log excerpts](archive/run-49896459854/) and artifact identifiers are preserved. The original full hydraulic/refinement workflow [49878538414](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49878538414) was still active at this snapshot.

| Quantity | Legacy T1/5° | Legacy T2/20° |
|---|---:|---:|
| Prior scalar residual | 2.3571254930e-8 | 5.5884947362e-5 |
| Recovered scalar residual | 2.3571254932e-8 | 4.2879221402e-5 |
| Accepted Newton steps | 0 | 12 |
| Peak pin rise (K) | 1.7238170023 | 1.3679049032 |
| Full pin gradient L2 error (%) | 3.38590 | 8.51779 |
| Heat imbalance (%) | 0.01000 | 0.13717 |
| Thermal accepted | no | no |

The T2 residual falls by 23.27%, but accepted line-search steps shrink to 1/2048 and the generalized derivative solve alone does not overcome stagnation. The T1 replay has no accepted Newton step, and the current diagnostic does not distinguish a failed derivative linear solve from failed line search. Its thermal field is effectively unchanged. The next investigation should expose attempted-step failure reasons, compare generalized derivative and directional residual on the actual active sets, and test a safeguarded continuation or trust-region strategy before claiming convergence. Do not relax the acceptance criterion. No replay time is a matched total solve-time measurement. No family is yet qualified.

Artifacts: T1 [17046766720](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49896459854/artifacts/17046766720), reported SHA256 386c72f103dbb94854bf7470ba2658b45d9d90d79aa7a9f8135fa65eaa4cafac; T2 [17045686701](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49896459854/artifacts/17045686701), reported SHA256 9ec4f723ddfe46b675c85541184ac269b0e127dcfec873392efbf6ba244fbe45. Checksums are GitHub-reported metadata, not independently recomputed in this snapshot.


## 18. Quadratic coarse hydraulic recovery — intermediate result

The original strict Newton workflow [49878538414](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49878538414) returned its first mixed-pressure quadratic checkpoint (T0/20°, 29,050 nodes, 4,992 elements). Its job exited successfully to preserve data, but **the hydraulic verification still failed**. The wall-budget checkpoint is initialization only; no scalar field was produced. The [actual case JSON](archive/run-49878538414/quadratic_t0_a18_inlet.json) is retained. The artifact ZIP [17047613059](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49878538414/artifacts/17047613059) was downloaded and independently SHA256 verified: `2e354a70b56a874c8d295c827708a6b75d26a5df2e2183ea4fe098c33f1faafb`. Its full progress CSV and exact mesh seed remain in that artifact.

| Newton/Picard hydraulic metric | Value |
|---|---:|
| Minimum scaled Jacobian | 0.214867 |
| Initial scaled steady residual | 1.94945e-2 |
| Best scaled Newton residual | 1.86322e-2 |
| Last strict Picard relative field update | 3.94304e-2 |
| Required independent relative field update | 2e-4 |
| Maximum original strict linear residual | 4.81839e-10 |
| Momentum solves | 28 |
| Reused-factor Krylov callbacks | 27,395 |
| Total wall budget elapsed (s) | 6,631.47 |
| Krylov seconds | 6,343.39 |
| Fresh-factor setup seconds (one factor) | 58.28 |

The progress record shows that the first Picard solve needed 172 preconditioned iterations and the last two consumed 3,000 each. Reuse of the first Newton factor for subsequent, substantially changed matrices dominated the elapsed time (95.7% in Krylov). The exact linear equations were solved to tolerance, so this is a cost/stagnation issue rather than a reason to accept a loose linear solution. The Newton line search also stalled with tiny accepted steps; refreshing factors alone does not guarantee a nonlinear root.

A narrowly targeted coarse quadratic retry disables factor reuse, using a fresh geometric LU factor for each original coupled matrix and the exact unqualified checkpoint only as an initializer. The Newton iteration cap is raised to 40 within the same time budget; the original strict independent fixed-point, linear residual, conservation, scalar, and mesh gates remain unchanged. This is not a timing benchmark. No other in-progress refinement is restarted or canceled, and the physical case files remain identical. The entrance variants remain separate and unqualified.


## 19. Quadratic-only steady refinement

This study uses the inlet-graded analytic circular offset section, a Q8 envelope
and T6 core, exact screw geometry, P2 axial field interpolation, and mixed
Q1/P1 × P1 pressure. Every row uses the shared case with a 0.8 m/s mean velocity,
293.15 K inlet, 5,000 W/m² pin heating, and zero outlet gauge traction.

### Mesh sequence

| Purpose | Transverse level | Nominal axial spacing | Field nodes | Cells | Geometry build (s) |
|---|---:|---:|---:|---:|---:|
| Hydraulic recovery | T0 | 20° | 29,050 | 4,992 | — |
| Axial hydraulic screen | T0 | 10° | 49,966 | 8,736 | — |
| Transverse cross-line | T0 | 5° | 91,798 | 16,224 | 2.33 |
| Joint refinement base | T1 | 10° | 103,028 | 18,480 | 3.52 |
| Transverse cross-line | T1 | 5° | 189,284 | 34,320 | 4.61 |
| Axial cross-line | T2 | 20° | 113,650 | 20,280 | 5.62 |
| Axial cross-line | T2 | 10° | 195,478 | 35,490 | 7.62 |
| Finest cross-lines and joint refinement | T2 | 5° | 359,134 | 65,910 | 11.18 |

Geometry runtimes are local elapsed times from `run.py --mesh-only`. These
six meshes passed section certification and swept topology construction.
The [mesh fingerprints and observed build times](archive/quadratic-only-steady/mesh-sequence.json)
are available for all six builds. The matrix still needs admissible steady
hydraulic and thermal fields.
The independent assessment uses T0 → T1 → T2 at 5°, 20° → 10° → 5° at T2,
and T1/10° → T2/5° for the joint refinement.

### Solver evidence and quantities of interest

The [fresh-factor T0/20° run](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49902709357/job/153794646272)
took 6,546.86 s. Its maximum strict linear residual was 7.74e-13 against
1e-9, and the returned mass imbalance fraction was 1.32e-15 against 5e-7.
The velocity update was 8.46e-3 after 160 Picard evaluations against 2e-4.
The [T0/10° run](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49878538414/job/153708084367)
reached its wall budget at 7,468.68 s with a last strict relative update of
0.1072 and maximum strict linear residual of 9.86e-11. Both outputs are
initializers. They produced no admissible temperature field. The
[archive](archive/quadratic-only-steady/) contains the original JSON records
and the independently verified ZIP checksums.

The independent mesh assessment compares pressure drop, mean and RMS
velocity, bulk temperature rise, peak/mean/P99 pin temperature rise, and
mean/RMS wall-normal temperature gradients. It also compares wall maps and
interior velocity samples on common physical coordinates. It applies the
existing tolerances in §4 after the per-mesh hydraulic, positivity,
thermal-residual, heat-balance and full-wall gradient checks pass.
The mesh comparison has no admissible pair in this sequence.

The recovered T0/20° state passed a fresh strict map with a **cold linear
guess**. The preconditioner was an exact factor of the older archived state.
The solve checked the new matrix in its original coordinates and used 22
GMRES iterations. The relative velocity update was **5.96e-10** and the maximum
strict linear residual was **6.00e-11**. The returned mass imbalance fraction
was **8.27e-16**, and the independently mapped field was **2.73e-14**.
The cold verification took 28.29 s, including 13.11 s to prepare the older
factor and excluding the Newton recovery. The archived seed's assembled
scaled steady residual decreased from 2.70e-3 to 1.44e-11.
[Cold verification JSON](archive/quadratic-only-steady/quadratic_t0_a18_inlet_independent.json) ·
[Progress CSV](archive/quadratic-only-steady/quadratic_t0_a18_inlet_independent_progress.csv) ·
[Verified hydraulic field](archive/quadratic-only-steady/quadratic_t0_a18_inlet_independent_hydraulic.npz) ·
[Field checksum](archive/quadratic-only-steady/quadratic_t0_a18_inlet_independent_hydraulic.sha256)

The recovery CLI can regularize only the velocity block of the steady
Newton direction. It measures the original assembled steady residual in its
line search and runs the original nonlinear and conservation checks afterward.
The optional PARDISO backend uses the same original-system linear residual
check as geometric LU. A [single-solve probe](archive/quadratic-only-steady/pardiso-linear-probe.json)
on the archived 20° checkpoint factored 75,553 free unknowns in 8.88 s and
returned a relative linear residual of 6.09e-15. Its 8.46e-3 steady update
reproduced the archived result to roundoff. This probe reports linear setup
time and leaves the steady hydraulic gate failed.

Download the [T0/20° initializer artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49902709357/artifacts/17056774952)
and extract its seed into `initial-state/` to reproduce the parallel recovery.

```bash
python -m pip install -e '.[dev,amg,pardiso]'
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=4 OMP_NUM_THREADS=4
python -u benchmarks/meshConvergence004/run.py --family quadratic --level 0 --intervals 18 \
  --mesh-policy wall_inlet_graded --mixed-pressure --tag _inlet_pardiso \
  --method pardiso --equilibration 4 --no-reuse --checkpoint --linear-console \
  --warm --from-state initial-state/quadratic_t0_a18_inlet_seed.npz \
  --newton-initialize --newton-seed-only --newton-iterations 40 \
  --newton-velocity-regularization 0.025

python -u benchmarks/meshConvergence004/run.py --family quadratic --level 0 --intervals 18 \
  --mesh-policy wall_inlet_graded --mixed-pressure --tag _inlet_verified \
  --method pardiso --equilibration 4 --warm --cold-linear-start \
  --factor-from-state initial-state/quadratic_t0_a18_inlet_seed.npz \
  --from-state benchmarks/meshConvergence004/results/quadratic_t0_a18_inlet_pardiso_seed.npz \
  --maxit 2 --cycles 3 --restart 50 --schemes extremum_supg
```

### Coarse thermal replay

Four thermal operators were evaluated on the independently verified T0/20°
hydraulic field. All four satisfied their algebraic residual criteria and
failed physical acceptance. The minimum admissible temperature is 293.149 K,
the heat-balance limit is 2%, and the full-wall gradient limit is 10%.

| Operator | Minimum temperature (K) | Heat imbalance | Wall-gradient L2 error | Thermal runtime (s) |
|---|---:|---:|---:|---:|
| SUPG | 289.45668 | 229.590% | 16.762% | 18.55 |
| Projected SUPG | 292.45981 | 0.909% | 19.444% | 35.36 |
| Strong-residual projected SUPG | 292.45818 | 0.912% | 19.517% | 36.60 |
| Extremum SUPG with scalar Newton correction | 293.14176 | 0.503% | 37.330% | 238.83 |

The [replay record](archive/quadratic-only-steady/quadratic_t0_a18_inlet_thermal_screen.json)
retains the rejected thermal quantities and shared hydraulic quantities.
On this one mesh, the pressure drop is 693.21 Pa, the mean speed is
0.84768 m/s, and the RMS speed is 0.91972 m/s.

Between 76.9% and 87.2% of the area-weighted squared wall-gradient error
was in the middle 90% of the pin across the first three fields. The initial
bounded run reached its 480 s wall-clock limit. The instrumented replay
identified a Picard plateau near 4.12e-6 in the final unfloored equation.
The revised iteration reused the sparse assembly pattern and handed the
best stalled iterate to the existing generalized Newton correction after
a 50-iteration window with less than 1% improvement. Five Newton steps
reduced the actual residual to 3.71e-11 against 1e-8. The temperature
minimum at the nodes and sampled wall was 293.15 K to roundoff.
The interior quadrature minimum was 293.14176 K, below the 293.149 K
physical limit. The full-wall gradient also failed. The
[bounded replay record](archive/quadratic-only-steady/quadratic_t0_a18_inlet_extremum_replay.json)
and [residual progress](archive/quadratic-only-steady/extremum-recovery-progress.txt)
preserve the solver and physical results separately.
The [quadratic assessment](archive/quadratic-only-steady/ASSESSMENT.md)
has no qualified mesh or independent mesh differences.

### 10° axial recovery

The warm recovery transferred the verified T0/20° field to T0/10°. Its first
attempt exited with code 137 after 319.97 s while other local diagnostics
were running. The latest saved state was retried by itself using two MKL
threads. Five accepted steady Newton steps decreased the scaled assembled
residual from 6.010e-2 to 2.247e-2 in 266.04 s, with a maximum strict
linear residual of 1.50e-11. The result is a seed, with the independent
steady check and thermal checks still pending on T0/10°.
[Fine-mesh recovery record](archive/quadratic-only-steady/quadratic_t0_a36_inlet_refined_resume.json)

The second recovery command can also use the linked verified hydraulic field as
`--from-state`. Use the same policy and scheme for the explicit quadratic
assessment.

```bash
python benchmarks/meshConvergence004/assess.py \
  --family quadratic --scheme extremum_supg \
  --mesh-policy wall_inlet_graded --quadratic-pressure mixed
```

## 20. Controlled wall-normal refinement at 20°

The radial study keeps the exact screw map, 48 circumferential sectors with
the same anchors and midpoints, 25 axial field planes, and the core cell geometry of the independently
verified 20° case. Geometry fingerprints for the wall/angles, core, and axial
stations match across the study builds. The Q8 inflation retains 285 µm
nominal coverage, geometric growth of 1.5, and the existing local grading
toward the wire. The same mixed-pressure steady equations, inlet
normalization, boundary conditions, extremum SUPG equation, and acceptance
gates apply to every level.

| Layers | Field nodes | Cells | Heated pin first step, median (µm) | Wire first step, median (µm) | Narrowest 8 sectors first step, median (µm) | Heated pin field points within 100 µm, median |
|---|---:|---:|---:|---:|---:|---:|
| 5 | 29,050 | 4,992 | 21.611 | 11.603 | 11.461 | 5 |
| 7 | 36,250 | 6,144 | 8.859 | 4.559 | 4.513 | 9 |
| 8 | 39,850 | 6,720 | 5.786 | 2.947 | 2.918 | 11 |
| 9 | 43,450 | 7,296 | 3.806 | 1.925 | 1.907 | 12 |

The audit projects mapped layer-spoke displacements onto the local 3D wall
normal at sector midpoints. Extents along those normals are projections of
the spoke, which can tilt near the wire and bridge. Median projected coverage
is 285.0 µm on the heated pin and 259.2 µm on the wire/bridge. The eight
narrowest angular sectors have a minimum radial duct clearance of 405.4 µm
at these midpoints and a minimum normal-to-duct clearance of 408.8 µm.
Their minimum sampled inflation scaled Jacobians are 0.3016, 0.3024,
0.3020, and 0.3017. Each section passed the Q8/T6 determinant
certificates and the connected swept topology checks.
[Layer-by-layer geometry and timings](archive/radial-refinement-004/).

Profiles use fifteen shared physical lines at co-rotating angles 19.705°,
67.561°, 180°, 292.439°, and 340.295°, each at (z/L=0.1,0.5,0.9). The sampler inverts the mapped Q8
section and evaluates the P2 axial field at the specified physical location.
It records temperature up to 285 µm into the fluid and the physical outward
pin-wall gradient at each profile origin. The first and last spokes are near
the heated pin-to-bridge junctions. Former solutions supply initial
states for each new mesh. Steady verification requires a new hydraulic map
and independent conservation checks on that mesh.


### Steady and thermal results at fixed 20°

| Layers | Strict hydraulic update | Bounded scalar residual | Pin-gradient L2 error | Interior minimum (K) | Heat imbalance | Thermal solve (s) |
|---|---:|---:|---:|---:|---:|---:|
| 5 | 5.96e-10 | 3.71e-11 | 37.330% | 293.141763 | 0.503% | 238.83 |
| 7 | 3.04e-8 | 6.74e-9 | 32.324% | 293.141745 | 0.673% | 299.21 |
| 8 | 1.17e-8 | 7.64e-9 | 30.243% | 293.141990 | 0.903% | 297.09 |
| 9 | 1.986e-4 | 8.93e-9 | 27.959% | 293.142717 | 1.291% | 383.87 |

All four levels pass the steady momentum, mass, and scalar residual
checks and the 2% heat-balance limit. Every level fails the 293.149 K
interior temperature floor and the 10% full-wall gradient limit. The mean
outward wall gradient rises from 5,919 through 6,356 and 6,522 to 6,700 K/m
toward the prescribed 8,333 K/m. The four minima are within 0.001 K of
one another and all lie 9.94 µm downstream of the inlet. The maximum/RMS
temperature changes across the matched samples are 0.06745/0.02239 K
for 5→7 layers, 0.03122/0.01046 K for 7→8, and
0.02799/0.01034 K for 8→9.
The original 7→9 pair changes by
0.05881/0.02043 K.
The largest remaining fraction of local wall rise at 285 µm stays below
18% at all matched locations. Peak wall rises of 1.15985, 1.09484, 1.05189,
and 1.00981 K differ by more than the existing 1% criterion between
successive levels. At fixed axial and circumferential sampling, increased
wall-normal resolution improves the gradient while the interior
undershoot persists. The study isolates radial sensitivity and leaves
independent mesh convergence open.
[Matched profile comparison](archive/radial-refinement-004/profile-comparison.json).

The seven-layer Newton initializer took 336.73 s. Its subsequent independent
cold map took 22.82 s within the solver, and the thermal solve took 299.21 s.
The fixed inlet profile was normalized by its finite-element area mean on
each mesh. Its scale changed by 0.0163% from five to seven layers while
the inlet area was identical to the recorded precision. The eight-layer run
took 350.18 s for Newton initialization and independent cold verification,
and 297.09 s for the bounded thermal solution. Its verified flow and complete
thermal diagnostics are archived.
[Eight-layer result](archive/radial-refinement-004/r8-result.json).

The first nine-layer attempt stopped with exit 137 at 165.29 s while the
seven-layer thermal calculation was active. The standalone restart decreased
the assembled Newton residual from 1.300e-4 to 3.815e-5 across 18 accepted
steps in 920.20 s. Its maximum strict linear residual was 7.43e-15. This
record and checkpoint represent the initializer before the cold hydraulic
verification. Its first cold map took 36.09 s and returned a relative velocity
update of 2.137e-3 against the unchanged 2e-4 limit, despite a strict
linear residual of 8.20e-15. A 45-evaluation Anderson recovery took 430.21 s and ended with an update
of 1.508e-3 and maximum strict linear residual of 8.47e-11. Four unshifted
Newton steps took 177.16 s and reduced the scaled assembled residual from
3.815e-5 to 2.985e-5. Each line search accepted a step fraction of 0.125.
The nine-layer case remained at the hydraulic gate at that point. An eight-layer mesh
was added between the two finest geometries with the same axial, angular,
core, and physical controls. [Radial evidence and reproduction commands](archive/radial-refinement-004/).

The continuation from the independently verified eight-layer field completed
13 Newton steps and two cold maps in 510.66 s. Its scaled Newton residual
was 1.532e-5 and the last cold velocity update was 4.237e-4. The maximum
strict linear residual was 8.05e-15 and the returned mass balance passed.
The nonlinear velocity update remained above 2e-4, so this recovery
produced a better initializer and no nine-layer thermal result.
[Eight-to-nine-layer recovery](archive/radial-refinement-004/r9-from-r8.json).


The next bounded continuation from that initializer satisfied the full
nine-layer hydraulic gate after 17 strict cold-start evaluations in
147.37 s. The relative update was 1.9861e-4 against 2e-4, the maximum
original-system linear residual was 3.24e-11, and the returned mass
imbalance fraction was 9.70e-14. This is a steady hydraulic result. Its
bounded thermal solve took 383.87 s and converged the unfloored nonlinear
scalar residual to 8.93e-9. The interior temperature and wall-gradient
gates still failed. The [nine-layer full result](archive/radial-refinement-004/r9-result.json)
contains the matched profiles and discretization diagnostics.
