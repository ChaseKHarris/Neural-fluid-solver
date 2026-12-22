# 004 — matched three-dimensional steady single heated wire-wrapped pin

**Status: verification in progress; neither mesh family is qualified.** This is a new mesh-convergence benchmark, not a comparison to the archived unconverged solution. `case.json` is the shared physical specification; the canonical case hash is `fd9b847d712c50af5b23d0142313b1c6f3c09d902f80c9e17c2a10a188ee87f6`.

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


## 19. Completed recovery campaigns and next numerical initializer (20 December)

The completed [refinement gate](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49878538414) selected **neither family** ([assessment](archive/run-49878538414/ASSESSMENT.md), [machine-readable gate](archive/run-49878538414/assessment.json)). The fresh-factor [retry](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49902709357) likewise failed the original steady hydraulic gate despite strict linear solves. These are unqualified results on the original case, not timing or mesh-convergence comparisons.

| Case | Last scaled Newton residual | Last relative hydraulic update | Outcome |
|---|---:|---:|---|
| Quadratic T0/20°, fresh LU | 0.00983939 | 0.00845865 | 160 strict solves; failed (6543.58 s) |
| Quadratic T1/20° | 0.03458990 | 0.0775282 | wall budget |
| Quadratic T0/10° | 0.17264326 | 0.107202 | wall budget |
| Legacy T2/10° | 0.01884071 | 0.02010761 | wall budget |

The relative update requirement remains 0.0002. Fresh LU did not resolve nonlinear stagnation. The next experiment initializes the steady solver by adaptive viscosity homotopy: accept intermediate Newton roots only at scaled residual below 1e-9, decrease artificial viscosity toward the exact original value, and backtrack on failure. This is strictly an initialization procedure, not a material or boundary-condition change to the benchmark. The solver restores the original liquid before the independent strict steady hydraulic solve; the existing thermal, physical and mesh gates still apply. No transient calculation, intermediate qualified result, or entrance-case substitution is permitted. The original coarse quadratic and legacy T2/10° are tested first; further independent refinements are conditional on genuine convergence.

Original downloaded ZIP SHA256 values (independently recomputed against GitHub metadata):

- Gate 17068095944: `f4f8b3611aa22253faa2875cc940d4b7f103b8cdc2e8e6aa361eb575d9279b67`
- Fresh LU 17056774952: `2ee86401b0910ec03168f691d24c3abead9bdfaa4f7e59cc2c5e50e057e8fabd`
- Quadratic T1/20° 17068095893: `16df4d4e1825bf0a3e8bd7e237ef10f80f46645ea0ad551d8c264eedffb56649`
- Quadratic T0/10° 17056729662: `94330e0e2620b98c84ba64f801a09ffa31ca840985939e61feacf44535dd96e2`
- Legacy T2/10° 17046904499: `4b06128a01b682e8789bf241c176cba62566ec1ed2a394caedb5399d078c3b76`

Individual JSON summaries are archived alongside the gate. The full fields, unqualified seeds and progress histories remain in the linked original Actions artifacts. No selected mesh or matched timing result is available.


## 20. Original-case legacy steady root recovered — 20 December

The [viscosity initializer workflow](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50685397764) returned its legacy T2/10° result. The intermediate factor 1.953125 failed; logarithmic backtracking to 2.47052942 recovered and reached the **exact original viscosity**. No artificial material is retained. The independent strict original-equation check passed in one iteration. The quadratic job remains in progress.

| Original-case T2/10° legacy | Result |
|---|---:|
| Nodes / six-node prisms | 57,120 / 103,818 |
| Target-viscosity Newton scaled residual | 1.20949e-10 |
| Independent strict velocity update | 1.19955e-10 |
| Maximum original strict linear residual | 1.88634e-10 |
| Mass imbalance fraction | 2.32004e-11 |
| Nonlinear conservative extremum-SUPG scalar residual | 8.30820e-9 |
| Physical heat imbalance | 0.05141% |
| Minimum temperature | 293.15 K to roundoff |
| Full pin wall-normal gradient mean / target | 8278.99 / 8333.33 K/m |
| Full gradient L2 error | 6.5585% |
| Peak pin rise | 1.716479 K |
| Bulk rise | 0.0326858 K |
| Pressure drop | 603.299 Pa |

This is an **individually admissible** original-case solution, not a mesh-converged reference. The exact [case record](archive/run-50685397764/legacy_t2_a36_inlet.json) and [two-directional-check records](archive/run-50685397764/legacy_transverse_a36_checks.json) are preserved. Artifact [17391969728](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50685397764/artifacts/17391969728), downloaded and SHA256 independently verified: `a90440ad1d64e7d954c4a8f2d11995b4d82013464525c94ee528a37dbb45dcc3`. The physical field, exact hydraulic restart, wall and velocity samples, initialization-only seed and progress CSV remain in this artifact.

The unchanged `assess.compare` function was run on the actual T0, T1, T2 at 10° samples (same case hash and mesh policy); the earlier two accepted fields were retrieved from the independently hash-verified gate ZIP 17068095944.

| Relative difference, normalized by finer mesh | T0→T1 | T1→T2 | Gate |
|---|---:|---:|---:|
| Peak pin rise | 13.05% | 8.81% | 1% |
| Pressure drop | 17.58% | 8.19% | 1% |
| Bulk rise | 0.205% | 0.125% | 1% |
| Pin gradient mean | 3.30% | 0.799% | 2% |
| Pin gradient RMS | 3.24% | 0.904% | 2% |
| Common wall local max / fine peak | 43.82% | 47.74% | 2% |
| Common velocity field RMS | 21.65% | 19.70% | 1% |

Both transverse checks fail. The bulk energy metrics and integrated gradient are becoming stable much earlier than local fields. The large velocity and hot-spot discrepancies could include differences between nonlinear steady branches or interpolation error, so an independent repeat of T1/10° from the new T2/10° root is planned alongside separate T3/10° transverse and T2/5° axial refinements. T2/20° and T1/5° recovery also remain relevant. The existing T1/10° field is retained and will not be silently replaced. All new fields must pass the strict original steady and physical tests; the neighboring field is only an initializer. No timing or cross-family comparison is valid yet.


## 21. Legacy repeatability and fine-run resource investigation (20 December)

The [legacy root-refinement workflow](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50697589148) has returned two numerical results and two runner failures. The T1/5° job remains active; the original quadratic homotopy job is also active.

| Original case | T1/10° repeat from T2 root | T2/20° repeat from T2/10° root |
|---|---:|---:|
| Nodes | 30,320 | 31,416 |
| Target-viscosity Newton residual | 1.10015e-10 | 4.28560e-11 |
| Independent strict relative update | 7.45092e-11 | 2.58084e-17 |
| Maximum strict linear residual | 5.82711e-11 | 6.45877e-10 |
| Scalar nonlinear residual | 8.89367e-9 | 4.28466e-5 |
| Scalar acceptance | pass | **fail** |
| Peak resident memory (KiB) | 6,851,576 | 6,386,416 |

The exact T1/10° mesh and case hashes match the earlier individual solution. With an independently interpolated fine-mesh initializer, its peak rise changes only 0.00156%, pressure drop 0.00397%, common velocity RMS 0.0381%, and wall maximum 0.541% of the peak. This repeat passes every existing comparison gate, supporting repeatability on this mesh rather than a different steady branch. It does not establish uniqueness or mesh independence. The large T1→T2 differences in Section 20 remain unresolved.

The T2/20° hydraulic solve was independently recovered, but the scalar Newton residual again stalls near 4.28e-5; this case remains rejected and is not used for refinement comparisons. The [downloaded case records and same-mesh check](archive/run-50697589148/) preserve this evidence. Artifact ZIP hashes independently matched GitHub: T1 repeat [17397031481](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50697589148/artifacts/17397031481) `d51380dd4811fb343ea2ff207fc987577bf01d509338d15bcd053db072d3d26f`; T2/20° [17395328283](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50697589148/artifacts/17395328283) `e4b88736e22f4edadf951f52b63a28481ae0f3bd83d9a5cd4110a8802693fc2e`.

The finer T3/10° job [156438855323](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50697589148/job/156438855323) generated 91,760 nodes and a 330,206-free-DOF system (25,998,954 nonzeros). Two strict Newton linear solves passed at 9.029e-11 and 1.089e-10 before runner shutdown (exit 143). T2/5° [156438855355](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50697589148/job/156438855355) generated 108,528 nodes and 386,178 free DOF (30,338,630 nonzeros), but the runner shut down during first Schwarz setup. Neither left a solution artifact. Both runners advertised 15 GiB RAM and 3 GiB swap. The exact shutdown cause is not yet proven; memory pressure from exact subdomain factors is plausible but not established by the logs. The new retry retains the same coupled full equations, strict true residual and nonlinear gates, with incomplete local Schwarz factors to reduce preconditioner memory, smaller Krylov restart, and separately uploaded mesh metadata and periodic resident/cgroup memory observations. It is an experiment, not a qualified comparison.


## 22. Quadratic homotopy stalled before original viscosity (20 December)

The remaining [quadratic T0/20° homotopy job](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50685397764/job/156400529469) completed its data collection but **failed** the physical-viscosity steady gate. Its last accepted artificial viscosity factor was 1.46246772924, with scaled Newton residual 5.92361e-12. Repeated attempts toward factor 1 either failed Newton line search or exhausted the wall budget. At original viscosity the last strict Picard update was 0.0197737 versus the required 0.0002. There were 229 strict fresh geometric LU solves (maximum relative residual 1.31759e-11); 10,891 s of 12,910 s elapsed was factor setup. No thermal solution was returned. The [exact original JSON](archive/run-50685397764/quadratic_t0_a18_inlet.json) and both unqualified initialization NPZs are preserved in artifact [17399058768](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50685397764/artifacts/17399058768), SHA256 independently verified `c08ebdb1378ff2b632eaee3732fcb8f582ac7a1feda91d0f8fb1efecefcd5a75`.

The next numerical recovery tests smaller logarithmic viscosity steps (ratio 1.08 instead of 1.6), plus a bounded secant predictor using two independently accepted intermediate roots. The predictor extrapolates velocity and pressure normalized by viscosity; it cannot itself pass any gate. Each root still requires Newton residual below 1e-9 and an independently strict original-material fixed-point check before any thermal qualification. One job resumes the actual last converged artificial-viscosity state (pressure divided by its recorded factor for initializer input, then rescaled to that same factor by the continuation), and another initializes the same quadratic T0/20° case from the independently admissible legacy T2/10° hydraulic field. A third tests the separately refined quadratic T0/10° at identical original physics using the legacy field solely as an initializer. The legacy field is not a quadratic reference or a substitute for any solve. No change to physical case files, gates, or transient calculations.

## 23. Legacy T1/5° hydraulic repeat (December 20)

[Run 50697589148, job 156438855027](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50697589148/job/156438855027) collected a rejected repeat of the original-case wall/inlet graded legacy T1/5° mesh (57,608 nodes, 103,800 cells; unchanged case hash). Initialization from legacy T2/10° did not reach the original-viscosity steady root. The factor-1.2 and factor-2.4 Newton attempts ended at scaled residuals 0.0215174 and 0.169596, respectively; the final original-material strict Picard update was 0.0360432 (required 0.0002). All 43 strict linear solves met the algebraic tolerance (maximum relative residual 5.94e-11); 18,438 Krylov iterations consumed 11,892.7 s of 12,991.1 s total. Peak RSS was 15,464,048 KiB (14.75 GiB). No temperature solution or qualification resulted. The job's successful completion denotes artifact collection only.

[Exact JSON](archive/run-50697589148/legacy_t1_a72_inlet.json); [artifact 17405460096](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50697589148/artifacts/17405460096) also retains the unqualified momentum initialization NPZ and solver progress CSV. ZIP SHA256 independently verified: `f06727f9debf663a59dd77b435cdb383e33539385d051ad3640024547b5c65be`. The earlier T1/5° hydraulic result remains the applicable scalar-recovery candidate; this unsuccessful repeat does not replace it. Neither mesh convergence nor the final paired comparison has been established. Lower-memory T3/10° and T2/5° hydraulic retries and quadratic continuation jobs remain in progress at this checkpoint.

The prior T1/5° and T2/20° thermal-only replays (run 49896459854) stalled at exact nonlinear residuals 2.357e-8 and 4.28466e-5. The recovery code previously demanded that a matrix-free generalized Newton **direction** satisfy the same very tight linear tolerance as a final FE solve, and discarded it silently otherwise. The next replay permits an inexact Newton direction only when its measured true relative Jacobian defect is bounded by an adaptive forcing factor (at most 0.2); it then independently requires strict decrease of the original, unfloored nonlinear FE residual. This is not a relaxation of any final algebraic/steady/physical gate: the final nonlinear threshold remains 1e-8, all frozen FE solves retain their strict linear tolerance, and no clipping, changed operator, or altered case is used. Recovery logs record direction defect, GMRES status, forcing and rejection reason. Three targeted direct local test invocations passed (directional derivative/conservation, exact final residual/Dirichlet, deliberate bad-direction rejection); the new workflow will run the focused pytest suite and replay the two existing mesh-hash-checked hydraulic fields from run 49878538414, without another momentum solve. No claim of actual mesh qualification is made pending the replay results.

## 24. Fine legacy memory retry and exact-scalar replay outcome (December 20)

Both original-geometry refinements in [run 50704079048](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50704079048) collected rejected data, not converged results. With local ILU and two-plane multiplicative Schwarz, peak RSS on the T2/5° mesh remained 15,515,308 KiB (14.80 GiB); the T3/10° mesh peaked at 10,284,240 KiB (9.81 GiB). Neither returned a temperature field.

| Legacy mesh | Nodes / elements | Observed momentum outcome | Elapsed s |
|---|---:|---|---:|
| T2/5° | 108,528 / 199,650 | No accepted viscosity root, last strict Picard update 0.0460132; 13 strict solves max relative linear residual 3.302e-11; unqualified seed | 13,042.47 |
| T3/10° | 91,760 / 168,948 | Four failed strict linear solves, 14,341 total iterations; preconditioned and true residual NaN in logs; no seed | 13,586.66 |

[Exact T2/5° JSON](archive/run-50704079048/legacy_t2_a72_inlet.json), [exact T3/10° JSON](archive/run-50704079048/legacy_t3_a36_inlet.json). Independently verified ZIP SHA256: [17406514573](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50704079048/artifacts/17406514573) `4292882bdb48ec5e09f87a0a2a76c4452bbc9999483326e59be2721f7c9da679`; [17408147198](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50704079048/artifacts/17408147198) `a9509a6b6f324356fda049ebdc0edee1e8ae8ef38d32f09f2e11db459b540e47`. T2 archive includes the unqualified seed and progress CSV; T3 includes progress CSV only. The next T3 retry uses an optional overlap-weighted additive Schwarz preconditioner (lower storage, no sequential amplification of local corrections), with explicit nonfinite checks and small viscosity continuation steps. The unrestricted global equation and its strict residual gate are unchanged; additive Schwarz may converge more slowly and remains experimental.

The [scalar replay run 50724728162](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50724728162) passed its focused tests and completed both replays on the original verified hydraulic fields, but neither passed the exact nonlinear scalar gate of 1e-8:

| Legacy mesh | Exact nonlinear residual | Newton accepted steps | Last failure | Wall gradient L2 error | Heat imbalance |
|---|---:|---:|---|---:|---:|
| T1/5° | 1.792463159e-8 | 12 | line search | 3.386% | 0.0100% |
| T2/20° | 4.290029141e-5 | 18 | line search | 8.518% | 0.1372% |

The Newton directions themselves met their measured forcing bound; the accepted step lengths shrank to about 1e-7. This points to nonsmooth detector/active-set behavior rather than failure to solve the frozen FE matrix (maximum strict linear residuals 6.245e-10 and 9.550e-10). The next scalar attempt uses temporary smooth edge absolute values and maxima in a continuation down to zero smoothing, with consistent derivatives. **Only the exact unsmoothed residual on the original unfloored equation can qualify**, and it is independently recomputed on the best candidate. The original FE discretization, steady and physical gates, no-clipping policy and case hash are unchanged. Temporary smoothed solutions are merely initializations. Direct local checks passed for exact and smooth derivatives, conservation, final exact residual, deliberate bad-direction rejection, and additive Schwarz linearity/global residual. CI focused tests and full-mesh replays remain required.

[Exact T1/5° JSON](archive/run-50724728162/legacy_t1_a72_inlet.json), [exact T2/20° JSON](archive/run-50724728162/legacy_t2_a18_inlet.json). Independently verified ZIP SHA256: [17406985500](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50724728162/artifacts/17406985500) `73fd948873063389cacc59b52de5380b51c5e9844cbc79974faef0bf3fa4af5c`; [17405629273](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50724728162/artifacts/17405629273) `fc02531ea621e6ae515414bd7af6da6c8deb9be74ba19e618c96dd3ca9b8fa30`. Both archives retain the rejected temperature fields and original hydraulic NPZs. The general test workflow reported 254 passed and two pre-existing direct-invocation configuration test failures (path10/path11). Quadratic small-step continuation is still running. No independent mesh pair or timing comparison is qualified.

## 25. Scalar recovery succeeds, axial checks fail; quadratic continuation stalls (20 December)

The [zero-smoothing scalar replay](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50731669407) passed the focused tests and recovered both previously rejected temperature fields. Temporary smoothed detector residuals were never used for acceptance. The returned matrix and residual were recomputed on the exact unfloored, unsmoothed original operator, with the original verified momentum fields and case.

| Original legacy case | T1/5° | T2/20° |
|---|---:|---:|
| Nodes / elements | 57,608 / 103,800 | 31,416 / 55,902 |
| Independent strict momentum update | 1.97226e-4 | 2.67904e-17 |
| Exact nonlinear scalar residual | 5.07897e-9 | 9.27842e-9 |
| Minimum temperature (K) | 293.15 to roundoff | 293.15 to roundoff |
| Heat imbalance | 0.0100% | 0.1372% |
| Mass imbalance fraction | 8.15e-12 | 2.95e-13 |
| Pin gradient L2 error | 3.3859% | 8.5188% |
| Peak pin rise (K) | 1.723817 | 1.367905 |
| Bulk rise (K) | 0.0327860 | 0.0324488 |
| Pressure drop (Pa) | 634.375 | 689.945 |

Both are **individually admissible, not mesh-converged**. [T1/5° JSON](archive/run-50731669407/legacy_t1_a72_inlet.json), [T2/20° JSON](archive/run-50731669407/legacy_t2_a18_inlet.json). The full field/wall samples and hydraulic archives were downloaded and individually SHA256 verified: [17409154195](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50731669407/artifacts/17409154195) `339b9d61c13c6bf25da856972ed2061017a1100af662f830b8b6ee2fc3e5f3bb`; [17408952397](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50731669407/artifacts/17408952397) `3488408d99be6ffa9a0521499d5ee54c3efa5a913214983cc58d8e24e5cb28ae`.

The unchanged `assess.compare` was run on these and the previously accepted T1/10° repeat and T2/10° original-root samples (downloaded again and SHA256 checked, same exact case hash and all individual acceptance checks passed). The [full actual axial comparison records](archive/run-50731669407/axial_checks.json) show:

| Difference normalized by fine mesh | T1: 10→5° | T2: 20→10° | Gate |
|---|---:|---:|---:|
| Peak pin rise | 9.20% | 20.31% | 1% |
| Bulk rise | 0.181% | 0.725% | 1% |
| Pressure drop | 2.888% | 14.36% | 1% |
| Mean gradient | 0.288% | 0.142% | 2% |
| RMS gradient | 0.230% | 0.0063% | 2% |
| Common wall local max / fine peak | 26.02% | 31.98% | 2% |
| Common velocity RMS | 3.266% | 9.524% | 1% |

Both fail the independent axial checks. In particular close bulk/gradient integrals do not demonstrate local thermal or velocity convergence. T3/10° additive Schwarz remains in progress. T2/5° still requires recovery.

The [quadratic small-step run 50710773904](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50710773904) returned all three cases as rejected initialization data. It found two similarly stalled 20° continuations near viscosity factor 1.42, despite strict direct solves; the near-singular/fold interpretation is a hypothesis, not proof of nonexistence of a steady solution.

| Quadratic case | Nodes / cells | Last accepted artificial viscosity factor | Failure | Peak RSS KiB | Elapsed s |
|---|---:|---:|---|---:|---:|
| T0/20° resume | 29,050 / 4,992 | 1.420864 | Original fixed-point update 0.00946753 | 4,210,940 | 12,127.88 |
| T0/20° legacy warm | 29,050 / 4,992 | 1.426645 | Wall budget; original update 0.02928715 | 4,240,984 | 12,931.14 |
| T0/10° legacy warm | 49,966 / 8,736 | 16.592593 | Axial GMRES true-residual failure | 8,305,428 | 13,032.61 |

[Resume JSON](archive/run-50710773904/quadratic_t0_a18_inlet_smallstep.json), [20° legacy warm JSON](archive/run-50710773904/quadratic_t0_a18_inlet_legacywarm.json), [10° legacy warm JSON](archive/run-50710773904/quadratic_t0_a36_inlet_legacywarm.json). Exact artifact ZIPs were independently SHA256 verified: [17410131316](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50710773904/artifacts/17410131316) `522881b2f35f1c181a8d173d41201bfad5eccd512a8a402330bb0111168cab99`, [17410642234](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50710773904/artifacts/17410642234) `39bcf4ff04315823242db475e9244eb07d2f6da8ea2b25bee3f03a565fb7a39a`, [17409404632](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50710773904/artifacts/17409404632) `4d81efa7bc89ced9ee4afe8ee5d0b649e105c26e3b286b438d8c3e15ff88dab7`. The homotopy NPZs are unqualified; none has solved temperature.

Next quadratic recovery tests original-material Newton starting from the best available unqualified original-material T0/20° iterate and a separate T0/10° continuation from its accepted artificial-material root. An optional row-scaled velocity-diagonal shift regularizes difficult Newton **directions only**, leaving pressure/continuity unshifted. Every accepted step must decrease the exact original stage residual; final original-material steady and thermal gates remain unchanged. The geometric direct factors are reused as Krylov preconditioners with fallback to fresh LU and the unchanged true linear residual threshold. The 10° memory requirement is not yet measured for this direct-factor configuration; the workflow records capacity/RSS. No transient equation is introduced, and no changes to the shared physical case or acceptance gates are made. A targeted local velocity-shift algebra test passed; CI derivative and continuation tests remain required.

## 26. First original-material quadratic hydraulic root (21 December)

[Run 50739173778, job 156570446149](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50739173778/job/156570446149) recovered the T0/20° full mixed-pressure quadratic steady hydraulic solution from the rejected original-material iterate, with **no artificial viscosity retained**. All seven accepted Newton directions actually used zero shift: the improved initializer and reusable geometric LU were sufficient. The independent strict original-material fixed-point and mass checks passed.

| T0/20° original quadratic case | Actual result |
|---|---:|
| Nodes / elements | 29,050 / 4,992 |
| Newton scaled FE residual | 2.12673e-11 |
| Independent strict update | 0 |
| Maximum strict original linear residual | 8.87560e-11 |
| Independent mass imbalance fraction | 3.30638e-16 |
| Momentum linear solves / fresh factors / reuses | 8 / 1 / 7 |
| Total elapsed (including thermal) | 174.38 s |
| Peak RSS (KiB) | 4,840,328 |
| Exact nonlinear extremum-SUPG scalar residual | 9.95334e-9 |
| Minimum nodal temperature rise | 0 K |
| Minimum of nodes, quadrature and wall samples | 293.142064 K (**fails** 293.149 K floor) |
| Full pin gradient L2 error | 37.8237% (**fails** 10% gate) |
| Heat imbalance | 0.49405% |
| Peak pin rise | 1.126138 K |
| Bulk rise | 0.0325672 K |
| Pressure drop | 696.116 Pa |

The scalar nonlinear algebraic gate passes, but nodal boundedness alone is insufficient for the curved quadratic interpolant. This is a **hydraulically admissible, thermally rejected coarse pilot**, not a mesh-qualified solution. The reported runtime is not a matched comparison. [Exact JSON](archive/run-50739173778/quadratic_t0_a18_inlet_shifted.json), [full field, wall samples, progress and hydraulic NPZ artifact 17412425416](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50739173778/artifacts/17412425416); ZIP retrieved and SHA256 independently checked `2e86ae96e84b7ff493b9429e9d72253b146ee3bcc6b0aa7b94fbbf59b74ab63b`.

The next campaign uses that exact original-material hydraulic root **only as initialization**, interpolated independently onto T0/10°, T0/5° and T1/20° meshes (same original case, mixed-pressure quadratic formulation and curved mesh certification). All three must solve their own unrestricted steady equations, and the identical extremum-SUPG and physical gates remain in force. T0/10° homotopy and legacy T3/10° additive retry are still active. The new direct-factor fine meshes may exceed available runner memory; independent metadata and memory sampling are retained before allocation. No qualification is implied. A separate scalar replay on the coarse saved hydraulics records actual nodal, quadrature and wall minima, position of minimum, negative-quadrature count and affected volume fraction, and tests existing consistent scalar options as diagnostics only. Mixed-pressure replay setup is now explicitly restored from the stored case record. This does not alter the discrete equations, temperature values, physical gates or required common final scheme; separately tested candidate schemes cannot be compared as verified models. The updated scripts compile; full runtime tests await CI.


## 27. Scalar replay and measured direct-factor memory limit (21 December)

[Run 50747025775](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50747025775): the T0/20° hydraulic root scalar replay independently located the minimum of the full quadratic temperature interpolant. All four scalar options remain rejected; none is a qualified thermal field.

| Scalar diagnostic | Nodal minimum (K) | Quadrature minimum (K) | Full pin gradient relative L2 error | Final scalar residual |
|---|---:|---:|---:|---:|
| Extremum SUPG | 293.150000 | 293.142064 | 37.82% | 9.9533e-9 |
| Crosswind SUPG | 292.743705 | 292.927026 | 19.01% | 5.2370e-3 |
| Streamline SUPG | 292.594986 | 292.742251 | 18.76% | 2.1910e-14 |
| Strong SUPG | 292.519681 | 292.656953 | 19.70% | 2.3724e-14 |

The unchanged temperature floor is 293.149 K and the full pin gradient gate is 10%. The extremum solution's minimum is in cell 9 at (3.289333, 1.941356, 0.009940) mm, just 9.94 µm downstream of the inlet. There are 335 quadrature points below the floor, representing 0.0051903% of fluid volume by quadrature weight; the wall minimum is the imposed inlet temperature to roundoff. This identifies an intra-element overshoot of a nodally bounded field, not a reason to omit any quadrature or wall samples. Crosswind also failed nonlinear convergence. Neither acceptance nor case definition has changed. [Exact diagnostic JSON](archive/run-50747025775/quadratic_t0_a18_inlet_shifted.json); [complete scalar artifact 17415429562](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50747025775/artifacts/17415429562), retrieved and SHA256 verified `669db84ca721710f2813ba7383e6947326ae1e66acf0c66d9214e432040149e5`.

The independent T1/20° mesh has 59,900 nodes, 10,560 elements, 25 field planes and 12 axial elements; its [metadata](archive/run-50747025775/quadratic_t1_a18_mesh_metadata.json) and [mesh artifact 17414393809](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50747025775/artifacts/17414393809) (SHA256 verified `9a8d22542d4176f5736e509b73b94b3bc3ff266b12ad822106f0880eab8ca8a7`) were saved before momentum allocation. [Job 156595060798](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50747025775/job/156595060798) reached a reused LU-GMRES Newton direction with 0.2131374 true residual after 180 iterations, then attempted fresh direct LU of 163,358 DOFs and 28,496,439 nonzeros. The runner's last memory sample showed 15,854 of 15,983 MiB RAM used, 128 MiB available, and all 3,071 MiB swap used; 22 seconds later the runner reported shutdown. This is evidence of memory exhaustion coinciding with the direct factorization, not a measured OOM exit code. No solved field was uploaded. The other two root refinements and prior legacy/continuation jobs remain active.

A separate T1/20° retry therefore uses additive axial Schwarz with local ILU (two planes per block, one overlapping plane, drop 1e-4, fill 6), retaining geometric ordering, the same original-material initializer and exact residual gates, and disabling direct fallback. This trades factorization memory for Krylov effort; it is not yet a demonstrated successful configuration. The workflow preserves independent mesh metadata and monitors capacity. Fine-mesh hydraulic and thermal convergence remain open; if undershoot persists, a conservative bounded high-order scalar correction must be evaluated on identical cases and common scheme before comparison.


## 28. Low-memory refinement outcomes and corrected retry (21 December)

Three additional jobs have returned rejected data:

* [T1/20° quadratic additive retry, run 50755554269](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50755554269): the workflow incorrectly combined geometric ordering with incomplete local factors. The existing preconditioner explicitly requires exact local factors with geometric ordering. All six attempts failed during setup (zero Krylov iterations); initial Newton residual 0.1510595 was unchanged. Peak RSS 3,667,340 KiB, elapsed 76.68 s. This is a configuration error, **not** evidence that additive ILU cannot solve the case. [JSON](archive/run-50755554269/quadratic_t1_a18_inlet_root_schwarz.json), [unqualified seed and logs artifact 17417969436](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50755554269/artifacts/17417969436), retrieved SHA256 `04926edfdcc2774b00ab0370ec8cf0f1fe00433c4a3a80f66e131e0bd21327f8`.
* [T0/5° quadratic direct refinement, job 156595060897](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50747025775/job/156595060897): 91,798 nodes, 16,224 elements. After a reused 180-iteration LU-GMRES direction stopped at true relative residual 0.06449, fresh direct factorization of 244,708 DOFs and 42,809,987 nonzeros began. Previous memory sample had 101 MiB available of 15,983 MiB RAM; next sample had 331 MiB available and 2,234 MiB swap used. Runner shutdown 30 seconds after that sample. No solved-field artifact; this is evidence of severe memory pressure during factorization, not an explicit OOM exit code. [Mesh JSON](archive/run-50747025775/quadratic_t0_a72_mesh_metadata.json), [mesh artifact 17414821925](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50747025775/artifacts/17414821925), retrieved SHA256 `020e66725f6ed86be91d17a7c72579a25961c020a451ec0601a05fe616799d34`.
* [T3/10° legacy additive retry, run 50731669415](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50731669415): 91,760 nodes, 168,948 cells. The 9.6× artificial-viscosity stage reached scaled residual 4.966e-11, followed by nine accepted decreasing stages through 4.802390084462004× (residual 1.027e-10). The next 4.4466574856× stage failed the strict linear residual gate; the subsequent original-material strict solve failed after 3,600 iterations with true residual 1.272. Peak RSS 9,628,372 KiB, 12,367.56 s elapsed, no swap at last sample. Its saved homotopy NPZ is explicitly unqualified and includes no solved temperature. [JSON](archive/run-50731669415/legacy_t3_a36_inlet.json), [artifact 17419937965](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50731669415/artifacts/17419937965), retrieved SHA256 `76721ac42603d37e67fccab327ff7b4a03bfaf9368720c51319d5b8b637366ce`. The memory reduction relative to exact factors is useful but cannot be interpreted as convergence.

The corrected quadratic retry uses separate compatible configurations: additive two-plane ILU (COLAMD, no geometric flag) on T1/20° and T0/5°, plus additive geometrically ordered **exact local factors** on T1/20°. Both retain every mixed-pressure DOF, unchanged strict residual gates and original-case initializer. The legacy T3/10° retry starts from the archived 4.802390084462004× accepted artificial-viscosity root, with pressure normalized solely for continuation initialization; smaller factor steps (1.04) and shifted Newton directions may recover the target root, but the independent original-material solve is still mandatory. The independent T2/5° axial refinement retries original-material shifted Newton from the T2/10° hydraulic seed using additive ILU. No direct fallback, geometry, heat-flux or tolerance changes. The two prior T0/10° jobs remain active. These configurations are not yet measured or qualified.


## 29. Original-material target approached; release stale factors before replacement (21 December)

[Quadratic T0/10° continuation, run 50739173778](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50739173778/job/156570446170) recovered ten accepted artificial-viscosity stages from 16.59259259× down to 1.114064494504575×, with the latter reaching scaled Newton residual 5.04267e-11. At target viscosity the nonlinear residual stalled at 7.957715e-5 after 24 Newton iterations (last accepted step 0.00048828125). The subsequent original-material fixed-point solve exhausted its wall budget at iteration 137, relative update 0.00620665. All 256 strict momentum linear solves passed (maximum actual relative residual 4.16025e-10; 29 setups, 227 reuses). Total elapsed 12,910.60 s; peak RSS 14,217,124 KiB. Both saved NPZs are unqualified initializers only; no temperature is present. [Exact JSON](archive/run-50739173778/quadratic_t0_a36_inlet_shifted.json), [artifact 17423874300](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50739173778/artifacts/17423874300), retrieved SHA256 `a055d587c8fa14a18c974d10829baa96daf3fd0d6ee09a0b156ca815a570e66b`. Retry the exact target viscosity from the last original-material iterate and, separately, from the accepted 1.114064494504575× root with smaller log steps (1.02); the first attempt is not evidence of nonexistence of the original steady root.

The [T1/20° exact-geometric additive Schwarz job 156652968950](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50764862548/job/156652968950) reached 640 Krylov iterations at true residual 1.850464, then attempted fresh setup (163,358 DOFs, 28,496,439 nonzeros). RAM usage increased from 12,052 to 15,725 MiB (257 MiB available), swap from zero to 1,823 MiB; runner shutdown followed 14 seconds later. [Metadata JSON](archive/run-50764862548/quadratic_t1_a18_mesh_metadata.json), [mesh-only artifact 17422630586](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50764862548/artifacts/17422630586), retrieved SHA256 `c26b6e1cbd427cbf3cf80bc17bd5f5c6120888bf6cce7c3d59e2ce915ba9068d`. Other additive ILU jobs and the root-based T0/10° direct solve remain active.

Inspection found a concrete memory-lifetime issue in the shared linear solver: removing a rejected cached factor does not release its storage if the local LinearOperator still owns its bound solve/matvec. A new factor was being allocated while that reference remained live. The fix explicitly releases local references before rebuilding both direct LU and iterative Schwarz/Schur/ILU preconditioners. No matrix coefficients, ordering, convergence tolerances, fallback logic or FE equations change. Two targeted local lifetime regression checks (geometric LU and additive Schwarz) passed with forced stale-factor rejection, weak-reference confirmation of destruction before the new constructor, and strict true residual checks of both solves. The tests are also run on CI before the new jobs. This may reduce peak memory when rebuilding, but does not prove a single fresh factor fits; retry the two previously memory-limited quadratic direct refinements and measure actual capacity. Existing jobs remain unchanged. All qualification gates and physics are preserved.


## 30. Refined original-material retries and incomplete-factor pivot recovery (21 December)

Two additional recovery jobs completed as **rejected** data (unchanged original case):

| Case / job | Final Newton residual | Final independent steady update | Peak RSS (KiB) | Elapsed (s) |
|---|---:|---:|---:|---:|
| Quadratic T0/10°, [156595060756](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50747025775/job/156595060756) | 0.002453186 | 0.017382798 | 15,586,952 | 12,914.53 |
| Quadratic T1/20°, [156652968467](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50764862548/job/156652968467) | 0.007530248 | failed linear solve | 9,947,812 | 6,536.60 |

The T0/10° direct-from-coarse-root calculation passed all 199 strict linear solves (maximum actual relative residual 9.4364e-10) but exhausted its wall budget. Its residual is worse than the separately attempted viscosity continuation near target; both are unqualified. [JSON](archive/run-50747025775/quadratic_t0_a36_inlet_root.json), [artifact 17428742115](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50747025775/artifacts/17428742115), retrieved SHA256 `d054131249125e5627051d74eae58e3d8ebd456f94d67c0511f1bcf6661ec1f1`. The T1/20° additive ILU reduced the initial merit from 0.15106 to 0.00753 through 36 accepted Newton steps, but the iteration-37 direction trials encountered repeated local incomplete-factor singularities; the final original-material linear solve failed. 87 strict solves attempted, 50 failed; the successful solves' maximum relative residual was 7.8130e-10. The last successful preconditioner had 13 subdomains and 174,112,259 factor nonzeros. [JSON](archive/run-50764862548/quadratic_t1_a18_inlet_root_schwarz_ilu.json), [artifact 17430721156](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50764862548/artifacts/17430721156), retrieved SHA256 `cbb20d822ef7a0f27405c4f3d91e008d998476a2054beadec3068ba33c2d7278`. Both artifacts contain momentum seeds only, no solved temperature.

The T0/5° additive ILU job [156652968852](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50764862548/job/156652968852) failed its 640-iteration direction (true relative residual 0.10395), then began rebuilding the 244,708-DOF preconditioner. Last memory sample: 94 MiB available of 15,982 MiB, swap 2,674 of 3,071 MiB used; shutdown followed 6 s later. [Mesh metadata](archive/run-50764862548/quadratic_t0_a72_mesh_metadata.json), [artifact 17421906911](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50764862548/artifacts/17421906911), retrieved SHA256 `5a67e437ca1e81b57101b49184fb817883d9fef5f80530a2c9c83698d19912b6`.

The T0/5° direct retry after factor-lifetime correction [156686827701](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50775013804/job/156686827701) passed the two focused tests on CI (2 passed in 0.53 s), built the first LU and failed the reused direction at true residual 0.06449. Fresh LU (244,708 DOF / 42,809,975 nonzeros) began; the final sample showed 109 MiB available of 15,983 MiB RAM and 2,301 MiB swap used. Runner shutdown followed 26 s later. [Mesh metadata](archive/run-50775013804/quadratic_t0_a72_mesh_metadata.json), [artifact 17426488012](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50775013804/artifacts/17426488012), retrieved SHA256 `843e1f6dcd21b2c575dd821013508800f9986937e78e9fa3aab35ebf840db73b`. No T0/5° solved-field artifact. Thus stale-factor release alone does not suffice for this fine direct solve on the standard runner; these shutdowns coincide with severe memory pressure but do not report a formal OOM exit code.

The next optional incomplete-factor recovery retries **local preconditioner pivots only** after a failed unshifted ILU, adding signed row-scale diagonal shifts of 1e-7, 1e-6 or 1e-5. A successful unshifted factor is unchanged. The outer matrix, RHS, original residual and acceptance criteria remain unmodified. The number of shifted blocks and maximum shift are reported. A targeted local test forced a pivot failure, confirmed only the preconditioner diagonal was modified, and achieved original-system relative residual below 1e-9; the test is required on CI. Use the T1/20° saved iteration-37 initializer and separate T0/5° root-based initialization with smaller fill (3 rather than 6) and augmented LGMRES to address memory and restart stagnation. These are numerical experiments rather than evidence of convergence. The two target T0/10° retries, the T1/20° direct lifetime-corrected retry and the two legacy refinements remain active; no entry is qualified.


## 31. Fine-mesh pivot and resource outcomes; disk-backed direct trial (21 December)

[Quadratic T0/5° pivot-recovery job 156721663277](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50785266168/job/156721663277) passed three focused CI tests (3 passed in 0.66 s) and completed artifact collection. The mesh remained 91,798 nodes and 16,224 elements. Two local ILU setups succeeded, with the last reporting 40 subdomains, 181,304,106 factor nonzeros, and four shifted blocks at 1e-7. Four setups nevertheless encountered singular local factors. All six strict global linear attempts failed; the LGMRES original-system relative residuals remained near unity (1.0000214, 1.0000021, 1.0000000, 1.0000000). No Newton step was accepted (merit 0.2739861745); elapsed 2,107.99 s, peak RSS 10,862,704 KiB. This is lower memory than the direct trial, but does **not** demonstrate a useful preconditioner at this resolution. [JSON](archive/run-50785266168/quadratic_t0_a72_inlet_pivot.json); [artifact 17432298966](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50785266168/artifacts/17432298966), retrieved SHA256 `f1012071c8b19593ef76b7f671f6c6b52846d986a8d2888fee35ea707b833e16` contains only the unqualified initializer and progress.

[Legacy T2/5° additive retry job 156652968727](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50764862548/job/156652968727) reached 1,800 Krylov iterations at true residual 9.872e-7, then began rebuilding the 386,178-DOF, 30,338,630-nonzero preconditioner. The final memory sample showed 85 MiB available of 15,982 MiB and 2,824 MiB of 3,071 MiB swap used; shutdown followed five seconds later. This job preceded the stale-factor release correction. [Metadata](archive/run-50764862548/legacy_t2_a72_mesh_metadata.json), [mesh artifact 17422171440](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50764862548/artifacts/17422171440), retrieved SHA256 `704083dad76d5d2aed343559a62f206b8c1327d5178ee5596469ac44f76df456`. No solution or restart artifact was uploaded.

Because the fine direct SuperLU and incomplete-factor routes have repeatedly run into memory/conditioning limits, the next separate experiment uses an optional disk-backed MKL PARDISO factorization through PyPardiso, not an external CFD solver. The original full FE matrix is retained with two-sided equilibration; all full original-row residual checks, nonlinear and physical gates remain in place. The optional backend uses one thread, a 4,096 MB configured PARDISO core-memory limit, disk-space monitoring, explicit factor release and strict smoke-test residual validation before starting the unchanged quadratic T0/5° and legacy T2/5° cases. This limit applies to PARDISO storage, not total FE memory, and disk I/O may severely affect performance. No result or resource sufficiency is implied; the optional binding is not installed in the local development environment, so the Python code compiles but actual MKL execution must pass CI first. [Intel OOC documentation](https://www.intel.com/content/www/us/en/developer/articles/training/how-to-use-ooc-pardiso.html), [PyPardiso wrapper API](https://github.com/haasad/PyPardiso/blob/master/pypardiso/pardiso_wrapper.py). The existing T1/20° pivot/direct jobs, T0/10° target retries and legacy T3/10° continuation are still active. No time-to-solution comparison is valid yet.


## 32. Saved Newton states and targeted disk-backed resumes (21 December)

Two more jobs completed **artifact collection only**, not verification:

| Case / job | Last accepted initializer | Peak RSS (KiB) | Elapsed (s) |
|---|---|---:|---:|
| Quadratic T1/20°, [156721662807](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50785266168/job/156721662807) | Original-material Newton merit 0.00719815903 | 9,430,280 | 4,216.79 |
| Legacy T3/10°, [156652968744](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50764862548/job/156652968744) | Artificial-viscosity factor 3.94721458765, Newton merit 7.63866e-10 | 15,541,152 | 12,221.07 |

The quadratic pivot retry accepted one Newton step (full step, shifted direction 10), decreasing merit from 0.007201935636 to 0.007198159031. Subsequent direction trials failed or did not decrease the merit. Of 12 strict linear attempts, nine failed; the maximum successful true residual was 5.52839e-11, with 331 LGMRES outer iterations. The last successful factor had 173,792,617 nonzeros; its zero shifted-block count describes that factor only, not all failed setups. [JSON](archive/run-50785266168/quadratic_t1_a18_inlet_pivot.json), [artifact 17436235980](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50785266168/artifacts/17436235980), ZIP SHA256 `709f7ecf23eee6531b77e6324ede488943a6512e7bded3c231edb5ba4400457d`.

The legacy 91,760-node/168,948-cell continuation lowered artificial viscosity from 4.802390084462004 through factors 4.6177, 4.4401, 4.2693, 4.1051 and 3.9472145876516533. The next trial at 3.7953986419727435 failed (merit 9.224095161399612e-5); the independent original-material strict solve also failed. Of 27 strict attempts, seven failed; maximum successful relative residual 2.25156e-10; 25,876 Krylov iterations, 13 setups and 14 reuses. [JSON](archive/run-50764862548/legacy_t3_a36_inlet_shift_resume.json), [artifact 17436933529](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50764862548/artifacts/17436933529), ZIP SHA256 `a3f5c3620373207a31fef2d629e62c2e21e0a5599b6d8f6edf076590f0aae0ee`.

Both saved NPZs lack solved temperature; the legacy one explicitly has qualified=false. Neither qualifies for mesh comparison. The original OOC T0/5° and T2/5° jobs have uploaded mesh metadata after their required smoke tests, but their full solves are still active. A separate OOC campaign retries T1/20° and T3/10° from the above saved states, with exact case/mesh identity checks, no modification of the equations or gates. The legacy restart divides the stored pressure by the accepted viscosity factor **only as initialization**, because continuation rescales it at its first trial; then independently attempts continuation to factor 1 with step ratio 1.10 and secant prediction. The quadratic restart uses the latest original-material Newton state. Both initializer validation paths were exercised locally on the retrieved files. No claim of OOC memory sufficiency, hydraulic success, thermal convergence or comparative timing is made.


## 33. Near-target recovery outcomes and regenerated-mesh identity (21 December)

All three direct-LU recovery jobs completed artifact collection, but exhausted their hydraulic wall budgets. None produced a qualified hydraulic or thermal field.

| Case / job | Last nonlinear result | Strict linear solves / failed | Maximum successful true residual | Peak RSS (KiB) | Elapsed (s) |
|---|---|---:|---:|---:|---:|
| Quadratic T1/20° [156686828371](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50775013804/job/156686828371) | Newton 0.01123094; steady update 0.06153115 | 55 / 0 | 4.71370e-10 | 13,232,676 | 12,959.21 |
| Quadratic T0/10° [156686828283](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50775013719/job/156686828283), continuation | Last artificial-viscosity root factor 1.0708040124; steady update 0.005882589 | 225 / 0 | 9.70397e-11 | 9,900,280 | 12,914.27 |
| Quadratic T0/10° [156686828952](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50775013719/job/156686828952), original material | Newton 2.02024765e-5; steady update 0.0008992964 | 143 / 0 | 9.92842e-10 | 10,491,452 | 12,933.82 |

The T0/10° continuation accepted factors 1.1140644945, 1.0922200927 and 1.0708040124 (last merit 2.27153e-11), but failed at 1.0498078553 (merit 1.96147e-5) and 1.0602539619 (8.69954e-6). The original-material run reached a smaller steady update than the other recovery jobs, but still missed the unchanged hydraulic gate; its saved NPZ is the last steady iteration, not the earlier Newton state. Preserve the Newton initializer separately in subsequent jobs rather than allowing its only copy to be overwritten by Picard checkpoints.

Exact retrieved JSONs and artifact ZIP checksums:
- [T1/20° JSON](archive/run-50775013804/quadratic_t1_a18_inlet_root_release.json), [artifact 17442571230](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50775013804/artifacts/17442571230), SHA256 `64e32041a83b076284ab226c0cfa26f93503f2f26375ee934d66f151b5b25e0b`.
- [T0/10° homotopy JSON](archive/run-50775013719/quadratic_t0_a36_inlet_target_homotopy.json), [artifact 17443051254](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50775013719/artifacts/17443051254), SHA256 `f5e5cb55c5904b20bd4cdb6f8c24ae1759c61d34c2c5c5b94de768c35317793c`.
- [T0/10° original JSON](archive/run-50775013719/quadratic_t0_a36_inlet_target_original.json), [artifact 17440639826](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50775013719/artifacts/17440639826), SHA256 `301b8c4c8658b525284dc57e0d90d496166d43e7cd3e104b8d2a0318e2c133b1`.

The legacy T3/10° disk-backed retry [156790350567](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50805573193/job/156790350567) stopped **before solving** at the mesh identity assertion: saved hash `0b27ac23fb3136066a8d3bb212b6d4742205386ad57120aa58180f8200516e5a` vs regenerated `ee130fb73fea2cc09a731465935d5e1798cc7651e673f0810ee30b1c77ac6564`. Both have 91,760 nodes, 168,948 elements and the same case hash; this does not establish mesh equivalence. The subsequent diagnostic preserves the regenerated mesh, compares coordinates and the hash of old coordinates plus newly generated cells, and rejects node correspondence above 1e-15 m. A differing mesh, if its node correspondence is demonstrated, is treated as a fresh independent solve with a warm initializer, not a resumed converged root. The full solve must reproduce its own metadata hash. No prior results are combined across differing meshes.

Next disk-backed experiments use the T0/10° last original-material initializer and the last accepted 1.0708040124 homotopy root separately; the latter uses a 1.01 step ratio and a pressure rescale solely for initialization. Both still require the same full original-material residual, physical and thermal gates. The other two fine OOC jobs and quadratic T1/20° OOC resume remain active. General CI [50805573047](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50805573047) reports 260 passed, 5 skipped, 2 failures: the existing argparse usage in meshConvergence004/run.py and offsetRegression/run.py violates the direct-Python configuration convention test; no numerical-test failure was reported. That structural issue is not a physics qualification result and remains open. The new workflow YAML and embedded Python parse locally; full execution is pending.


## 34. Mesh identity diagnostics (21 December)

All three [near-target jobs, run 50816409476](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50816409476), passed their initializer correspondence checks and are in progress. The legacy fingerprint discrepancy diagnosed in section 33 is attributable to floating-point coordinates rather than changed connectivity. The old coordinates combined with the newly generated connectivity reproduce the complete old fingerprint exactly. The maximum coordinate discrepancy is 1.734723475976807e-18 m. The quadratic original and continuation initializers have identical hashes and zero coordinate discrepancy.

| Case / retrieved artifact | Nodes / cells | Maximum coordinate difference (m) | Identical full hash |
|---|---:|---:|---|
| Quadratic T0/10° original [17444416939](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50816409476/artifacts/17444416939) | 49,966 / 8,736 | 0 | Yes |
| Quadratic T0/10° continuation [17443224584](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50816409476/artifacts/17443224584) | 49,966 / 8,736 | 0 | Yes |
| Legacy T3/10° rebuild [17443899607](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50816409476/artifacts/17443899607) | 91,760 / 168,948 | 1.73472e-18 | No; identical connectivity demonstrated |

The latter uses its new exact hash `ee130fb73fea2cc09a731465935d5e1798cc7651e673f0810ee30b1c77ac6564` for the independent solve, rather than relabeling the saved field. The strict old/new coordinate tolerance remains 1e-15 m and the full solve must reproduce its own metadata hash. All three case hashes match the original physical case. The JSONs are archived under [run-50816409476](archive/run-50816409476); retrieved ZIP SHA256 values (original, continuation, legacy respectively):

- `eba0d6d6259235f0f09771766e41084ad42bbc1fb8f3e20c3678dd5faa4e6ac2`
- `31514d0b84afcd4554091d5eecc6093168cb1b9d1e1aa08dbad6032fee7ebbd0`
- `19cc0d46ca5dc4e9136f62cfdfd723e74fb3fd421d37e38b1774d1d980f580f3`

These are mesh/initializer diagnostics only, not solved fields or mesh qualification. The other disk-backed jobs (T0/5°, T2/5°, T1/20°) also remain active. General CI [50816409120](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50816409120) again reports 260 passed, 5 skipped and the same two configuration-convention failures described above. No additional recovery jobs or numerical modifications are initiated while these six runs are active.


## 35. Disk-backed full-matrix recovery limits and fresh-factor trial (21 December)

Two quadratic OOC jobs terminated. Neither is a qualified result.

- **T0/5°** [job 156755734846](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50795363077/job/156755734846): full 244,708-DOF / 42,809,975-nonzero system factorized on the standard runner. Newton merit improved from 0.2739861745 to 0.1265197075 over seven accepted directions. Independent steady update 0.1149297067 at the hydraulic wall budget, no thermal solution. 19 strict linear solves / zero failed final linear solves, 9 setups, 10 reuses, 2,281 Krylov iterations, maximum accepted original residual 9.382814e-11. Peak RSS 12,549,224 KiB; elapsed 13,343.66 s. The first fresh factor took approximately 143 s; subsequent reused-direction GMRES trials frequently consumed 13–26 minutes and failed their true residual checks, forcing fresh factorization. In total 10,899 s were attributed to Krylov vs 1,083 s to setup. [Exact JSON](archive/run-50795363077/quadratic_t0_a72_inlet_ooc.json), [artifact 17452667307](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50795363077/artifacts/17452667307), ZIP SHA256 `9acb1c8c41b47c66ca08140085e5e677f52700486bed6689f8a887b097e40ab6`.
- **T1/20°** [job 156790349969](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50805573193/job/156790349969): 163,358 DOFs / 28,496,442 nonzeros; 16 completed PARDISO factorization messages. Reused-direction GMRES repeatedly reached 180 iterations with true residual above tolerance. The last factorization completed at 15:17:50 UTC; native signal 11 terminated the process at 15:19:03 UTC (exit 139), elapsed 2:20:56, peak RSS 9,548,592 KiB. Last sampled available RAM 9,811 MiB, no swap used, disk available 75,437 MiB. These observations do not indicate an exhausted runner; source of the native crash is not established. No final JSON or progress CSV, only a finite 59,900-node velocity/pressure seed with no temperature, [artifact 17452265673](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50805573193/artifacts/17452265673), ZIP SHA256 `8255f4eb956f55f44d858a583b39891cc2c7709a06cb4605a99b531ab5aafd21`. [Selected timestamped log evidence](archive/run-50805573193/quadratic_t1_a18_ooc_resume_excerpt.log). The exact accepted Newton merit of this saved state cannot be inferred from the available log.

Next experiment uses the same two original-material full matrices, saved **unqualified** initializers and strict original residuals, with `--no-reuse` to refactor once per current direction instead of repeatedly reading disk-backed factors as a stale GMRES preconditioner. The observed ratios of wasted Krylov time to factorization time motivate this change; it does not prove the native crash is resolved. A new four-matrix test checks fresh factors, no retained cache, and all original relative residuals below 1e-9, in addition to the existing reuse test. The workflow validates exact mesh identity from the prior metadata and initializer coordinates before solving, requires both algebra tests on CI, and retains separate Newton and steady seeds. The other four OOC jobs remain active and unchanged. No physics, tolerance or mesh refinement criterion is modified. Workflow and test syntax were checked locally; runtime validation is pending.


## 36. Fine legacy 5° disk-backed timeout and fresh-factor continuation (21 December)

The legacy T2/5° [job 156755735187](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50795363077/job/156755735187) reached its scheduled 240-minute job limit, not a reported factorization or memory failure. Mesh: 108,528 nodes, 199,650 six-node prisms, 386,178 free momentum/pressure DOFs, 30,338,630 matrix nonzeros, minimum scaled Jacobian 0.03077614. Initial fresh factorization took about 174 s; the next reused GMRES direction (115 iterations) consumed approximately 50 minutes and achieved true relative residual 8.870e-11. A further 180-iteration reuse consumed approximately 106 minutes and failed at 1.063e-8. A second fresh factorization took ~168 s, followed by a 62-iteration reuse at 9.786e-11 taking about 30 minutes. The job was canceled during subsequent work at 15:57:40 UTC. Last sampled available RAM was 7,252 MiB, no swap used, disk available 77,176 MiB; no final peak-RSS measurement or accepted nonlinear merit is available. See [selected timestamped log evidence](archive/run-50795363077/legacy_t2_a72_ooc_excerpt.log).

The [artifact 17453882909](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50795363077/artifacts/17453882909) contains only a finite 108,528-node velocity/pressure initializer, no temperature and no completed JSON; ZIP SHA256 `30c1970c39b6f8b29a20e4b259ebb2ccd278a468c7a7bd71fbf91c8f15788ea1`. The retrieved [mesh metadata](archive/run-50795363077/17435900234/legacy_t2_a72_mesh_metadata.json), [artifact 17435900234](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50795363077/artifacts/17435900234), ZIP SHA256 `adf900dc2cb2cbeb16fabea3a8be7e4bbf7eaa19ed310df1ed40b85950d212f2`, identifies the original case and fine mesh hash.

The next targeted retry uses fresh disk-backed factors (`--no-reuse`) for this same legacy refinement and independent original-material Newton recovery. The workflow verifies coordinate correspondence at 1e-15 m, **and** the hash of old coordinates plus regenerated connectivity against the saved exact mesh hash. It then verifies the actual regenerated hash again before solving. The latest seed is not assumed to be converged. The change addresses a demonstrated time sink, not by altering physics or the strict linear, nonlinear, mass or heat gates.

Both quadratic fresh-factor jobs in [50839792811](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50839792811) passed their required tiny-matrix reuse and fresh-factor smoke tests and now have actual mesh identity evidence. The [T0/5° artifact 17453967740](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50839792811/artifacts/17453967740) and [T1/20° artifact 17454447477](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50839792811/artifacts/17454447477) show identical exact hashes and zero coordinate differences relative to their respective seeds. Their metadata and identity JSONs are archived under [run-50839792811](archive/run-50839792811). ZIP SHA256 values respectively `092058a0d829e18258b1aa1152baf91eda5ce1334269ae77bd0c8486bad961d6` and `2a0eb20d8a31ea18cd3f1887bebe2103a3aad496597b5ea784db53a14f849eb5`. Both remain in progress, as do the three near-target jobs. General CI [50839792612](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50839792612) again reports two previously documented configuration-convention failures, 260 passed and six skipped (optional MKL binding not installed in that CI job). Mesh identity and algebra smoke tests are not mesh convergence evidence.


## 37. Fine legacy hydraulic convergence; targeted scalar recovery (21 December)

The near-target campaign [50816409476](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50816409476) returned three full records. The principal advance is **legacy T3/10° original-material hydraulic convergence**, not full thermal or mesh qualification.

| Case / job | Final hydraulic status | Accepted strict solves / maximum original linear residual | Peak RSS (KiB) |
|---|---|---|---:|
| Quadratic T0/10° [original](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50816409476/job/156827442329) | Newton 1.85476e-5; steady update 6.45333e-4, budget exhausted | 143 / 7.92511e-10 | 7,859,220 |
| Quadratic T0/10° [continuation](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50816409476/job/156827442671) | Last root factor 1.0708040124; next 1.0602019925 failed at 7.70271e-6; steady update 0.00575006 | 152 / 6.71649e-10 | 7,893,732 |
| Legacy T3/10° [rebuild](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50816409476/job/156827442915) | Factor 1.0 root merit 5.79790e-12; independent strict update 3.97825e-12; returned mass imbalance 2.31680e-15 | 54 / 9.91491e-10 | 8,303,120 |

Legacy continuation accepted all 16 stages from 3.94721458765 to 1.0, with final physical-material velocity and pressure independently verified by the original steady map. Hydraulic time 4,955.00 s. The subsequent 9,121.37 s nonlinear scalar solve returned a bounded but **unconverged candidate**: exact extremum residual 1.93572633e-4 (required <1e-8); independent scalar residual 1.93572464e-4 (required <1e-7). The frozen FE solves were strict (maximum residual 1.70582e-10). Measured nodal minimum 293.149999452 K, no quadrature points below the thermal gate, peak pin rise 1.71018950 K, bulk rise 0.03265844 K, pressure drop 604.52720 Pa, heat imbalance 0.0790993%, heated wall gradient relative L2 error 8.42072%. The latter thermal diagnostics are **not** converged predictions or a comparison to another mesh. The scalar matrix-free Newton failed its measured direction defect (0.22003 vs forcing 0.01391 at zero smoothing); the temperature itself was not clipped.

Retrieved exact JSON records and ZIP checksums:
- [Legacy T3/10° JSON](archive/run-50816409476/17463738731/legacy_t3_a36_inlet_ooc_near_target.json), [artifact 17463738731](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50816409476/artifacts/17463738731), SHA256 `c990135ea5871da4ed983c5e3e37d15c9f1b5e7f42abad6c58e5783227e696e7`.
- [Quadratic T0/10° original JSON](archive/run-50816409476/17462638944/quadratic_t0_a36_inlet_ooc_near_target.json), [artifact 17462638944](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50816409476/artifacts/17462638944), SHA256 `b58adca3c6c70c73974f304cb42988bcb1f5003867344f8136882e5d9e5545b5`.
- [Quadratic T0/10° continuation JSON](archive/run-50816409476/17462666916/quadratic_t0_a36_inlet_ooc_near_target.json), [artifact 17462666916](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50816409476/artifacts/17462666916), SHA256 `4285266e9bbe66d1a9fa991857d9647ae17e4e653b1c285663d0e9e221c36015`.

For legacy T3/10° replay the exact verified velocity/pressure NPZ and the actual rejected scalar field (all coordinates and hydraulic arrays byte-identical) are used separately. A new optional explicit sparse two-hop Jacobian is derived by the chain rule of the existing matrix-free extremum operator, using edge incidence, detector derivative and edge-viscosity derivative. Fresh equilibrated disk-backed direct factors provide the Newton directions instead of the obstructed GMRES preconditioner. The original matrix-free direction defect and exact unfloored nonlinear residual remain checked; fixed inlet datum only is enforced, and no free temperature clipping occurs. Local assembled-vs-matrix-free derivative tests passed for zero and positive smoothing, constant patches and ties; CI also runs the existing strict PARDISO tests. The full scalar replay is unverified until it returns. Mesh convergence remains separate.

The quadratic original job preserved its best Newton state separately from the subsequently overwritten steady iterate. Resume that explicitly unqualified state (merit 1.85475954e-5) with fresh disk-backed factors and exact coordinate/mesh hash checks. The other three fresh-factor recovery jobs are not modified. No geometry, materials, boundary conditions, or final gates are changed.


## 38. Fresh-factor mesh identity and regression check (21 December)

The quadratic T0/10° original-material near-root retry [50863661214](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50863661214) and legacy T2/5° fresh-factor restart [50851677843](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50851677843) both produced their mesh/initializer identity records. Retrieved ZIPs contain the metadata JSON, identity JSON and mesh metadata NPZ. Both have original case hash `fd9b847d712c50af5b23d0142313b1c6f3c09d902f80c9e17c2a10a188ee87f6`; exact mesh hashes agree and maximum coordinate difference is 0 m.

| Case | Nodes | Cells | Mesh hash | Retrieved artifact |
|---|---:|---:|---|---|
| Quadratic T0/10° | 49,966 | 8,736 | `2ac28531931c7707f660be4e10485186f4afc78f97ae95e456758436aa0b5980` | [17464174750](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50863661214/artifacts/17464174750) |
| Legacy T2/5° | 108,528 | 199,650 | `5675f08166a3bae80f976ebe28ebbba170dc2d5b9a0308cba886975daef93d15` | [17459772015](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50851677843/artifacts/17459772015) |

ZIP SHA256 values respectively `8ab8d0238e5ec6af1173654dbafd83877c1dd734a0169dd83272fcea153b27f2` and `22439ead2540dbbc57a89142aa279107996092d7121a776444f62c6a6288b8aa`. These are mesh-only confirmations, not accepted solutions.

General CI [50863660638](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50863660638) returned 260 passed, 6 skipped and 3 failures. Two are the previously documented direct-execution convention failures in the 004 and offset regression drivers. The third is a regression-test mock that no longer intercepted the first exact recovery call after the optional direct-Newton keyword was introduced. Commit [978e95d](https://github.com/ChaseKHarris/Neural-fluid-solver/commit/978e95df1492b4f2dabd3a968c225a56e67a736d) repairs the mock to distinguish exact initial recovery from explicitly smoothed continuation; all four extremum Newton regression tests passed locally using the actual solver sources, without a stub. No numerical algorithm or qualification criterion changes in that fix. General CI rerun [50874442988](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50874442988) is pending.

The direct scalar replay [50863660836](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50863660836), both quadratic fresh-factor directional jobs [50839792811](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50839792811), and the two identity-confirmed retries are still running. No new accepted field or timing result is available.


## 39. Direct scalar replay and original-material fine quadratic recovery (21 December)

All three completed jobs produced actual artifacts; process exit zero does **not** imply numerical qualification. The legacy fine hydraulic solution remains converged, but its scalar recovery is not. Both quadratic jobs reached the hydraulic wall budget after fresh-factor Newton and original-material steady iteration.

| Run / mesh | Outcome | Strict linear solves / maximum original residual | Peak RSS (KiB) |
|---|---|---|---:|
| [50863660836](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50863660836), legacy T3/10° | Exact scalar residual 1.46331017e-4, independent scalar residual 1.46330890e-4 (fail) | Exact Newton direction defect at final line search 1.009e-14 | 4,915,876 |
| [50839792811](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50839792811), quadratic T0/5° | Newton merit 0.0096903201; final steady update 0.04951852 (fail) | 96 / 1.73550e-12 | 11,115,040 |
| Same run, quadratic T1/20° | Newton merit 0.0027272943; final steady update 0.05510181 (fail) | 192 / 9.69820e-10 | 8,776,084 |

Legacy replay reduced the exact residual from 1.93572633e-4 to 1.46331017e-4, but still needs <1e-8. Assembled direct Newton passed the independent derivative-direction defect at almost every accepted step; the remaining obstruction is nonlinear line-search stagnation (including the unsmoothed stage despite an accurate direction). At the initial 0.001 K smoothing stage the direction defect was 127.95 and correctly rejected. Replay thermal time 3379.42 s; total process elapsed 56:31.86. Candidate minimum nodal temperature 293.149999162 K, zero quadrature volume below the prescribed gate, peak pin rise 1.71018959 K, bulk rise 0.03265844 K, pressure drop 604.527195 Pa, heat imbalance 0.0791001%, full pin gradient relative L2 error 8.42071%. These thermal diagnostics are **not qualified predictions**. Coordinates, velocity and pressure arrays in the returned field are byte-identical to the hydraulic NPZ. The best returned candidate is not a clipped field.

Quadratic T0/5° (91,798 nodes, 16,224 cells): fresh factors eliminated long disk-backed stale Krylov iterations, but the latest accepted Newton step was 0.015625 at iteration 28. Quadratic T1/20° (59,900 nodes, 10,560 cells) failed line search at iteration 49. Both finished the allotted 12900 s hydraulic budget, no thermal solution, and the stored Newton initializers are finite and explicitly unqualified. No native crash or detected memory exhaustion in these jobs.

Archived exact records and progress traces (original artifact ZIP SHA256):
- [Legacy direct scalar JSON](archive/run-50863660836/17469661702/legacy_t3_a36_inlet_ooc_near_target_scalar_direct.json), [artifact 17469661702](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50863660836/artifacts/17469661702), `db4b36e84c8c3f5f73ef5e41fcd6b74eaef8a2f3b6212955b06139c5fe16448c`.
- [Quadratic T0/5° JSON and CSV](archive/run-50839792811/17473695506/), [artifact 17473695506](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50839792811/artifacts/17473695506), `38a4a3e0a3a4b197c3411cbcada940c670bdd52bc2c1288b1206e385d408341d`.
- [Quadratic T1/20° JSON and CSV](archive/run-50839792811/17473115804/), [artifact 17473115804](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50839792811/artifacts/17473115804), `8caba68853884a9b1cabad8b5ced38cf235b36868e1f853f33fe8e68c9c5b834`.

Next experiment: the monotone full-diffusion scalar root initializes a continuation with detector weight `(1-lambda)+lambda*alpha(T)`. At lambda=0 the problem is linear; adaptive steps (only accepted at the original stage residual threshold) reach lambda=1, then smoothing is removed. The returned operator always uses lambda=1 and zero smoothing. An exact-residual best candidate is preserved independently of intermediate states. Both the assembled and matrix-free derivatives include the chain-rule factor lambda. Finite-difference and exact-root regression tests at lambda=0, 0.35 and 1 and the four prior Newton tests passed locally with actual solver sources. This is a numerical initialization strategy, not relaxation of qualification. Replay preserves the exact hydraulic field and previous rejected scalar candidate for independent residual checks.

Retry the two fine quadratic directions from their saved Newton seeds using the previously demonstrated legacy-style viscosity homotopy (initial factor 4, logarithmic step ratio 1.35, secant predictor, fresh factors), restoring original material before independent strict momentum verification. This does not change the physical case and no intermediate viscosity factor is a result. T0/10° and legacy T2/5° original fresh-factor jobs are still running and left untouched. The full test rerun [50874442988](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50874442988) now reports 261 passed, 6 skipped and only the two pre-existing run-driver convention failures.


## 40. Fine legacy axial retry and continuation mesh identity (21 December)

The original-material legacy T2/5° fresh-factor solve [50851677843](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50851677843/job/156950070539) exhausted its 12900 s hydraulic budget. The final accepted Newton seed merit was 6.27992725587e-4, down from 0.01965953249, with later independent-map update 0.00193980634. The 60 strict freshly factorized linear equations achieved maximum original relative residual 7.94285e-13; factor setup alone took 8515.64 s. Process elapsed 3:35:20 and peak RSS 9,034,064 KiB. No detected memory failure or temperature solution. The last accepted Newton step used shift 1.0 and step 0.5; the following direction was rejected. Mesh and case hashes are unchanged. Both 108,528-node hydraulic seed NPZs are finite; the Newton state explicitly records `qualified=False` and its exact merit. Neither seed is a verification result.

[Exact result JSON and progress CSV](archive/run-50851677843/17475414868/) · [original artifact 17475414868](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50851677843/artifacts/17475414868) · ZIP SHA256 `8f70022fafd0baec3b50317c6e5b5e0f37fb6b892171f2c083fec8f8992b814a`.

The next legacy axial retry reuses this Newton initializer on exactly the same full mesh, applying temporary viscosity continuation from factor 4, step ratio 1.5, secant predictor and fresh factors, with a 300 minute job cap and 14700 s Newton/16500 s hydraulic budgets. These are initialization and resource choices only; the solver restores factor 1 before independent physical momentum and temperature verification. No gates are modified.

Both quadratic continuation jobs in [50886233390](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50886233390) have identical regenerated mesh hashes and zero coordinate difference. Retrieved identity and metadata JSONs archived below:
- [T0/5°](archive/run-50886233390/17475580593/), [artifact 17475580593](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50886233390/artifacts/17475580593), ZIP SHA256 `2a7c2f5794e41b3af25ff5db192be39be65e0ecf8d44de00abae7f6caf1284ef`.
- [T1/20°](archive/run-50886233390/17475671022/), [artifact 17475671022](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50886233390/artifacts/17475671022), ZIP SHA256 `7b65f5d0dd326ca62dfdd229cdcc2e0782352bc14688dff8ede4ea53c1b3de6b`.

Both are currently running; the near-root T0/10° job [50863661214](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50863661214) and legacy direct detector homotopy replay [50886233377](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50886233377) also remain in progress. General CI [50886233086](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50886233086) returned 263 passed, six skipped and two previously documented run-driver convention failures, so the two new homotopy regression tests pass in CI as well as locally. No new qualified field.


## 41. Quadratic 10° near-root stagnation and direct incremental diagnostic (21 December)

The original-material T0/10° fresh-factor retry [50863661214](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50863661214/job/156991844692) returned only unconverged hydraulic seeds. Newton merit decreased from 1.86147297e-5 to 1.85293249e-5 over 12 accepted iterations; at iteration 13 all shifts (0.25, 0, 0.01, 0.1, 1, 10) failed the residual line search. The following steady fixed-point iteration reached its 12900 s hydraulic budget with update 0.001241895 (iteration 147). The 207 strict fresh linear solves achieved maximum original relative linear residual 2.06877e-10; factor setup consumed 8155.68 s. Elapsed 3:35:33, peak RSS 6,852,984 KiB. No memory failure or scalar result. The earlier saved seed merit 1.85475954e-5 used its own fixed initial row scale; the new initial merit is explicitly recorded using the current row scale. Both current seeds are finite and the Newton NPZ is explicitly unqualified. Case and mesh hashes match the preceding run.

[Exact result JSON and progress CSV](archive/run-50863661214/17481179777/) · [original artifact 17481179777](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50863661214/artifacts/17481179777) · ZIP SHA256 `bcfaac73e491c76c355e4e417ff9704a2e50b1ac4e91b3b5133588d0ff33dc13`.

Instead of repeating the absolute-variable Newton solve, the next retry solves the homogeneous correction system directly, `D delta = -F(x)`, with zero fixed-DOF increments and the same exact FE residual, current Jacobian and shifted direction alternatives. This prevents subtractive cancellation in recovering a small increment from an absolute-field solve. The correction is checked against the actual original scaled free-row defect (<1e-6, a direction-only diagnostic in addition to the strict 1e-9 linear gate). The first unshifted direction is also compared with a central finite difference of the full assembled residual. Up to 24 line-search backtracks are permitted. If no shifted direction decreases merit, a column-normalized scaled Cauchy direction is attempted for at most five consecutive iterations; it is not a linear-system solution and must decrease the original merit to be accepted. The full steady and physical qualification controls are unchanged. This tests whether the observed stagnation is due to tangent accuracy, small-correction precision or globalization; it does not assume an original-material root exists. Local Cauchy descent/constraint and shifted-fixed-point tests passed, and syntax checks passed. The workflow runs the existing actual FE derivative and strict solver tests before using the full mesh.

Legacy T2/5° continuation [50897045895](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50897045895) verified regenerated mesh identity (exact hash, zero coordinate differences and original-points/new-connectivity hash). [Artifact 17478838132](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50897045895/artifacts/17478838132), ZIP SHA256 `89179fde334179c4cda5b6160b6a898330aeb7476c1b2fdb366fca46c53df24f`; [archived metadata](archive/run-50897045895/17478838132/). Both quadratic viscosity continuation jobs and legacy scalar detector homotopy are still running. General CI [50897045710](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50897045710) returned 263 passed, six skipped, two previously documented configuration-convention failures. No qualified thermal or mesh result changed.


## 42. Scalar detector homotopy stage stagnation and checkpointed smoothing (21 December)

The fine legacy T3/10° detector blend replay [50886233377](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50886233377/job/157070500908) finished with an unqualified temperature candidate. It accepted staged roots at detector weights 0.2, 0.48 and 0.78, then adaptively refined continuation steps. The last accepted weight was 0.8886077438610374 with smooth stage residual 9.96920e-9 at smoothing 1e-6 K. The next 0.8893344114, 0.88897107765 and 0.88878941076 attempts stagnated at 1.15192e-8, 1.07462e-8 and 1.03088e-8, respectively. The full weight 1 trial was rejected at 7.64389e-4. Intermediate-stage roots do not satisfy the final detector equation. The independent best exact candidate returned from the previous replay at exact residual 1.46331016904e-4 and independent scalar residual 1.46330889651e-4; there was no improvement to the final physical residual. Peak pin rise 1.710189588 K, wall gradient relative L2 error 8.42071%, minimum nodal temperature 293.149999162 K, heat imbalance 0.0791001%. These are still **unqualified** thermal diagnostics, not a new prediction. Saved field coordinates, velocities and pressures equal the corresponding hydraulic NPZ byte-for-byte. Scalar computation took 6995.85 s; process elapsed 1:56:47, peak RSS 4,916,360 KiB.

[Exact result JSON](archive/run-50886233377/17484142190/legacy_t3_a36_inlet_ooc_near_target_scalar_direct_blend.json) · [artifact 17484142190](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50886233377/artifacts/17484142190) · ZIP SHA256 `dfc74ac8160b5ac9f99610e28e48f94c3781decfd3143d1e5389366b0f6d1f0c`.

The next replay follows the monotone-to-exact detector blend at broader initial smoothing (0.001 K rather than 1e-6 K), then removes smoothing by decades down to the exactly unsmoothed equation. This aims to avoid the nonsmooth transition bottleneck; final physical operator and gates stay identical. A column-normalized Cauchy residual-descent direction is attempted only when an assembled Newton direction fails its independent defect or line-search gate, with a maximum of three consecutive accepted fallback steps. It cannot count as a strict linear solve; the exact stage residual must decrease. The accepted intermediate continuation state is now atomically checkpointed with its smoothing, detector weight, stage residual, matching coordinates and hydraulics and explicit `qualified=False`. No intermediate checkpoint can qualify. The returned candidate is independently selected by the exact final equation as before. All eight local scalar regression tests passed using actual solver sources, including a larger-smoothing exact-return and checkpoint test, Cauchy descent, and existing directional derivative and strict residual tests. The real full-mesh continuation remains to be demonstrated.

The quadratic T0/10° incremental diagnostic [50908823494](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50908823494) has mesh identity confirmed (exact mesh hash and zero coordinate difference). [Artifact 17485265133](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50908823494/artifacts/17485265133), ZIP SHA256 `f0299c7cf5166e47983458c37a9fff230bc60f0921b3f4c62ecee7d291e8104a`, [archived metadata](archive/run-50908823494/17485265133/). Quadratic directional continuation and legacy axial continuation remain in progress. No qualified model or physical comparison added.


## 43. Directional quadratic checkpoint continuation and scalar CI regression (21 December)

[Run 50886233390](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50886233390) exhausted the 12900 s hydraulic budget on both directional quadratic refinements (job process success, not qualification). Same original case hash `fd9b847d712c50af5b23d0142313b1c6f3c09d902f80c9e17c2a10a188ee87f6`; neither reached the original viscosity or solved temperature.

| Quadratic refinement | Nodes / cells | Last accepted viscosity factor | Stage residual | Next failed stage(s) | Last Picard update | Elapsed (s) |
|---|---:|---:|---:|---|---:|---:|
| T0 / 5° | 91,798 / 16,224 | 1.7841080160321614 | 1.70766e-14 | 1.32156149: 0.00327774 | 0.0300562 | 12930.75 |
| T1 / 20° | 59,900 / 10,560 | 1.6257684296093071 | 8.21294e-15 | 1.20427291: 0.00711320; 1.39923868: 1.06767e-4; 1.50825663: 1.17563e-5 | 0.0392723 | 12930.51 |

Both artifacts contain explicitly unqualified last accepted high-viscosity checkpoints (coordinates, velocity, pressure, viscosity factor, qualified=False) as well as unconverged original-material Picard seeds. Direct factor setup alone took 9291.31 s (103 solves) and 7587.02 s (217 solves), respectively. The checkpoint resume uses the last accepted roots, pressure normalization by the starting viscosity factor, identical mesh hash and node coordinate checks, and smaller viscosity steps (ratios 1.08 and 1.025 respectively). It must still reach factor 1 and pass all original hydraulic/scalar and physical gates. No intermediate continuation result counts as a mesh result.

- T0/5°: [archive](archive/run-50886233390/17492126152/) · [artifact 17492126152](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50886233390/artifacts/17492126152) · ZIP SHA256 `44645ac87d1d4a08ef8ce451035a151995ef9e438914b0f8f87608ccd0b319f8`.
- T1/20°: [archive](archive/run-50886233390/17489799667/) · [artifact 17489799667](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50886233390/artifacts/17489799667) · ZIP SHA256 `d601bd965147905cc30c5000b1a4b914a2659f77a07a42078b92bab32f2dda8d`.

The larger-smoothing scalar replay [50919748745](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50919748745/job/157185209170) stopped **before** the artifact download and full-mesh scalar solve: 4/7 CI tests failed on NumPy 2.5.5/SciPy 1.18.1. In particular the matrix-free detector derivative reported a sparse product dimension mismatch (4 nodal DOFs versus 6 edges; 10 versus 20 in the second fixture); the two continuation tests then failed to find stage roots. No new scalar results or checkpoint exist. The nodal sparse product now evaluates explicitly before the edge-vector operations, preserving the same analytical derivative. All nine local scalar tests passed with NumPy 2.3.5/SciPy 1.17.0; the retry pins these previously exercised versions for the scalar job and keeps the strict direct/Jacobian smoke tests before the solve. This is a reproducibility workaround, not proof of the cause in the newer runtime. Exact residual and physical acceptance remain unchanged.

The legacy T2/5° continuation and quadratic T0/10° incremental solves remain active. No new qualified physical comparison or timing.


## 44. Original-material quadratic T0/10° recovery and near-singular direction (21 December)

[Run 50908823494](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50908823494/job/157147920677) completed its process but **failed hydraulic qualification** on the unchanged graded single-pitch case (49,966 nodes, 8,736 quadratic cells, 8,206 pressure nodes, mesh hash `2ac28531931c7707f660be4e10485186f4afc78f97ae95e456758436aa0b5980`). The original-viscosity homogeneous-increment Newton initializer reduced the fixed scaled FE merit from 1.8554318898e-5 to 1.7141729464e-5, not the required 1e-9. The first full assembled directional derivative check gave relative error 1.88159e-5; later unshifted increments became nearly singular, with strict direct residual failures of 1.257e-9 to 1.645e-9 and minuscule accepted steps. Shifted increments had tiny linear defects but often failed nonlinear descent. Scaled Cauchy descent recovered a small improvement, then exhausted its fallback count. Subsequent Picard iterations ended at relative field update 0.0018826384 (gate 0.0002), despite mass imbalance fraction 1.48787e-15. No thermal solution was accepted. Elapsed time 10,482.35 s, 165 strict momentum solve attempts (9 failures), 4,390.48 s factor setup. The best Newton checkpoint is preserved separately from the Picard seed; neither is verified.

[Archived original result and progress](archive/run-50908823494/17495888811/) · [artifact 17495888811](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50908823494/artifacts/17495888811) · ZIP SHA256 `905d4713efe5bf5dc3a7bb2f2fef7f89ad79b9099c406a25d3323ce94c9cc03c`.

The next recovery starts from the better Newton checkpoint with identical coordinates and mesh hash. It tries column-normalized damped least-squares (LSMR, no assembled normal equations) if the homogeneous Newton/shifted directions fail or provide only a very short step. That direction is a globalization mechanism, not an approximate substitute for a converged momentum system. The original FE residual must still decrease under line search, and final conservation, strict linear and steady-state gates are unchanged. The optional disk-backed direct factor now attempts up to eight original-system defect corrections with bounded damping and retains the best actual residual, rather than always applying three full corrections; failure at the unchanged original target remains failure. Local algebraic regression checks passed for the constrained least-squares direction, zero residual, and an overshooting direct correction. Full FE and MKL smoke tests remain mandatory for the recovery job.

The general CI [50930171919](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50930171919) completed with 266 passing, 6 skipped, 2 failed tests: both failures were the benchmark-entry convention test rejecting longstanding argparse imports in `meshConvergence004/run.py` and `offsetRegression/run.py`. They were not solver-residual failures. No tests were disabled or modified to hide this mismatch; the separate solver recovery tests and gates remain mandatory. The scalar replay and other directional continuation jobs remain in progress. No new qualified mesh, physical comparison or timing has been claimed.


## 45. Fine legacy axial hydraulic root, scalar-only replay (21 December)

[Run 50897045895](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50897045895/job/157107613790) achieved the original-material steady hydraulic solution on legacy T2/5° (108,528 nodes, 199,650 prisms, minimum scaled Jacobian 0.0307761, mesh hash `5675f08166a3bae80f976ebe28ebbba170dc2d5b9a0308cba886975daef93d15`). Viscosity continuation reached factor 1 with Newton merit 1.41585e-12, immediately followed by the independent original-material strict fixed-point and conservation check: relative update 7.99921e-13, mass imbalance 1.32469e-15, maximum strict momentum residual 1.39391e-14. The hydraulic solve took 6,763.65 s on the workflow runner.

**Thermal qualification failed.** The exact nonlinear detector residual was 4.01625628412e-5 (required 1e-8), independently recomputed scalar residual 4.01625456196e-5. The bounded candidate had minimum nodal and quadrature temperature 293.15 K, zero quadrature points below the gate, heat imbalance 0.0165616%, peak pin rise 1.90086449 K, wall gradient relative L2 error 4.15491%, bulk rise 0.03274929 K, pressure drop 587.6630 Pa. These are unqualified coupled diagnostics, not mesh-converged results. Scalar solution time was 7,978.88 s; actual overall elapsed 14,760.72 s. The smoothed Newton path stagnated (first stage 5.57863e-5 at 0.001 K and subsequent direction-defect failures); the best exact candidate retained from recovery was appreciably better than those intermediate solutions. Coordinates, velocity and pressure in thermal fields exactly match the hydraulic NPZ.

[Original JSON and progress archive](archive/run-50897045895/17497312575/) · [artifact 17497312575](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50897045895/artifacts/17497312575) · ZIP SHA256 `2799af9b85f9158b2ef7bfab90a1c761237c58c7722b30f733787b39fbcdab83`.

The next scalar-only replay uses the exact saved hydraulics and thermal candidate rather than repeating the expensive hydraulic solve or discarding the better original-equation candidate. The assembled scalar Newton path now passes the requested globalization option even without detector homotopy. When direct Newton backtracking fails, it tries the column-normalized damped least-squares direction in the unchanged free-row scalar residual, followed if necessary by the existing Cauchy direction; neither fallback can qualify the result without the original nonlinear and independent physical checks. Exact scalar iterates are checkpointed atomically and marked unqualified. Local exact scalar checkpoint, assembled derivative, homotopy and strict residual regressions passed (10 tests). The new full-mesh replay and strict MKL smoke tests remain pending.

General CI [50939939576](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50939939576) reproduced the two unrelated entry-point convention failures described in §44; 268 tests passed, 6 skipped. [Block Schur verification 50939940108](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50939940108) succeeded. Other original-material directional recovery jobs remain active. No new qualified coupled comparison.


## 46. Fine legacy scalar blend checkpoint and adaptive restart (21 December)

[Run 50930171931](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50930171931/job/157220234740) passed its targeted scalar CI and completed the larger-smoothing detector continuation on the legacy T3/10° mesh (91,760 nodes, 168,948 prisms). At 0.001 K smoothing it advanced from the previous 0.8886077 blend limit at 1e-6 K smoothing to a last accepted blend of 0.968419882171125, with stage residual 3.57982005757e-11. The next 0.9694579787112 trial was rejected at 3.61474342323e-7. The stage checkpoint is explicitly unqualified and contains the same physical coordinates, velocities and pressures as the hydraulic artifact. It does not satisfy the final exact equation (its exact residual is 0.1262607754). The returned best exact candidate remained unchanged at 1.46331016904e-4 residual, independently recomputed 1.46330889651e-4; **not qualified**. Thermal replay took 8,856.14 s. Its peak pin rise, wall gradient error, physical balances and minima remain the same unqualified diagnostics as §42.

[Archived result JSON](archive/run-50930171931/17502033934/) · [artifact 17502033934](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50930171931/artifacts/17502033934) · ZIP SHA256 `c9f6538f4cf10ff0560c323e40eaad893f3b5ba554309d7a1c695f98002736f2`.

The next replay resumes that specific accepted-stage checkpoint, rather than repeating the expensive lower-weight homotopy stages. It verifies saved hydraulic fields and mesh identity and independently recomputes the stage residual against the newly assembled FE operator. It rejects mismatched stages, requires the same strict 1e-8 stage tolerance, and preserves the better exact-equation candidate separately. The starting blend increment is 0.002 and may shrink to 1e-5. On reaching full detector weight, smoothing is reduced adaptively in log space; failed stages do not replace the last accepted continuation root, while exact residual improvement can still update the separate best candidate. No smoothing is allowed in the final residual evaluation. Eleven local scalar regressions passed, including restarting a valid accepted root and rejecting a deliberately perturbed checkpoint. Full-mesh restart validity and qualification remain to be demonstrated. General CI [50949273465](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50949273465) had 269 passes and the same two entry-point convention failures (§44), not numerical-test failures. All other directional recovery jobs remain in progress.


## 47. Quadratic directional checkpoint recovery (21 December)

[Run 50930172092](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50930172092) finished both jobs within their 12,900 s hydraulic budgets, with zero coordinate difference and identical mesh hashes on restart. Both are **unqualified**: the accepted continuation stages use elevated viscosity, and the original-material Picard recovery exhausted the budget before converging. No thermal solution was obtained.

| Mesh | Nodes / cells | Last accepted viscosity factor | Stage residual | Next rejected factor / residual | Original-material field update | Peak RSS (KiB) |
|---|---:|---:|---:|---:|---:|---:|
| Quadratic T0/5° | 91,798 / 16,224 | 1.41628246459 | 5.50222e-11 | 1.31137265240 / 9.47277e-4 | 0.0222476 | 10,860,764 |
| Quadratic T1/20° | 59,900 / 10,560 | 1.53790669907 | 8.46666e-13 | 1.50039677958 / 1.49549e-5 | 0.0463263 | 8,516,300 |

The T1 trial at factor 1.52844220842 also failed (2.63367e-6); the T0 failing stage consumed over two hours. Strict momentum linear solves had maximum residual 5.87e-15 and 1.71e-10 respectively. The exact finite hydraulic homotopy checkpoints are separately marked unqualified in each artifact. The ZIP hashes are recorded below; raw JSON and progress CSV are retained.

- [T0/5° archive](archive/run-50930172092/17507292872/) · [artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50930172092/artifacts/17507292872) · ZIP SHA256 `475ec4666f5d57653fbec6982566b978cc0c4a25a4307fd3537a60d1dad7bd5a`.
- [T1/20° archive](archive/run-50930172092/17507127741/) · [artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50930172092/artifacts/17507127741) · ZIP SHA256 `728189cbe6f0ee7ba74ac07fb3b91ac3339868c60f5c130eb8e43bc58672e29e`.

The next run resumes these actual roots with smaller log-viscosity steps (ratios 1.025 and 1.012), enabling the existing homogeneous-increment Newton, strict increment-defect and damped least-squares globalization through the continuation driver. The per-stage Newton iteration budget is reduced to 40 to permit bisection sooner. The existing stage and final original-material gates are unchanged; neither an elevated-viscosity root nor a fallback direction is an accepted physical solution. The targeted Newton, continuation and PARDISO tests run before the solve. General CI [50958477224](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50958477224) had 270 passing tests and the same two entry-point convention failures (§44). The remaining legacy T2/5°, legacy T3/10° thermal replays and quadratic T0/10° hydraulic recovery are active.


## 48. Legacy T3 scalar retarget and quadratic original-material least-squares restart (21 December)

[Run 50958477323](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50958477323) independently reproduced the saved scalar stage residual (3.57982005757e-11), then advanced to blend 0.9688755071711249 at 0.001 K smoothing. Its accepted stage residual was 9.97705857739e-9; the next finer increment to 0.9688862259211249 failed at 1.17860008742e-8. These are temporary stage roots, not exact thermal solutions. The newest stage's exact residual was 0.125891571551; the separately retained best original-equation candidate still has residual 1.46331016904e-4 (independent scalar residual 1.46330889651e-4). Original-material hydraulics remain converged (relative update 3.97825e-12). Thermal replay took 5914.05 s, peak RSS 4,919,504 KiB. The candidate's 8.42071% full pin-gradient error and other diagnostics are unqualified, unchanged from the earlier replay.

[Result archive](archive/run-50958477323/17512265397/) · [artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50958477323/artifacts/17512265397) · ZIP SHA256 `0a1de94e17ce57c02fbbe38cb05bbafa194ea12e4ec44a1a7272a130a09ae251`.

Rather than repeating still smaller steps on the stalled fixed-smoothing path, the next replay attempts to requalify a temporary root at the same blend using 0.01 K smoothing, bisecting the log-smoothing change if necessary. Each accepted retarget must pass the unchanged stage residual threshold; the old checkpoint stays valid if retarget fails. Only after reaching full detector weight can smoothing decrease toward the exact detector. The best exact-equation candidate remains separate throughout. The new retarget regression and the eleven existing scalar tests passed locally (direct function execution with NumPy 2.3.5/SciPy 1.17.0); targeted pytest and direct-solve smoke tests are required on the runner. No conclusion that this route crosses the stalled region is warranted yet.

[Run 50939939776](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50939939776) reproduced the quadratic T0/10° mesh hash and coordinates exactly. The original-material Newton residual improved from the previous 1.71417e-5 to 5.58268598265e-6 after 26 iterations, often using damped least-squares descent after very short shifted/unshifted Newton steps. LSMR repeatedly reached its 120-iteration cap with predicted residual ratios near 0.99; the final Picard update was 0.00181336 vs 0.0002 gate. 187 strict linear solve attempts, one failure, maximum successful original-system residual 9.68128e-10; 4,788.07 s factor setup, 12,721.38 s elapsed, 7,001,772 KiB peak RSS. Neither the Newton seed nor the final Picard seed is qualified; no temperature solved.

[Original JSON and progress](archive/run-50939939776/17511336334/) · [artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50939939776/artifacts/17511336334) · ZIP SHA256 `83394e16ec5317e2e7198da95afd47196e014922541fcb9361d5e60cc4c4f30d`.

The next quadratic run restarts the better Newton checkpoint and, only when LSMR reaches its short iteration cap with predicted residual ratio above 0.98, tries a longer 600-iteration, less-damped correction. The better predicted direction still must pass the actual original-equation line search; nothing changes the final fixed-point/conservation qualification. A local scaled least-squares sanity check passed; full FE regressions and original-system smoke tests remain mandatory. General CI [50967581170](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50967581170) had 271 passes and the same two entry-point convention failures (§44). Legacy T2/5° thermal and quadratic T0/5° and T1/20° hydraulic recovery remain active.


## 49. Legacy T2/5° individually admissible, finer directional campaign (21 December)

[Run 50949273473](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50949273473) solved the exact extremum-limited energy equation on the previously qualified original-material hydraulic state (108,528 nodes; 199,650 prisms; unchanged case and mesh hash). The exact detector residual is 7.05351755e-9, independently recomputed scalar residual 7.05351453e-9, and the individual physical checks pass. The exact unsmoothed residual, not the temporary smoothing parameter, determines acceptance.

| Individual T2/5° metric | Result |
|---|---:|
| Nonlinear hydraulic relative update | 7.99921e-13 |
| Maximum strict momentum residual | 1.39391e-14 |
| Relative physical mass imbalance | 2.64939e-15 |
| Relative physical heat imbalance | 0.0165616% |
| Minimum temperature (K) | 293.149999999 |
| Full pin-gradient relative L2 error | 4.15536% |
| Peak pin rise (K) | 1.90086459 |
| Wall mean rise (K) | 0.94032188 |
| Bulk rise (K) | 0.03274929 |
| Pressure drop (Pa) | 587.663011 |

Thermal replay took 11,331.71 s; peak RSS 7,428,448 KiB. The top-level JSON acceptance flag intentionally remains specific to original SUPG; the unchanged `assess.examine` gate checks individual admissibility of the chosen `extremum_supg` scheme, not that top-level flag. This case is **individually admissible, not mesh converged**. [Raw result and actual directional checks](archive/run-50949273473/17514305072/) · [full field artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50949273473/artifacts/17514305072) · ZIP SHA256 `ad201fe416dd7b04b4af99f0f2f46aa1b24f89b2110043f32e19eaefb7d8ef62`.

The four previously admissible comparison meshes were retrieved and ZIP SHA256 checked against the earlier archive entries. All five cases have the same canonical original case hash, pass the unchanged individual hydraulic/thermal/gradient gate and have matching common sampling coordinates. The unmodified `assess.compare` yielded the following actual relative differences (fine denominator):

| Direction | Peak rise | Mean wall rise | Bulk rise | Pressure drop | Wall-gradient RMS | Wall max normalized | Velocity RMS field | Gate |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| T2/20° to T2/10° | 20.308% | 13.942% | 0.725% | 14.362% | 0.0063% | 31.983% | 9.524% | FAIL |
| T2/10° to T2/5° | 9.700% | 5.285% | 0.194% | 2.661% | 0.0769% | 30.119% | 5.172% | FAIL |
| T1/5° to T2/5° | 9.314% | 5.061% | 0.112% | 7.949% | 0.7516% | 47.717% | 19.008% | FAIL |
| T1/10° to T2/5° | 17.658% | 10.464% | 0.069% | 11.066% | 0.9800% | 48.171% | 19.500% | FAIL |

No independent convergence claim is warranted. Bulk and wall-gradient integrals are much closer than the local temperature or velocity maps; the latter are not established as converged. The next original-case campaign independently extends axial resolution to T2/2.5° and transverse resolution to T3/5°, using the admissible T2/5° hydraulics solely as interpolation initialization. No geometry or boundary changes. Fresh disk-backed factors and original-material continuation/fixed-point checks remain mandatory; validate mesh metadata, memory and disk use before claiming either larger solve is feasible. Neither a new mesh nor a viscosity-stage root qualifies until all original gates pass. T3/10° thermal recovery and quadratic T0/10° and T0/5° hydraulic recovery remain in progress.

### Quadratic T1/20° dependency/runtime exception

[Run 50967581114, job 157344836954](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50967581114/job/157344836954) reproduced the input mesh and factor-1.53790669907 root at 8.46032437e-13, then raised `'numpy.ndarray' object has no attribute 'np'` during the next stage. No lower-factor root, original-material hydraulic solution or thermal field was obtained. 36 strict momentum solves; maximum residual 4.39754e-11, elapsed 3371.14 s, peak RSS 8,434,844 KiB. The known-good earlier checkpoint is still the valid restart; the newer NPZ only repeats that factor. [Raw JSON and progress](archive/run-50967581114/17512428583/) · [artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50967581114/artifacts/17512428583) · ZIP SHA256 `edec22fe991d023a43095f4f01d7f0c29b3d5a1c226b2da1a22b718916355576`.

Because the driver had retained only the exception message, the source of the attribute error is not established. Retry T1/20° alone with the previously exercised NumPy 2.3.5/SciPy 1.17.0 runtime and the improved least-squares code, leaving the active T0/5° job undisturbed. The driver now preserves full exception tracebacks and records the factor/residual as soon as an atomic homotopy checkpoint succeeds; these are diagnostic-only and do not relax qualification. General CI [50976500114](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50976500114) had 272 passes and the two longstanding entry-point convention failures (§44).


## 50. T3/10° blend retarget stalls; exact-root recovery from two initializations (22 December)

[Run 50976500063](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50976500063) exactly reproduced the old checkpoint residual (9.97705857739e-9) and successfully requalified the temporary stage at blend 0.9688755071711249 and 0.01 K smoothing (stage residual 4.93610517357e-9). Further continuation reached blend 0.9700658196711249 with stage residual 9.41913130794e-9; the next trial at 0.970076538421125 failed (2.25059347350e-8). Its exact detector residual was still 0.711008413287, so the new stage is not a solution of the original scalar equation. Returned best exact candidate remains unchanged at 1.46331016904e-4 residual (independent scalar residual 1.46330889651e-4). All checkpoint physical coordinates and hydraulic fields match the hydraulic NPZ exactly. Thermal time 4963.25 s, peak RSS 4,921,540 KiB. **No thermal qualification.**

[Exact result archive](archive/run-50976500063/17517649310/) · [original artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50976500063/artifacts/17517649310) · ZIP SHA256 `ddea2531cc9ad5d840ea1465cc0712848011c8bd9815300da2cc6c9a32d84071`.

After multiple stalled blend paths, the next attempt uses the exact assembled detector Newton plus globalization and smoothing removal that recovered the individually admissible T2/5° result (§49). Two separately labeled T3/10° runs start from (1) the best existing exact-equation candidate, (2) the temperature-only interpolation of the individually admissible T2/5° solution, retaining the T3/10° original-material velocity and pressure exactly in both. The interpolation is in common co-rotating coordinates, with linear axial interpolation and nearest section-node initialization only where the triangulation does not cover target points. It was exercised on the actual retrieved data locally: 40×2294 temperatures, 111 section nodes use nearest initialization, finite range 293.149999999 to 295.002780276 K. This is initialization only, not clipping or a verified field. Both independent nonlinear solves must pass the same exact residual and original physical gates; no comparison of unqualified candidates is made. Smoothing recovery now checkpoints any improvement in exact merit, not a smoothed stage masquerading as a physical solution. Twelve local scalar regressions passed (direct calls, NumPy 2.3.5/SciPy 1.17.0); the full runner checks remain mandatory.

The larger legacy independent refinement [run 50985661186](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50985661186) produced actual mesh-only records. Case hash remains unchanged.

| Direction | Nodes | Cells | Minimum scaled Jacobian | Artifact |
|---|---:|---:|---:|---|
| T3/5° transverse | 174,344 | 324,900 | 0.0304278252 | [17516057675](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50985661186/artifacts/17516057675) |
| T2/2.5° axial | 211,344 | 391,314 | 0.0307761392 | [17515264197](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50985661186/artifacts/17515264197) |

[Raw mesh records](archive/run-50985661186/), independently retrieved ZIP SHA256 respectively `17bc4fc1c6c844daaf50ed33f3167de40c78f8729fbf331e66f9b1cc1e41666f` and `e559a418c51c1dde53b900b53ea2fdd02dc7eedc84fb5052ddb489645289d19f`. These are mesh-only artifacts, not qualified fields or evidence of memory sufficiency. Both solves remain active, as do quadratic T0/5°, T0/10° and pinned-runtime T1/20° hydraulic recovery. General CI [50985661043](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50985661043) reports 272 passes and the two longstanding entry-point convention failures; no new qualified model or comparative timing.


## 51. Quadratic T0/5° continuation advances toward original material (22 December)

[Run 50967581114, job 157344837484](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50967581114/job/157344837484) continued the 91,798-node, 16,224-cell quadratic T0/5° mesh at unchanged case and mesh hashes. From the previous accepted viscosity factor 1.41628246459, homogeneous-increment Newton with 1.025 factor steps accepted nine stage roots down to 1.162408976114021 (scaled residual 4.58926105064e-12). The next trial at 1.13405753767 failed at 7.60133630252e-6 and consumed approximately 110 minutes. The original-material fixed-point recovery exhausted the hydraulic wall budget after 28 iterations at relative field update 0.00961485 (gate 0.0002). All 95 strict linear solves met the original residual threshold; maximum 8.07619e-12, factor setup 8340.91 s, process elapsed 12975.59 s, peak RSS 11,040,824 KiB. No thermal solution or hydraulic qualification. The higher-viscosity stage checkpoint and later original-material Picard seed are independent initialization-only records.

[Raw result JSON and progress](archive/run-50967581114/17521619599/) · [full checkpoint artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50967581114/artifacts/17521619599) · verified ZIP SHA256 `115a5a988e666f856336ef2748cc0a22bba52c14205c8d7bed8edc15f240fe13`.

The next fine axial quadratic recovery starts from the factor-1.162408976114021 checkpoint, using smaller factor steps (1.012) and an 18-iteration stage cap to permit earlier bisection rather than spend two hours on one unsuccessful large step. It uses the pinned, locally exercised numerical dependency versions, 300-minute runner cap, 14500 s Newton and 16500 s hydraulic budgets. The final exact original viscosity and independent strict steady/conservation check remain mandatory, and no elevated-viscosity field qualifies. Other hydraulic refinements and both T3/10° exact thermal initializations remain active.


## 52. Sustained quadratic original-material recovery (22 December)

[Run 50976499993, job 157374141065](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50976499993/job/157374141065) reproduced the 49,966-node, 8,736-cell quadratic T0/10° mesh and original case exactly (mesh hash `2ac28531931c7707f660be4e10485186f4afc78f97ae95e456758436aa0b5980`, zero coordinate difference). Damped scaled least-squares reduced the original-material Newton merit from 5.58236192192e-6 to 2.72760442371e-6 across 19 accepted iterations, but the final iteration exhausted its Newton budget. The LSMR 600-iteration directions still predict residual ratios close to one (0.98636 on iteration 19); the strict direct increments are accurate but typically accept very small steps. The subsequent 43 original-material Picard iterations reached the 12900 s hydraulic wall budget at relative field update 6.00638578825e-4 (gate 2e-4). The update had increased to 6.57725538514e-4 at iteration 36 before decreasing for seven successive iterations. The run recorded 138 strict linear solves, two failed solves, maximum successful relative original-system residual 9.29758e-10, 5517.79 s factor setup, 12950.09 s total elapsed, and 6,844,516 KiB peak RSS. No thermal solution or qualification; both hydraulic checkpoint arrays are finite and the Newton checkpoint is explicitly unqualified.

[Raw result and progress](archive/run-50976499993/17527081750/) · [full checkpoint artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50976499993/artifacts/17527081750) (ZIP SHA256 `382bf125699d3ab07b65cdc5dd34b424e6a6c4b1e03687fe9c532ccbd35a94cb`) · [mesh identity](archive/run-50976499993/17512482526/) ([metadata artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50976499993/artifacts/17512482526), ZIP SHA256 `c98ca8a0bfdb7f65596421d137accf8f69ed1b92bb39ee9dfd3cef160f1bd0a3`).

Given the diminishing Newton merit improvement per factor solve and the recently decreasing Picard update, the next T0/10° run spends its available budget directly on original-material Anderson-enabled Picard recovery from the iteration-43 seed instead of spending another three hours on poorly conditioned Newton directions. It retains fresh disk-backed factors, the existing steady and physical gates, the original case and mesh identity checks, and a 350-iteration limit with 16500 s checkpoint budget and 300-minute runner cap. Versions are pinned to the previously exercised NumPy/SciPy runtime; YAML and embedded Python parse locally, and strict algebra smoke tests precede the solve. This is a test of sustained fixed-point recovery, not a claim of convergence or timing improvement. Both T3/10° exact thermal starts, two larger legacy directional refinements and quadratic T0/5° and T1/20° continuation jobs remain active. General CI [51005052283](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/51005052283) reports 272 passed, six skipped and the two previously documented Python entry-point convention failures. No independently converged pair, no comparative timing.


## 53. T3 exact scalar restart results and T1 shorter continuation stages (22 December)

[Run 50995242899](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50995242899) finished both T3/10° legacy thermal initializations on the identical 91,760-node, 168,948-cell original-material hydraulic field (steady update 3.97825e-12). Both exact detector checkpoints have blend 1, smoothing 0, finite arrays and identical points, velocity and pressure to their hydraulic NPZ. Neither qualifies thermally.

| Initialization | Best exact detector residual | Outcome | Peak RSS (KiB) |
|---|---:|---|---:|
| Previous best exact | 8.07644455256e-5 | Final projected SUPG flux identity failed; checkpoint only | 4,918,736 |
| Interpolated T2/5° temperature | 7.48649077761e-4 | Exact scalar residual 7.48648426714e-4; thermalAccepted false | 4,918,592 |

The first seed improved from the former 1.46331016904e-4 merit but is still far above the 1e-8 exact detector threshold. The interpolated seed was less successful; its diagnostic peak rise 1.71030 K, wall gradient L2 error 8.40504%, and energy imbalance 0.08020% are **unqualified**, and must not be compared with qualified solutions as verification. Direct linear defects were ~1e-14, but both runs frequently accepted Newton steps of order 1e-7 to 1e-5. The previous globalized algorithm only attempted a least-squares or Cauchy direction when Newton failed its entire line search, not when it succeeded with such a tiny step. The next replay compares alternate directions at the *same* iterate when the Newton step is below 1/16 or rejected, accepting the candidate with the largest actual residual decrease. LSMR uses the existing column scaling and an extended 600-iteration damped direction when the shorter prediction is poor; no scalar equation, boundary condition, or residual threshold is changed. The restart reads the exact saved temperature rise, rather than rounding it via absolute temperature. An isolated synthetic regression with mocked direct factor solve and actual line search/LSMR algebra demonstrated selection of a better direction: residual 0.0707106 vs 0.710456 for the tiny Newton step; the assembled/matrix-free Jacobian regression also passed by direct function call locally. Full runner regressions and actual mesh results remain required.

[Raw JSON](archive/run-50995242899/) · [best exact checkpoint](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50995242899/artifacts/17531241795) (ZIP SHA256 `09fa1196559bfd47bf615e829063fe364b89cff8569f15515ed4bb89a5320f21`) · [interpolated replay](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50995242899/artifacts/17531592712) (ZIP SHA256 `19c2bb592c27e248a2d2bb3fb1ab974998d85b5b0b6135113f0eeae1dd7ae049`).

Quadratic T1/20° at 59,900 nodes and 10,560 cells, [run 50985660999](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50985660999), reproduced the viscosity factor 1.5379066990713106 stage (residual 8.46032436762e-13) with pinned dependencies and no prior ndarray attribute exception. It rejected the next trial at 1.5196706512562357 (residual 1.16710362012e-6) and exhausted the original-material hydraulic budget at Picard iteration 42 (relative update 0.0392879080). 130 strict linear solves, max relative residual 7.77384e-10, 5536.92 s factor setup, 12951.95 s elapsed, peak RSS 8,717,776 KiB. No original-material hydraulic root or thermal result. The next T1 retry uses the reproduced stage with smaller 1.003 viscosity ratio and 16 Newton iterations per stage instead of 40, to permit earlier bisection, retaining the strict original-material checks. The runner cap is 300 minutes and hydraulic budget 16500 s. These are algorithm/budget changes only.

[Raw records](archive/run-50985660999/) · [checkpoint artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50985660999/artifacts/17532436792) (ZIP SHA256 `d10008a8d5da21e8228e88ad9c5302dd66e62485d79ecbadc0e6b9ecbc7a3fe1`) · [mesh artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50985660999/artifacts/17516114959) (ZIP SHA256 `9b67a053f375f4570b2f3e03a9a54451fbe451991f011b10d191b76a69555b89`). All files were retrieved and ZIP hashes checked; JSON/CSV retained in Git. Both legacy larger refinements and quadratic T0/5° and T0/10° remain active. General CI [51016163401](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/51016163401) reports 272 passed, six skipped and the two existing entry-point convention failures. No independently converged pair or controlled timing comparison.


## 54. Larger legacy refinements establish intermediate roots, not original-material results (22 December)

[Run 50985661186](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50985661186) completed both independently larger legacy mesh attempts. Neither returned original-material hydraulics or a temperature solution. The direct disk-backed factors remained within runner memory at these two sizes; the nonlinear continuation and wall budget, rather than a demonstrated allocation failure, limited progress.

| Mesh | Last accepted viscosity factor | Stage scaled FE residual | Next rejected factor / residual | Original-material last Picard update | Peak RSS (KiB) |
|---|---:|---:|---|---:|---:|
| T2/2.5°, 211,344 nodes, 391,314 cells | 2.6666666666666665 | 3.06476134526e-15 | 1.77777777778 / 0.0211529932 | 0.07993215 (4 iterations) | 10,544,620 |
| T3/5°, 174,344 nodes, 324,900 cells | 4.0 | 3.42896728519e-11 | 2.66666666667 / 0.0256475138 | 0.13532930 (3 iterations) | 11,065,540 |

T2/2.5° used 30 strict solves, maximum linear residual 1.83095e-12, factor setup 9861.89 s, process elapsed 15841.71 s. T3/5° used 28 strict solves, maximum linear residual 2.62629e-14, factor setup 9921.31 s, elapsed 15535.19 s. Both NPZ homotopy checkpoints are finite, explicitly unqualified, and retain their own mesh coordinates. The next two jobs resume the accepted intermediate roots as initialization only, checking full mesh identity, using smaller viscosity ratios 1.20 and 1.18 respectively and 12 Newton iterations per stage. This avoids spending almost the whole job on re-establishing the higher-viscosity roots or large continuation steps. A final original-material solve and all existing physical/residual gates remain mandatory.

[Raw JSON/CSV](archive/run-50985661186/) · [T2/2.5° result/checkpoint](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50985661186/artifacts/17536830327) (ZIP SHA256 `1883b915631a20532b0eae146588cc7304cf3968c598563673a8bb1ca243499d`) · [T3/5° result/checkpoint](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50985661186/artifacts/17535987120) (ZIP SHA256 `7f0264da70d5673b692e7958e3dc7a96d8e855fba8e4222d1786c0eb024b4158`).

The quadratic T1/20° short-stage job [51028193584](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/51028193584) reproduced mesh identity but rejected the requested stage ratio 1.003 before any linear solve: the existing continuation driver requires a ratio strictly greater than 1.005. This was a workflow configuration error, not a numerical failure or a physical result. Corrected to 1.006 while retaining the earlier 1.5379066990713106 checkpoint, strict stage limit, dependencies, and existing driver guard. No result from the failed launch is used as a seed. [Raw records](archive/run-51028193584/) · [failure artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/51028193584/artifacts/17532519597) (ZIP SHA256 `06ca2eec7066c9ad11ec332a284488f45f4e7b8a7209f05a7a4f6463ef65b508`) · [mesh metadata](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/51028193584/artifacts/17534790268) (ZIP SHA256 `bad2715c7d4598328037dec0f0017c0e10bedba932c3a14476c13edbdfb80d29`). Both retry workflows and embedded Python parse locally and their ratios satisfy the driver's guard. General CI [51028193306](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/51028193306) reports 273 passing tests (including the additional globalization regression), six skipped and two unchanged entry-point convention failures. T3/10° scalar globalization and T0/5° and T0/10° quadratic recovery remain active.


## 55. Quadratic near-target recovery and exact scalar frozen-map exploration (22 December)

[Run 51005052409](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/51005052409) reproduced the quadratic T0/5° stage at 1.162408976114021 (scaled merit 4.59705e-12) and advanced to factor 1.1486254704684002, residual 9.57224818244e-13. The next trials at 1.135005405601186 and 1.1417951296063755 failed (2.46356032358e-6 and 2.16487356230e-7 respectively). Original-material Picard update 0.00935668 at iteration 21; 94 strict solves, maximum linear residual 5.59299949e-11, factor setup 10730.15 s, elapsed 16547.55 s, peak RSS 11,117,592 KiB. Neither stage nor Picard restart is qualified, no scalar solve. The next run uses the last accepted stage with the valid smaller 1.006 ratio and 14 Newton iterations per stage, to reduce the cost of rejected stages. [Raw records](archive/run-51005052409/) · [checkpoint artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/51005052409/artifacts/17547605129) (ZIP SHA256 `6610be74086d18d78e7fea97e14f80af3abd351f8508c3f2ad8ced31324bbbe6`) · [mesh identity artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/51005052409/artifacts/17524188618) (ZIP SHA256 `c9c07eb197653cb6b04958864641073a078fc15bd6fc91de17c0c2ec7fbb1811`, coordinate difference zero).

[Run 51016163606](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/51016163606) spent 350 strict original-material Anderson-enabled Picard evaluations on quadratic T0/10°. The best logged field update was 3.82610604e-4 (iteration 330), and the final update was 7.45395417e-4, above 2e-4. 103 Anderson proposals accepted, no verified steady root, no scalar result. All linear solves were accurate (maximum 3.39626e-15); setup 9213.82 s, elapsed 10748.37 s, peak RSS 5,993,528 KiB. Sustained Picard alone did not resolve the nonlinear stagnation. Resume instead the previously archived factor-1.0708040124034748 intermediate root from [run 50816409476](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/50816409476/artifacts/17462666916) (re-retrieved, finite checkpoint and JSON stage residual 2.27271350761e-11), with the current incremental directions and valid 1.006 ratio, 14 iterations per stage. The old checkpoint stores no residual scalar in NPZ; the JSON stage record is checked and the stage must be solved and requalified by the driver. Neither elevated viscosity nor an unconverged original-material seed may be used as a benchmark result. [Raw records](archive/run-51016163606/) · [checkpoint artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/51016163606/artifacts/17544955017) (ZIP SHA256 `426a4b2a26e46f47a6a1d807be7dd9317799d8d7278dbc7aec35f86511e33331`) · [mesh identity artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/51016163606/artifacts/17528666779) (ZIP SHA256 `cf7509f5b0e81d3cbfe34c0f092e2cd1f0020840b5996c1d026dc9984754072d`, coordinate difference zero).

[Run 51028193402](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/51028193402) improved the T3/10° exact scalar residual from 8.07644455e-5 to 6.12755005186e-5, still far above 1e-8. Final projected SUPG flux identity failed, and no temperature field qualified. The new exact checkpoint has identical points, velocity and pressure to the saved original hydraulic field; finite rise, blend 1, smoothing 0, qualified false. Exact Newton alternatives at the final stage accepted steps as small as 1.19209e-7, with negligible merit decrease. Replay elapsed 2:12:57, peak RSS 4,920,252 KiB. Rather than merely repeating that tangent-limited recovery, the next replay explores up to 80 frozen-operator Picard/Anderson maps on the exact, unsmoothed detector before Newton, independently checking the exact FE residual and atomically preserving the best candidate even if the map explores a nonmonotone path. This is initialization on the same nonlinear operator, not a graph substitution or a change of acceptance criteria. On the isolated small test fixture with a substitute exact sparse linear solve, the frozen-map replay reached 1.48085e-9 in 11 iterations, the monotonic best-checkpoint and exact homotopy tests passed; full tests with the actual solver remain necessary. [Raw JSON](archive/run-51028193402/) · [checkpoint artifact](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/51028193402/artifacts/17546110282) (ZIP SHA256 `bce1120a4051668110d1f5aeb679510a4110f88669d6471ab079d9145ffae120`). The returned JSON retains the old hydraulic elapsed time; actual replay elapsed above comes from the job log.

All new workflow YAML and embedded Python parse locally, and ratios satisfy the driver's existing guard. No changes to case geometry, original material, or boundary conditions. The two larger legacy refinements and quadratic T1/20° remain active. No mesh-converged pair or timing comparison.
