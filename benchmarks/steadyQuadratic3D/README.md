# Steady quadratic volume integration and independent wall convergence

Development checkpoint; not qualified for transient or SST. 3D quadratic speedup not demonstrated. All values measured except identified archives.

## 1. Geometry
Original developing 004: centered pin OD 7.62 mm; helical wire OD 1.50 mm, overlap 0.10 mm, junction fill 0.70; pitch and span 50.8 mm; duct ID 11.22 mm; minimum wire–duct gap 0.40 mm. The curved offset is the radial envelope of dilated pin/wire/bridge primitives, approximated between nodes by quadratic edges. Geometry follows exact screw rotation. Pin without wire uses infinite pitch and the same mesher. This full-section adapter is limited to concentric circular ducts and ray-connected star-shaped unions, not arbitrary multi-pin bundles.

![Geometry and inlet](figures/developing_geometry_bc.png)

## 2. Boundary conditions
Water: density 1000 kg/m³, dynamic viscosity 0.001 Pa s, conductivity 0.6 W/(m K), specific heat 4180 J/(kg K). Developing 3D: skewed axial velocity inlet, mean 0.8 m/s; inlet profile proportional to clearance/0.20 mm clipped at 1 times (1+0.5 x/R), normalized by FE inlet flux, inlet 293.15 K; outlet zero pressure traction; no slip; pin prescribed 5,000 W/m² into fluid; duct and wire adiabatic. Historical 004 was **50,000 W/m²**; bare 002 was 5,000 W/m². Previous fully developed quadratic 004 also used 50,000 W/m². Developing and fully developed temperatures differ in thermal history, boundary conditions, flow solution and numerical transport diffusion.

## 3. Mesh and independent thermal convergence
Angle density 1+b exp(-theta²/(2 width²)), junction anchors, width 0.28 rad; local first offset reduction near wire, fixed total inflation thickness 285 µm and nominal geometric growth. Actual local bands are nonlinear in theta and cumulative distance; first offset is not always the physical normal thickness near tangent junctions. Wire edge lengths are corner chord lengths, not midside spacing. Wall gradient recovered directly from Q8 element derivatives at pin-side Gauss points projected onto the pin radial normal; imposed gradient -8333.333 K/m. Junction metric uses pin samples with |azimuth from wire| < 0.55 rad. Geometry Jacobian bounds positive in all tabulated candidates. Thermal operator and quadrature-point velocity interpolation held fixed; axial flux normalized. Velocity is the previous converged 64-sector 2D3C laminar field, NOT a developing result. This is a thermal screen, not fully coupled convergence.

| Section | Nodes | median wire chord µm | first local offset µm | peak pin K | pin gradient RMS % | junction RMS % | min section SJ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 64 / 4, bias 3 |1664|231.5|19.70|298.640|4.151|11.994|0.310|
| 128 / 4, bias 3 |3328|116.1|19.70|298.830|2.060|5.791|0.318|
| 192 / 4, bias 3 |4992|76.7|19.70|298.857|2.101|4.799|0.256|
| 128 / 6, bias 8 |4096|75.0|10.55|298.740|1.834|3.671|0.261|
| 160 / 6, bias 8 |5120|58.6|10.55|298.961|1.449|2.863|0.189|
| **192 / 6, bias 6** |6144|55.0|10.55|298.914|1.506|2.619|0.194|
| 384 / 9, bias 3 |15744|39.2|5.74|298.869|1.080|1.820|0.127|
| 192 / 6, bias 6, coarsened core |5027|55.0|10.55|298.860|1.416|2.515|0.125|

Provisional 192/6 thermal reference: nominal first offset 19.74 µm, local minimum 10.55 µm, growth 1.35, bias 6, median wire chord 55.0 µm, max chord 117.45 µm, total offset 285 µm. Peak rise differs by +0.045 K (0.79% of fine peak rise), junction max differs by +0.156 K. Cheaper 128/6 bias8 has better min SJ but greater peak error. 5% junction RMS is a preliminary screening target selected for development, not a user tolerance. Radial refinement alone at 128 sectors did not converge gradient; paired refinement required. Experimental core merging retains Q8 layers, reduces nodes 18.2% and T6 cells 1152→649, but worsens min SJ to 0.125; disabled by default. Do not sweep finest section as production 3D until axial and hydraulic convergence established.

![Mesh quality](figures/refinement_mesh_quality.png)
![Core merge](figures/core_coarsening_iteration.png)
![Spatial mesh](figures/refined_spatial_mesh.png)
![Wall convergence](figures/wall_convergence.png)
![Temperature fields](figures/developed_temperature_fields.png)
![Wall profiles](figures/wall_profiles.png)

## 4. Developing 3D solver integration and results
QuadraticSweepMesh owns 24-node Q8×P2 and 18-node T6×P2 volume cells, nine-node lateral faces, independent axial field stations, complete face topology, and exact rotating geometry. QuadraticFlowElements supplies quadrature, gradients, assembly and surface loads to the existing IncompressibleSolver factory using its equal-order stabilized velocity and pressure and ReusedLinearSystems Schur-BiCGSTAB path, not Taylor-Hood mixed pressure. Exact geometry differs from polynomial axial interpolation of Cartesian fields. Sparse blocks have higher connectivity than linear prisms. Bare-annulus tests verify positive Jacobians, partition of unity, constant gradient, volume, boundary areas, diffusion nullspace, and zero-flow steady solution. No transient or SST on quadratic volumes until validated.

Historical archive 50 kW/m²: pressure drop 1375.615 Pa, peak 299.574994 K, bulk rise 0.322082 K, original GitHub solve time 70.923 s. At fixed archived laminar velocity, old graph thermal operator re-solved at 50 kW/m² reproduced 299.574994 K; 5 kW/m² gave 293.792499 K and bulk rise 0.03220822 K. Constant properties/no buoyancy mean affine response in flux for identical velocity and operator. Direct graph LU and BiCGSTAB agree to roundoff. SUPG on old mesh rejected (5 kW/m² min 201.07 K, peak 321.66 K despite positive heating); iterative SUPG failed true residual gate. Graph thermal remains historical anchor.

| Developing run | Nodes | cells | Picard iterations | update | seconds | status |
|---|---:|---:|---:|---:|---:|---|
| Original linear prism, 5 kW/m², graph |10335|15104|17|0.000635|38.110|PASS|
| Quadratic 32 sectors, 2 slabs, graph planned |3040|448|25|0.027283|41.096|REJECT; no temperature|
| Quadratic 32 sectors, 4 slabs, SUPG diagnostic |5472|896|35|0.023531|128.919|REJECT|

Local pressure preconditioner ILU, not AMG (PyAMG unavailable). Archive-field warm start, not cold solve; original 004 numerical settings including 16 pseudo iterations and 0.002 tolerance, strict residual tolerance 1e-8. Local timings overlapped, stop conditions differ, 4-slab used SUPG; **no speedup claimed**. Legacy graph full rerun yielded 1375.698 Pa, peak 293.791933 K, bulk rise 0.03220837 K, 5.591 W input and 5.545 W advective rise; archive pressure loss matches within 0.0061%, original-field replay peak within 0.00057 K. Hydraulic 36.913 s, thermal 1.163 s. Quadratic 4-slab peak 297.956 K, min 292.275 K, bulk rise 0.109862 K, pressure drop 642.876 Pa; rejected on nonlinearity, heat balance and temperature undershoot. 2-/4-slab trials use coarse 32-sector section, not selected thermal mesh. 24-sector proposal failed section Jacobian certificate before solve. Trial nonlinear residuals 11.8–13.6 times tolerance despite strict momentum residuals below 1e-8. Do not use rejected fields as anchors. More axial slabs and improved near-wall pressure/velocity conditioning needed; AMG is wired to existing reducer but unmeasured locally.

![Actual spatial mesh comparison](figures/developing_spatial_mesh.png)
![Old flux replay](figures/legacy_flux_replay.png)
![Outlet diagnostic](figures/developing_outlet_fields.png)
![Solver comparison](figures/developing_solver_comparison.png)
![Nonlinear residuals](figures/developing_residuals.png)
![Replay thermal solver timings](figures/legacy_solver_times.png)

## 5. Reproduce
Install package with optional .[dev,amg]. Set single BLAS thread. Archived fixtures oldLaminar.npz (original 004 laminar fields), referenceSection.json and frozen64.npz (previous 64-sector developed laminar) included, not new truth data. Local bootstrap only avoids optional eager geometry import in offline scratch without Shapely; ordinary installs use real geometry API.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    pytest -q tests/testQuadraticSweep.py
    python benchmarks/steadyQuadratic3D/thermal.py
    python benchmarks/steadyQuadratic3D/developing.py --mesh replay
    python benchmarks/steadyQuadratic3D/developing.py --mesh legacy --pressure amg --method schur-bicgstab --scheme graph --warm
    python benchmarks/steadyQuadratic3D/developing.py --mesh quadratic --sectors 32 --axial 4 --pressure amg --scheme graph --warm
    python benchmarks/steadyQuadratic3D/developing.py --mesh quadratic --sectors 32 --axial 8 --pressure amg --scheme graph --warm --tag _axial8

Results JSON captures measured checks and failures; figures from saved local fields. Full report archive contains NPZ and CSV fields. GitHub workflow requests actual AMG on legacy, 4-slab and 8-slab candidates if workflow execution available. Next gate stable hydraulic anchor on axial refinement series, physical thermal balance and positive temperatures, coupled wall temperature and direct normal gradient convergence, then speedup against same method and initialization. Transient single/three-pin studies deliberately deferred.

### Addendum: full solver timing
The full same-mesh LU+cached-factor GMRES local rerun converged in 17 iterations in 80.610 s (hydraulic 79.537 s), while local Schur–BiCGSTAB/ILU was 38.110 s and GitHub real AMG/Schur–BiCGSTAB was 30.174 s including thermal. All peak pin temperatures are 293.791933 K and pressure drops 1375.698 Pa. Different hardware and assembly make the AMG and local timings non-comparable. The two local tests were not perfectly isolated; measured ratio only. See docs/steady-quadratic-solver-timing.md and its figure. GitHub workflow legacy AMG passed the two quadratic topology/operator tests and both nonlinear/thermal gates. The 4-slab real AMG trial failed its true momentum residual gate after 7 solves and 3745 Krylov iterations (130.677 s); 8-slab job is pending. New 4-slab strong-ILU conditioning trial is configured, not yet validated. Subsequent runs skip thermal on nonlinear failure, so the originally rejected 4-slab SUPG diagnostic field is archived rather than newly generated by the guarded run script.

![Full legacy solver timing](figures/legacy_full_solver_timing.png)
