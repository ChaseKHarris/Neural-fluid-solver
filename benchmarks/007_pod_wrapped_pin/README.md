# 007 — POD-Galerkin heated wrapped pin

**Status: implemented; numerical study pending.**

![Geometry and boundary conditions](../004_heated_wrapped_pin/figures/setup.svg)

![Common full-order mesh](../004_heated_wrapped_pin/figures/common3Dmesh.svg)

Same water, pin and wire dimensions, 0.7 infill, full 50.8 mm pitch, asymmetric
0.8 m/s mean inlet, 20 °C inlet temperature, 50 kW/m² pin heating, no-slip
adiabatic wire/duct and zero outlet traction as [004](../004_heated_wrapped_pin).
The 15,104-prism mesh and its 65 axial stations are unchanged. No additional
helical-coordinate reduction or flow symmetry assumption is applied.

## Concept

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
