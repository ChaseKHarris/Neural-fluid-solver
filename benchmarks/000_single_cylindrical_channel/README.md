# 000 — Single cylindrical channel

**Purpose:** Verify steady, fully developed laminar momentum and thermal transport.

![Geometry and boundary conditions](case.svg)

**Inputs / BCs:** D = 1 mm, L = 200 mm, water (constant ρ = 1000 kg/m³, μ = 0.001 Pa·s, k = 0.6 W/(m·K), cp = 4180 J/(kg·K)); prescribed mean velocity 0.10 m/s, inlet bulk temperature 293.15 K, fully developed profiles, outlet pressure 0 Pa gauge; no-slip wall, uniform inward heat flux 500 W/m². Re = 100.

**Evaluate:** Pressure drop, velocity and relative-to-bulk temperature profiles, wall temperature, Nusselt number and mass/energy consistency.

**Scope:** Axisymmetric radial finite volumes, with exact axial dependence under the fully developed assumptions; not a general 3D entrance-region simulation. Mass flow and bulk temperature rise are enforced by the flow constraint and energy balance. Pressure drop is predicted numerically, not prescribed.

## Run

From the repository root after installing the package (`python -m pip install -e .`):

```bash
# Compare a 16-cell CG experiment to the frozen reference
python benchmarks/000_single_cylindrical_channel/run.py --output pipe-results

# Regenerate the reference in a NEW output directory and plot convergence
python benchmarks/000_single_cylindrical_channel/run.py --regenerate-reference --output pipe-reference-new

# Isolate linear solver effects at the same mesh resolution
python benchmarks/000_single_cylindrical_channel/run.py --cells 64 --method cg --output pipe-cg64
```

Outputs: `comparison.json`, `convergence.svg`, `profiles.svg` and (only when regenerating) `reference.json`. The runner delegates everything to [pipeStudy.py](../../src/numericalResearch/benchmarks/pipeStudy.py). Reference and experiment share the [physical solver](../../src/numericalResearch/solvers/fullyDevelopedPipe.py) and [radial grid](../../src/numericalResearch/geometry/radial.py); solver settings are independent of physical inputs.

## Reference acceptance

LU, relative residual tolerance 1e-9; radial cells 8, 16, 32, 64. Compare to analytical Hagen–Poiseuille pressure drop (640 Pa) and constant-flux thermal solution (Nu = 4.363636). Require monotonic field convergence, observed order 1.8–2.2, finest area-weighted field error ≤0.1%, scalar error and fine-grid GCI ≤0.5%, residuals <1e-8 and balance discrepancies <1e-10. No time refinement is needed for the direct steady formulation.

The frozen [reference.json](reference.json) contains all results, convergence metrics and finest radial fields. The new v2 result supersedes the original prescribed-pressure-gradient reference; do not compare across schemas. Keep accepted references unchanged during experimental runs.
