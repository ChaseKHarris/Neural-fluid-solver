# Numerical research toolkit

Reusable geometry, meshing and numerical operators for incompressible liquid flow and heat transfer.

| Start here | Contents |
|---|---|
| [Geometry](src/numericalResearch/geometry/README.md) | Pins, ducts, wires, lattice, junctions, physical sections and JSON |
| [Meshing](src/numericalResearch/meshing/README.md) | Independent plane meshes, periodic prisms, refinement, quality, restart and surface queries |
| [Flow benchmarks](benchmarks/README.md) | Six staged fluid/thermal verification cases |
| [Research findings](research/README.md) | Earlier numerical methods, experiments and mesh-quality studies |
| [Historical archive](archive/README.md) | Superseded cases, documentation and retained source/results |

**Status:** geometry and mesh infrastructure implemented; steady fully developed pipe reference exists. General incompressible momentum/pressure coupling, thermal transport, turbulence and coupled-plane solvers are not yet implemented as maintained physical solvers. A full-period mesh shape screen is not a CFD convergence result.

```bash
python -m pip install -e ".[dev,amg]"
python -m pytest -q
python benchmarks/000_single_cylindrical_channel/run.py --output pipe-reference-new
```

Physical inputs use SI units; angles are degrees where named. Reusable implementations belong under `src/numericalResearch/`; benchmark folders contain case definitions, thin runners, reports and evidence. Use repository history for prior documentation snapshots.
