# Numerical research toolkit

Reusable geometry, meshing and numerical operators for incompressible liquid flow and heat transfer. Start with the [model API](src/numericalResearch/MODEL.md) for the common geometry → mesh → conditions → solver → results workflow.

| Start here | Contents |
|---|---|
| [Geometry](src/numericalResearch/geometry/README.md) | Pins, ducts, wires, lattice, junctions, physical sections and JSON |
| [Meshing](src/numericalResearch/meshing/README.md) | Independent plane meshes, periodic prisms, refinement, quality, restart and surface queries |
| [Solvers](src/numericalResearch/solvers/README.md) | Initial mesh-based laminar, SST RANS and URANS solver API and verification |
| [Flow benchmarks](benchmarks/README.md) | Seven staged fluid/thermal verification cases |
| [Research findings](research/README.md) | Earlier numerical methods, experiments and mesh-quality studies |
| [Historical archive](archive/README.md) | Superseded cases, documentation and retained source/results |

**Status:** geometry and mesh infrastructure implemented; steady fully developed pipe reference exists. An initial mesh-based incompressible laminar/SST RANS/URANS solver with passive temperature transport is implemented and focused tests pass; physical verification, turbulence validation, periodic flow constraints, scalability and coupled-plane solvers remain pending. A full-period mesh shape screen is not a CFD convergence result.

```bash
python -m pip install -e ".[dev,amg]"
python -m pytest -q
python benchmarks/000_single_cylindrical_channel/run.py --output pipe-reference-new
```

Physical inputs use SI units; angles are degrees where named. Reusable implementations belong under `src/numericalResearch/`; benchmark folders contain readable implementation scripts, explicit inputs, reports and evidence. Run files call geometry, meshing and solver APIs directly; they own case setup, execution, sampling and postprocessing. Case JSON is retained as evidence. Use repository history for prior documentation snapshots.

The parent `Model` is the public implementation interface. No benchmark-specific wrappers or compatibility aliases for the removed stepped geometry/mesher are retained.
