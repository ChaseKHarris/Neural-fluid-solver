# Numerical research toolkit

Reusable geometry, meshing and numerical operators for incompressible liquid flow and heat transfer. Start with the [model API](src/numericalResearch/MODEL.md) for the common geometry → mesh → conditions → solver → results workflow.

| Start here | Contents |
|---|---|
| [Geometry](src/numericalResearch/geometry/README.md) | Pins, ducts, wires, lattice, junctions, physical sections and JSON |
| [Meshing](src/numericalResearch/meshing/README.md) | Independent plane meshes, periodic prisms, refinement, quality, restart and surface queries |
| [Solvers](src/numericalResearch/solvers/README.md) | Initial mesh-based laminar, SST RANS and URANS solver API and verification |
| [Flow benchmarks](benchmarks/README.md) | Figure-led numerical verification and reference studies |
| [Research findings](research/README.md) | Earlier numerical methods, experiments and mesh-quality studies |
| [Historical archive](archive/README.md) | Superseded cases, documentation and retained source/results |

**Status:** radial analytical verification, general laminar/SST steady and transient solver, helical-coordinate and POD comparisons, compiled assembly and conservation-aware iteration implemented. Current reference qualification is focused on local cooling in one- and three-pin geometries. See the [benchmark gallery](benchmarks/README.md) for measured evidence and remaining validation limits.

```bash
python -m pip install -e ".[dev,amg]"
python -m pytest -q
python benchmarks/000_single_cylindrical_channel/run.py
```

Physical inputs use SI units; angles are degrees where named. Reusable implementations belong under `src/numericalResearch/`; benchmark folders contain readable implementation scripts, explicit inputs, reports and evidence. Run files call geometry, meshing and solver APIs directly; they own case setup, execution, sampling and postprocessing. Case JSON is retained as evidence. Use repository history for prior documentation snapshots.

The parent `Model` is the public implementation interface. No benchmark-specific wrappers or compatibility aliases for the removed stepped geometry/mesher are retained.
