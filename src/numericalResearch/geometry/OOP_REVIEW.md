# Geometry/model architecture review

The review applies to the public Model workflow and the numerical strategies it invokes. It is a code architecture and regression review, not a CFD or structural design qualification.

| Principle | Implementation decision | Residual limitation |
|---|---|---|
| Single responsibility | Mathematical shape, physical role/CSG, mesh settings, mesh data and numerical solver are distinct | Some older low-level bundle research code still combines parametric construction and geometry queries |
| Composition over inheritance | Boolean expressions compose immutable named regions; a pin/wire union is not a new hardcoded case type | Specialized meshes require a recognized geometric subset |
| Encapsulation | Frozen primitive/Boolean dataclasses; material role checked in Model; boundary updates validated atomically | Numerical mesh arrays remain mutable for performance, so existing fingerprint checks matter |
| Dependency direction | Geometry has no solver dependency; mesher consumes Domain; model owns mesh/BC/solver/results | Geometry plot calls import visualization lazily; plotting could be extracted into a dedicated neutral visualization package |
| Open/closed | New primitive or Boolean operation belongs in the geometry layer; strategy-specific recognition is centralized | Shape dispatch and mesh-strategy dispatch are explicit rather than a fully extensible plugin registry |
| Interface segregation | Separate 2D, 3D and reduced radial requests; unsupported combinations fail rather than ignore controls | General CSG currently supports transverse sections and constant-section extrusions only |
| Identity and provenance | Geometry JSON/fingerprints retain the full Boolean expression; named leaves identify mesh patches | Grouped heated surfaces intentionally cannot be selected individually on the specialized mesh |
| No compatibility shims | The old PipeDomain wrapper is removed; Model requires typed domains | AnnularDomain and BundleGeometry remain actual low-level numerical geometry representations, not alternate Model APIs |

## Regression scope

The active benchmark implementation scripts use typed physical domains. Existing exact pipe, annulus, projection, topology, persistence and solver-progress tests are retained. New tests compare Boolean differences and unions, area/volume, named seed effects, geometry and mesh round trips, physical role checks, helical wire surface tags and connected volume topology. No large CFD convergence study is regenerated.

## Next architectural improvements

1. General 3D Boolean volume meshing with finite axial obstructions, conforming shared fluid/structural interfaces, and independent surface seed controls.
2. Generalized named-condition projection backends; currently the annular projection assumes a uniform heated inner group and adiabatic outer wall.
3. Typed shape/mesher strategy protocols with polymorphic section and seed-length methods, to reduce explicit dispatch as new geometry families are added.
4. Multi-region models with separate material assignments, solid mechanics and conjugate heat transfer. The present Model solves one physical region.
5. Separate geometry/mesh plotting from the numerical packages if visualization expands substantially.

Preserved historical numerical results remain tied to their original geometry, mesh and solver version. Do not interpret this refactor as a claim of grid-independent solutions.
