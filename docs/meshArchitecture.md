# Geometry and mesh architecture review

Scope: reusable geometry and meshing; no fluid or thermal solver changes.

## Responsibilities and dependencies

- **Geometry:** immutable Pin, Wire, Duct and BundleGeometry; HelicalBundle is a lattice factory. Transverse polygons, implicit field, solid ownership, gap bounds, names and lattice addresses belong here. Geometry does not hold a current mesh or results.
- **Mesh generation:** independent strategies for direct 2D planes, seeded layered/prism sweep, cut tetrahedra and structured voxel previews. Seeds and inflation zones are value objects. Generators return mesh data; they do not contain solver settings.
- **Mesh data and topology:** mesh classes share a small query contract. CellTopology is a separate immutable incidence snapshot. SurfaceSelection selects exposed facets and nodes. Cell topology is independent of which mesher produced it. The old repeated simplex/prism connectivity code is centralized here.
- **Refinement:** operates on mesh data, checks conformity and quality, preserves geometry identity and produces new meshes. Layered/planar meshes require their specialized workflow.
- **Coupling metadata:** plane interpolation and PeriodicPair provide spatial correspondence, not governing equations or physical flux transfer. Periodic stitching uses the same matcher.
- **Persistence and diagnostics:** CSV/JSON I/O and plots consume mesh/geometry data. MeshField records field association and exact mesh identity but has no physics or time integrator.

## Future extension boundaries

| Intended use | Available contract | Future work outside this refactor |
|---|---|---|
| Incompressible laminar or turbulent flow | Common cells, face owners/neighbors, patches | Fluxes, pressure-velocity coupling, closures and discretization |
| Transient wall temperature | Stable component IDs, exact mesh identity, nodal field selection | Energy equation, time integration, cell-wall reconstruction and wall statistics |
| Geometric perturbations | Explicit immutable geometry; separate geometry/mesh identities | Axial component profiles and interpolation, geometry validity and remesh transfer |
| Multigrid/domain decomposition | Face adjacency, node coordinates, cell types | Coarsening, partitioning, prolongation/restriction and conservation |
| Subchannel model | Lattice addresses, component geometry, sections and gaps | Subchannel definition, channel areas/interfaces and crossflow discretization |
| Coupled 2D planes | Independently meshed physical planes and line interpolation | Conservative exchange and coupled PDEs |
| Periodicity | Translated node/face correspondence | Periodic flux/constraint assembly; physical suitability of periodicity |

## Remaining limitations

Mesh arrays remain editable; rebuild topology snapshots and fields after modification. Fingerprint checking is intentionally on demand, not constant-time. Current topology supports homogeneous linear triangle/tetrahedron/prism/hexahedron meshes, not arbitrary mixed or curved elements. Quadrilateral prism faces may be warped; owner ordering is a connectivity convention, not a face-integration rule. Geometry field values are not Euclidean distances and omit axial cap distance. Fitted sweep currently assumes constant pin centers and can invert over a full helical turn. Refinement, CFD qualification, and solver-side mesh transfer are not completed by this review. The independent radial, rectangular and circular-bundle preview utilities are not forced into the helical-bundle model; generalizing them is a separate task.

## Verification

Local isolated source tests: eight focused architecture/prism/junction tests and thirteen section/surface/adaptive/persistence tests passed. This is not a complete repository regression. No benchmark numerical mesh was accepted or regenerated as a CFD reference by this refactor.
