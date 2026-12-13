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

After the first refactor, 29 isolated geometry/meshing tests passed in three groups. After moving data classes, quality functions and physical plane geometry to their own modules, 15 section/prism/persistence/adaptive/architecture tests passed; a further 12 architecture/inflation/seeds/interface-quality/control tests passed (architecture tests overlap). These were local module tests, not a complete repository regression. No benchmark numerical mesh was accepted or regenerated as a CFD reference by this refactor.


## Final module separation and simple construction

- `geometry/planes.py`: AxisPlane and geometry-derived polygon sections; independent of all mesh classes. Mesh algorithms consume `geometry.clearance`, not a concrete mesher's field function.
- `meshing/mesh.py`: common Mesh query interface and concrete mesh data classes. No generator code. SectionMesh/TetMesh/PrismMesh.fromArrays provide minimal synthetic mesh construction with derived boundaries and validation.
- `meshing/quality.py`: simplex and prism numerical shape/measure calculations independent of meshing or refinement strategy; common qualityDiagnostics reads the mesh topology.
- `meshing/settings.py`: immutable SeededMesher and RefinementSettings configuration. Reuse settings across multiple geometries without retaining mesh state. Existing generation functions are still the algorithm implementation, not duplicated implementations in the class.
- `BundleGeometry.withPin` / `withWire`: immutable component replacement and validation by stable component name, suitable for constant-axial geometry sensitivity cases. A later axial profile abstraction must define cross sections, clearance, gap bounds, and permitted sweep deformation consistently.

The remaining architecture risks are explicit: low-level mesh arrays are mutable and should be treated as fixed once associated with a solution, physical geometry is currently limited to the existing circular-pin model, mesh adjacency snapshots may be memory-intensive for large volumes, and there is no solver-side face quadrature or conservative transfer. The refactor avoids a premature universal solver class and does not change the numerical benchmark inputs.


## Final restart check

All 30 distinct geometry/meshing tests completed in explicit local test groups after the final structural changes (including four architecture tests). The single combined invocation timed out after 23 passing tests, so no claim is made that a complete repository suite ran in one invocation. The local source workspace was not a complete git checkout and was not a CI run.

The previous Benchmark 010 CSV/JSON archives were imported with the refactored public package interface, without remeshing:

| Mesh | Nodes | Cells | Face-connected components |
|---|---:|---:|---:|
| Z section | 9,208 | 16,724 triangles | 1 |
| X section | 22,072 | 41,866 triangles | 3 |
| Y section | 15,865 | 29,059 triangles | 4 |
| Short prism volume | 82,872 | 133,792 prisms | 1 |

A synthetic two-time-step nodal field was bound to the imported volume and returned a (2,1647) temperature-array selection on the central pin. This tests topology, mesh identity and wall extraction only; no flow or temperature prediction is implied. No new numerical CFD reference was produced. The benchmark runner was updated to use the strategy object, but the entire generation/export runner was not rerun in this review.

The existing section mesh and volume formats were left unchanged because the physical data representation is unchanged, not because a parallel compatibility implementation was added.


## Periodic mesh strategy extension

`RadialPrismMesher` is a new immutable geometry-specific strategy consuming the same BundleSeeds, InflationZone, RefinementSettings, SectionMesh, PrismMesh and topology/persistence objects. The stationary core is meshed independently from the radial support strips; strip diagonal selection and core edge flips use shared quality utilities. Linear prism connectivity is a product of a validated triangle topology and axial intervals; boundary construction avoids materializing a second complete volume topology just for validation. Prism quality is evaluated in bounded-size blocks. `layerQuality.py` contains diagnostics, not solver or meshing state. The previous harmonic sweep's full-turn inversion is circumvented for star-shaped, isolated contours by the new fixed-ray strategy; geometries outside its assumptions still require another method. Full-turn mesh shape verified, geometric wall residual still requires convergence.
