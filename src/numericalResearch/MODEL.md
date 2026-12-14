# Model API

The implementation script owns the physical choices. The model owns the generated mesh, boundary assignments, material, solver, latest fields, scalar history and diagnostic events. No historical compatibility adapters are part of this interface.

~~~mermaid
flowchart TD
  A[Physical geometry and shapes] --> B[Model]
  C[Material] --> B
  B --> D[Mesh request and mesher]
  D --> E[Named physical mesh patches]
  E --> F[Boundary conditions]
  F --> G[Solver and settings]
  G --> H[Results]
  G --> I[Progress monitor]
  I --> J[Live plot / CSV / SVG]
~~~

| Module | Responsibility |
|---|---|
| model.py | Model lifecycle, mesh-bound conditions, solver configuration, results |
| materials.py | Material, Liquid, Solid, Water, LiquidSodium, Steel |
| geometry/shapes.py | Independent mathematical shape primitives |
| geometry/domains.py | Named fluid/structural regions and Boolean expressions |
| geometry/domainProfiles.py | Exact admissibility checks and specialized solver/mesher profiles |
| geometry/components.py | Named pin, duct, wire and bundle assembly |
| geometry/annularDomain.py | Concentric axial radius profile |
| meshing/meshSettings.py | Typed planar, axisymmetric, axial layer and volume settings |
| meshing/csgMesh.py | General Boolean transverse mesh and constant-section prism sweep |
| meshing/radialGrid.py | Reduced pipe mesh |
| meshing/axisymmetricGrid.py | Orthogonal annular control volumes |
| meshing/seeds.py | Named surface and fluid seed settings |
| diagnostics/progress.py | Real residual/update events, console and live plot |
| solvers/ | Actual numerical operators and closures |

## Example: graded 3D annulus with compact rotational periodicity

~~~python
from numericalResearch import Model, Water, DevelopedInlet, ProjectionSettings
from numericalResearch.geometry import Cylinder, FluidDomain, StructuralDomain
from numericalResearch.meshing import GradedMeshSettings, SurfaceSeed
from numericalResearch.solvers import Boundary, SST
from numericalResearch.diagnostics.progress import SolverProgress

# Geometry and material.
envelope = FluidDomain("outer", Cylinder(0.01270), 0.02540)
pin = StructuralDomain("pin", Cylinder(0.00762), 0.02540, surfaceName="heated")
collar = StructuralDomain("collar", Cylinder(0.01016), 0.00508,
                          z0=0.01016, surfaceName="heated")
geometry = envelope - (pin + collar)
model = Model(geometry, Water(), progress=SolverProgress(livePlot=True))

# Generate the mesh before assigning conditions.
meshSettings = GradedMeshSettings(
    periodicStencil=True,
    coreSpacing=0.0004,
    layers=4,
    totalThickness=0.00035,
    growth=1.25,
    angularPoints=192,
    surfaceSeeds=(SurfaceSeed(pin, circumferentialPoints=192),),
)
mesh = model.generateMesh(meshSettings)
geometry.plot()
# Plot a small/coarse mesh first; full mesh plotting has a facet budget.
# mesh.plot(maxFaces=100000)

# Conditions on the physical mesh patches.
model.setBoundaries({
    "inlet": DevelopedInlet(0.05, 293.15),
    "outlet": Boundary.outlet(0.0),
    "heated": Boundary.noSlip(3, heatFlux=20000.0),
    "outer": Boundary.noSlip(3),
})

# Numerical settings, time integration, field access.
model.configureProjection(SST(), ProjectionSettings(dt=0.02))
for step in range(50):
    metrics = model.step()

temperature = model.results.field("temperature")
model.results.saveProgress("results")
~~~

For a full 3D graded mesh set periodicStencil=False; for meridional triangles set dimension=2 and periodicStencil=False. For the general incompressible FE solver use configureFlow(Laminar() or SST(), FlowSettings(), initial=...), followed by step(dt) or steady(). The general solver accepts arbitrary supported Boundary conditions; projection requires a developed inlet, zero modified outlet pressure, uniform heated no-slip inner wall and adiabatic no-slip duct. The radial pipe backend uses configurePipe(PipeSettings()) and steady().

## Constructive geometry and component seeds

`Model` accepts a named `Domain`, not a raw shape or specialized profile. Use `FluidDomain` and `StructuralDomain` to assign a role and axial interval. `+` unions same-role regions; `-` subtracts an occupied region and retains the left role. Leaves remain immutable and named. Materials must match the solved region: liquid for fluid, solid for structure. Use `SurfaceSeed(primitive, ...)` on an actual primitive, or its unique name. Shared patch names intentionally group physical surfaces for solvers with uniform boundary conditions.

The Boolean algorithm in `PlanarMeshSettings` produces transverse triangles from arbitrary supported Boolean sections and prisms for constant-section connected extrusions. `SeededMesher`/`RadialPrismMesher` recognize full-length circular pins and attached helical wires within supported duct shapes. `GradedAnnulusMesher` recognizes concentric cylinders and axial shoulders, resolving all requested axial and circumferential seed constraints to common conforming partitions. Unsupported topology or seed combinations fail explicitly.

## Capabilities and limits

- Named surface seeds: circumferential counts on pins/wires/circular ducts, points per polygon face, surface spacing and maximum axial spacing; shared axial partition for conforming sweeps. Refine with InflationZone and RefinementSettings on supported meshing strategies.
- Materials are constant reference properties, not validated correlations or structural allowables. Solid materials are available for future mechanics coupling; this API does not implement new solid or conjugate heat transfer solvers.
- Projection results use the native local/cylindrical velocity frame; pressure returned by ModelResults.field is Pa and absolute temperature is K. The reduced pipe uses its documented radial fields. Full history of large fields is sampled by the benchmark, not stored automatically at every step.
- A live window requires an interactive Matplotlib backend. Headless execution stores measured progress to CSV/SVG. Direct LU has no iterative count. Picard field updates and algebraic residuals are different quantities.
- Existing numerical convergence and geometry/mesh limitations remain; this refactor is not a new CFD validation.
