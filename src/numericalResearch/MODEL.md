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
| geometry/shapes.py | Independent physical shape primitives |
| geometry/components.py | Named pin, duct, wire and bundle assembly |
| geometry/annularDomain.py | Concentric axial radius profile |
| meshing/meshSettings.py | Mesh2D and Mesh3D requests |
| meshing/radialGrid.py | Reduced pipe mesh |
| meshing/axisymmetricGrid.py | Orthogonal annular control volumes |
| meshing/seeds.py | Named surface and fluid seed settings |
| diagnostics/progress.py | Real residual/update events, console and live plot |
| solvers/ | Actual numerical operators and closures |

## Example: graded 3D annulus with compact rotational periodicity

~~~python
from numericalResearch import Model, Water, DevelopedInlet, ProjectionSettings
from numericalResearch.geometry import annularDomain
from numericalResearch.meshing import Mesh3D, GradedAnnulusMesher
from numericalResearch.solvers import Boundary, SST
from numericalResearch.diagnostics.progress import SolverProgress

# Geometry and material.
geometry = annularDomain(
    innerRadius=0.00762,
    outerRadius=0.01270,
    length=0.02540,
    radiusChanges=((0.01016, 0.01016), (0.01524, 0.00762)),
)
model = Model(geometry, Water(), progress=SolverProgress(livePlot=True))

# Generate the mesh before assigning conditions.
mesher = GradedAnnulusMesher(
    coreSpacing=0.0004,
    layers=4,
    totalThickness=0.00035,
    growth=1.25,
    angularPoints=192,
)
mesh = model.generateMesh(Mesh3D(periodicStencil=True), mesher)
geometry.plot()
mesh.plot(maxFaces=20000)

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

For a full 3D graded mesh use Mesh3D() instead; for independent meridional triangles use Mesh2D(plane=AxisPlane("y", 0.)). For the general incompressible FE solver use configureFlow(Laminar() or SST(), FlowSettings(), initial=...), followed by step(dt) or steady(). The general solver accepts arbitrary supported Boundary conditions; projection requires a developed inlet, zero modified outlet pressure, uniform heated no-slip inner wall and adiabatic no-slip duct. The radial pipe backend uses configurePipe(PipeSettings()) and steady().

## Capabilities and limits

- Named surface seeds: circumferential counts on pins/wires/circular ducts, points per polygon face, surface spacing and maximum axial spacing; shared axial partition for conforming sweeps. Refine with InflationZone and RefinementSettings on supported meshing strategies.
- Materials are constant reference properties, not validated correlations or structural allowables. Solid materials are available for future mechanics coupling; this API does not implement new solid or conjugate heat transfer solvers.
- Projection results use the native local/cylindrical velocity frame; pressure returned by ModelResults.field is Pa and absolute temperature is K. The reduced pipe uses its documented radial fields. Full history of large fields is sampled by the benchmark, not stored automatically at every step.
- A live window requires an interactive Matplotlib backend. Headless execution stores measured progress to CSV/SVG. Direct LU has no iterative count. Picard field updates and algebraic residuals are different quantities.
- Existing numerical convergence and geometry/mesh limitations remain; this refactor is not a new CFD validation.
