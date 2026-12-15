"""Model lifecycle: geometry, material, generated mesh, conditions and solution."""
from dataclasses import dataclass, field
from typing import Any
from types import MappingProxyType
from pathlib import Path

import numpy as np

from .materials import Material, Liquid, Water
from .geometry import Domain, DomainKind
from .geometry.domainProfiles import annularProfile, pipeProfile
from .meshing import Mesh, MeshLayerStack, PeriodicPrismStencil, AxisymmetricGrid
from .solvers.axisymmetric import AxisymmetricSolver
from .meshing.radialGrid import RadialMesh, RadialGrid
from .solvers.fullyDevelopedPipe import FullyDevelopedPipeSolver, PipeSettings
from .diagnostics.progress import SolverProgress
from .solvers.incompressible import IncompressibleSolver, FlowSettings, FlowResult
from .solvers.flowBoundary import Boundary
from .solvers.turbulence import Laminar, SST
from .solvers.projectedFlow import ProjectedFlow
from .solvers.periodicPrismFlow import PeriodicPrismFlow
from .solvers.compactPeriodicPrismFlow import CompactPeriodicPrismFlow


@dataclass(frozen=True)
class DevelopedInlet:
    """Specialized concentric annulus inlet: mean velocity and temperature."""
    meanVelocity: float
    temperature: float = 293.15

    def __post_init__(self) -> None:
        if not np.isfinite([self.meanVelocity, self.temperature]).all() or min(self.meanVelocity, self.temperature) <= 0:
            raise ValueError("Positive finite inlet velocity and temperature required")


@dataclass(frozen=True)
class ProjectionSettings:
    """Controls for the restricted annular projection solvers."""
    dt: float = .02
    turbulenceIntensity: float = .05
    turbulenceLengthScaleFraction: float = .07
    turbulentPrandtl: float = .9
    pressureStabilization: float = .02
    linearTolerance: float = 1e-10
    residualTolerance: float = 1e-9
    iluDropTolerance: float = 1e-3
    iluFillFactor: float = 8.
    maxLinearIterations: int = 150

    def common(self) -> dict:
        return dict(dt=self.dt, turbulenceIntensity=self.turbulenceIntensity,
                    turbulenceLengthScaleFraction=self.turbulenceLengthScaleFraction,
                    turbulentPrandtl=self.turbulentPrandtl,
                    pressureStabilization=self.pressureStabilization)

    def iterative(self) -> dict:
        return dict(linearTolerance=self.linearTolerance, residualTolerance=self.residualTolerance,
                    iluDropTolerance=self.iluDropTolerance, iluFillFactor=self.iluFillFactor,
                    maxLinearIterations=self.maxLinearIterations)


@dataclass
class ModelResults:
    """Latest accepted result plus scalar step records and solver diagnostics.

    Full field history is deliberately not retained automatically. A caller
    may sample the latest solution without storing every large timestep.
    """
    progress: SolverProgress
    latest: Any = None
    history: list[dict] = field(default_factory=list)

    def field(self, name: str) -> np.ndarray:
        """Return a field of the latest solution; pressure in Pa, temperature in K."""
        if self.latest is None:
            raise RuntimeError("No solved fields available")
        if isinstance(self.latest, FlowResult):
            return np.asarray(getattr(self.latest.state, name))
        return np.asarray(self.latest[name])

    def saveProgress(self, directory: Path, *, prefix: str = '') -> None:
        """Save the recorded diagnostics and a static residual history."""
        import matplotlib.pyplot as plt
        directory = Path(directory)
        self.progress.save(directory / (prefix + "progress.csv"))
        figure = self.progress.plot()
        figure.savefig(directory / (prefix + "progress.svg"))
        plt.close(figure)


class Model:
    """Main user-facing model; numerical backends remain independent of it.

    Build a mesh, assign conditions to its physical patches, configure a
    compatible solver, then advance the solution. Regenerating a mesh or
    changing a condition invalidates the previous solver and results.
    """

    def __init__(self, geometry: Domain, material: Material = Water(), *,
                 progress: SolverProgress | None = None) -> None:
        self._validateMaterial(geometry, material)
        self._geometry = geometry
        self._material = material
        self.mesh = None
        self.meshLayers = None
        self.meshSettings = None
        self._boundaries: dict[str, Boundary | DevelopedInlet] = {}
        self.solver = None
        self.solverSettings = None
        self._state = None
        self.progress = progress if progress is not None else SolverProgress()
        self.results = ModelResults(self.progress)

    @staticmethod
    def _validateMaterial(geometry: Domain, material: Material) -> None:
        """Physical role and assigned material must be consistent."""
        from .materials import Solid
        if not isinstance(geometry, Domain):
            raise TypeError("Model geometry must be a named physical Domain")
        expected = Liquid if geometry.kind == DomainKind.FLUID else Solid
        if not isinstance(material, expected):
            raise TypeError(f"{geometry.kind.value} region requires a {expected.__name__} material")

    @property
    def geometry(self) -> Domain:
        return self._geometry

    @property
    def material(self) -> Material:
        return self._material

    @property
    def boundaries(self):
        """Read-only boundary assignments; use setBoundary or setBoundaries."""
        return MappingProxyType(self._boundaries)

    def setGeometry(self, geometry: Domain) -> None:
        """Replace geometry and invalidate the mesh, boundary assignments and results."""
        self._validateMaterial(geometry, self.material)
        self._geometry = geometry
        self.mesh = None
        self.meshLayers = None
        self.meshSettings = None
        self._boundaries.clear()
        self._invalidate()

    def setMaterial(self, material: Material) -> None:
        """Replace material without remeshing; invalidate the assembled solver."""
        self._validateMaterial(self.geometry, material)
        self._material = material
        self._invalidate()

    def _invalidate(self) -> None:
        self.solver = None
        self.solverSettings = None
        self._state = None
        if self.progress.events:
            self.progress.reset()
        self.results = ModelResults(self.progress)

    def generateMesh(self, settings):
        """Generate from a mesh settings object (sizing, seeds, algorithm and topology).\n\n        MeshLayerSettings returns matching axial layers for review. Pass those\n        layers in PrismMeshSettings to assemble the actual volume.\n        """
        mesh = settings.generate(self.geometry)
        if isinstance(mesh, MeshLayerStack):
            self.meshLayers = mesh
            self.mesh = None
        else:
            self.mesh = mesh
            candidate = getattr(settings, "layers", None)
            self.meshLayers = candidate if isinstance(candidate, MeshLayerStack) else None
        self.meshSettings = settings
        self._boundaries.clear()
        self._invalidate()
        return mesh

    def _validateBoundary(self, name: str, condition: Boundary | DevelopedInlet) -> None:
        """Validate a condition without mutating the configured problem."""
        if self.mesh is None:
            raise RuntimeError("Generate the mesh before assigning boundaries")
        if name not in self.mesh.surfaceNames:
            raise KeyError(f"Unknown mesh patch {name}")
        if not isinstance(condition, (Boundary, DevelopedInlet)):
            raise TypeError("Expected a physical boundary condition")

    def setBoundary(self, name: str, condition: Boundary | DevelopedInlet) -> None:
        """Assign a condition to an existing named physical mesh patch."""
        self.setBoundaries({name: condition})

    def setBoundaries(self, conditions: dict[str, Boundary | DevelopedInlet]) -> None:
        """Validate an entire update before replacing conditions and invalidating results."""
        for name, condition in conditions.items():
            self._validateBoundary(name, condition)
        self._boundaries.update(conditions)
        self._invalidate()

    def _checkFlow(self) -> None:
        if not isinstance(self.material, Liquid):
            raise TypeError("Flow solver requires a liquid material")
        if self.mesh is None or set(self.boundaries) != set(self.mesh.surfaceNames):
            raise ValueError("Every physical mesh patch requires a boundary condition")

    def configureFlow(self, closure: Laminar | SST, settings: FlowSettings,
                      *, initial: dict | None = None, bodyForce=None, linearReducer=None, execution=None) -> IncompressibleSolver:
        """Set up the general mesh-based incompressible solver."""
        self._checkFlow()
        if not isinstance(self.mesh, Mesh) or any(not isinstance(b, Boundary) for b in self.boundaries.values()):
            raise TypeError("General solver requires a full mesh and general Boundary conditions")
        self._invalidate()
        self.solverSettings = settings
        from .execution import ExecutionSettings
        self.solver = IncompressibleSolver(self.mesh, self.boundaries, self.material,
                                           closure, settings, bodyForce, progress=self.progress, linearReducer=linearReducer,
                                           execution=ExecutionSettings() if execution is None else execution)
        self._state = self.solver.initial(**(initial or {}))
        return self.solver

    def configureProjection(self, closure: Laminar | SST,
                            settings: ProjectionSettings) -> ProjectedFlow | PeriodicPrismFlow | AxisymmetricSolver:
        """Set up the annular projection solver using only its supported BCs.

        Reject unsupported pressure, wall velocity, thermal or turbulence
        inputs instead of silently substituting a backend default.
        """
        self._checkFlow()
        if not isinstance(closure, (Laminar, SST)):
            raise TypeError("Projection requires concentric annular geometry and laminar/SST closure")
        profile = annularProfile(self.geometry)
        if isinstance(closure, SST) and closure != SST():
            raise ValueError("Projection uses the fixed SST closure constants")
        if set(self.boundaries) != {'inlet', 'outlet', 'heated', 'outer'}:
            raise ValueError('Projection requires inlet/outlet/heated/outer mesh patches')
        inlet = self.boundaries["inlet"]
        outlet = self.boundaries["outlet"]
        inner = self.boundaries["heated"]
        outer = self.boundaries["outer"]
        if not isinstance(inlet, DevelopedInlet) or not isinstance(inner, Boundary):
            raise ValueError("Projection requires a developed inlet and heated no-slip wall")
        if outlet != Boundary.outlet(0.):
            raise ValueError("Projection requires zero modified outlet pressure")
        dimension = 2 if isinstance(self.mesh, AxisymmetricGrid) or getattr(self.mesh, 'cellType', None) == 'triangle' else 3
        if outer != Boundary.noSlip(dimension):
            raise ValueError("Projection requires adiabatic no-slip duct")
        if not isinstance(inner.heatFlux, (int, float)) or inner.heatFlux <= 0 or inner != Boundary.noSlip(dimension, heatFlux=inner.heatFlux):
            raise ValueError("Projection requires positive uniform inner-wall heat flux")
        self._invalidate()
        self.solverSettings = settings
        controls = dict(mode="sst" if isinstance(closure, SST) else "laminar",
                        heat=inner.heatFlux, speed=inlet.meanVelocity, liquid=self.material,
                        progress=self.progress, **settings.common())
        if isinstance(self.mesh, AxisymmetricGrid):
            self.solver = AxisymmetricSolver(self.mesh, controls['mode'], inlet.meanVelocity,
                inner.heatFlux, self.material, inlet.temperature, settings.dt,
                turbulenceIntensity=settings.turbulenceIntensity,
                turbulenceLengthScaleFraction=settings.turbulenceLengthScaleFraction,
                turbulentPrandtl=settings.turbulentPrandtl, progress=self.progress)
        elif isinstance(self.mesh, PeriodicPrismStencil):
            if self.mesh.compact:
                self.solver = CompactPeriodicPrismFlow(profile, self.mesh, **controls, **settings.iterative())
            else:
                self.solver = PeriodicPrismFlow(profile, self.mesh, **controls)
        else:
            self.solver = ProjectedFlow(profile, self.mesh, **controls)
        return self.solver

    def configurePipe(self, settings: PipeSettings) -> FullyDevelopedPipeSolver:
        """Configure the reduced fully-developed circular pipe problem."""
        self._checkFlow()
        if not isinstance(self.mesh, RadialGrid):
            raise TypeError("Reduced pipe solver requires a radial pipe mesh")
        pipeProfile(self.geometry)
        inlet = self.boundaries["inlet"]
        wall = self.boundaries["wall"]
        if not isinstance(inlet, DevelopedInlet) or not isinstance(wall, Boundary):
            raise ValueError("Pipe solver requires mean inlet velocity and heated wall")
        if self.boundaries["outlet"] != Boundary.outlet(0.):
            raise ValueError("Pipe outlet pressure must be zero")
        if not isinstance(wall.heatFlux, (int, float)) or wall.heatFlux <= 0 or wall != Boundary.noSlip(3, heatFlux=wall.heatFlux):
            raise ValueError("Pipe requires positive uniform heat flux on a stationary wall")
        self._invalidate()
        self.solverSettings = settings
        self.solver = FullyDevelopedPipeSolver(
            self.mesh, self.geometry.length, self.material, inlet.meanVelocity,
            wall.heatFlux, inlet.temperature, settings, self.progress,
        )
        return self.solver

    def step(self, dt: float | None = None):
        """Advance one timestep, retain the latest accepted state and diagnostics."""
        if self.solver is None:
            raise RuntimeError("Configure a solver first")
        if isinstance(self.solver, FullyDevelopedPipeSolver):
            raise TypeError('Reduced pipe solver is steady only')
        if isinstance(self.solver, IncompressibleSolver):
            if dt is None:
                raise ValueError("General transient solver requires a timestep")
            result = self.solver.step(self._state, dt)
            self._state = result.state
            self.results.latest = result
            self.results.history.append(dict(time=result.state.time, iterations=result.iterations,
                                             relativeUpdate=result.relativeUpdate,
                                             divergenceRMS=result.divergenceRMS,
                                             netVolumeFlux=result.netVolumeFlux))
            return result
        if dt is not None and not np.isclose(dt, self.solver.dt):
            raise ValueError("Projection timestep is fixed at initialization")
        self.solver.step()
        metrics = self.solver.metrics()
        self.results.history.append(metrics)
        # Projection solver arrays are updated in place; store a latest snapshot.
        inlet = self.boundaries['inlet']
        self.results.latest = dict(velocity=self.solver.u.copy(), temperatureRise=self.solver.T.copy(),
                                   temperature=self.solver.T + inlet.temperature,
                                   pressure=self.material.density * self.solver.p, k=self.solver.k.copy(),
                                   omega=(self.solver.w if isinstance(self.solver, AxisymmetricSolver) else self.solver.omega).copy(), metrics=metrics)
        return metrics

    def steady(self) -> FlowResult | dict:
        """Solve a configured steady flow model."""
        if isinstance(self.solver, FullyDevelopedPipeSolver):
            result = self.solver.steady()
            self.results.latest = result
            self.results.history.append({key: value for key, value in result.items() if np.isscalar(value)})
            return result
        if not isinstance(self.solver, IncompressibleSolver):
            raise TypeError("Steady flow requires the general incompressible solver")
        result = self.solver.steady(self._state)
        self._state = result.state
        self.results.latest = result
        self.results.history.append(dict(time=result.state.time, iterations=result.iterations,
                                         relativeUpdate=result.relativeUpdate,
                                         divergenceRMS=result.divergenceRMS))
        return result
