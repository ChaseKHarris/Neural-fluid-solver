"""Reusable numerical and incompressible flow solvers."""
from .linear import LinearResult, SparseFactorization, jacobiPreconditioner, solveLinear
from .multigrid import AlgebraicMultigrid
from .incompressible import IncompressibleSolver, FlowSettings, FlowState, FlowResult
from .flowBoundary import Boundary
from .turbulence import Laminar, SST

from numericalResearch.materials import Liquid
