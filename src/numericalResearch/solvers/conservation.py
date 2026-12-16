"""Conservation policy and exact FE boundary-flux monitor.

The monitor uses the same oriented face quadrature as the boundary loads
and benchmark surface statistics. No modification of the velocity field.
"""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class ConservationSettings:
    """Optional nonlinear mass gate; None preserves the general solver default.

    Relative error uses total net inflow across boundary patches. For zero
    inflow only, the absolute volume-flux tolerance (m^dim/s) applies.
    """
    massImbalanceTolerance: float | None = None
    zeroFlowAbsoluteTolerance: float = 1e-16

    def __post_init__(self):
        t=self.massImbalanceTolerance
        if t is not None and (not np.isfinite(t) or not 0<t<1):
            raise ValueError("Invalid relative mass tolerance")
        if not np.isfinite(self.zeroFlowAbsoluteTolerance) or self.zeroFlowAbsoluteTolerance<=0:
            raise ValueError("Invalid absolute mass tolerance")


class BoundaryFluxMonitor:
    """Precompute compact patch-local linear functionals of nodal velocity."""

    def __init__(self, boundaries):
        self.patches=[]
        for _,nodes,rules in boundaries.patches:
            weights=np.zeros((len(nodes),boundaries.fe.dim))
            for ids,N,_,A in rules:
                np.add.at(weights,np.searchsorted(nodes,ids),N[:,None]*A)
            self.patches.append((nodes.copy(),weights))

    def measure(self, velocity, settings):
        flux=np.array([np.einsum("ij,ij->",velocity[ids],w)
                       for ids,w in self.patches])
        signed=float(flux.sum())
        inflow=float(-np.minimum(flux,0.).sum())
        absolute=abs(signed)
        relative=absolute/inflow if inflow>0. else None
        tolerance=settings.massImbalanceTolerance
        passed=(tolerance is None or
                (absolute<settings.zeroFlowAbsoluteTolerance if inflow<=settings.zeroFlowAbsoluteTolerance
                 else relative<tolerance))
        return dict(netVolumeFlux=signed,inflowVolumeFlux=inflow,
                    massImbalanceFraction=relative,passed=bool(passed))

