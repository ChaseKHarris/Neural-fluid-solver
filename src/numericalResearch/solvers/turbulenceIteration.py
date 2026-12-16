"""Nested SST fixed-point iteration with frozen physical velocity.

The original SST transport map is supplied by IncompressibleSolver.
Each call uses the same old-time RHS and rate, regardless of inner iteration.
A separate Anderson history belongs to each frozen-velocity subproblem.
"""
from dataclasses import dataclass
from time import perf_counter
import numpy as np
from .nonlinear import AndersonSettings, AndersonAccelerator, FieldLayout


@dataclass(frozen=True)
class TurbulenceIterationSettings:
    enabled: bool = False
    maxInnerIterations: int = 10
    tolerance: float = 5e-4
    relaxation: float = .85
    anderson: AndersonSettings = AndersonSettings(enabled=True,depth=4)
    limitPositiveTrials: bool = True

    def __post_init__(self):
        if (type(self.maxInnerIterations) is not int or self.maxInnerIterations<1
                or not 0<self.tolerance<1 or not 0<self.relaxation<=1):
            raise ValueError("Invalid nested turbulence iteration controls")


def positiveTrial(candidate, fallback, floor, fixed):
    """Keep a trial local to the admissible domain; not a solution correction.

    Nodes with an inadmissible trial use the ordinary positive relaxed
    iterate. Boundary values are restored exactly. The modified candidate
    must still pass a fresh fixed-point evaluation.
    """
    result=candidate.copy()
    bad=(~np.isfinite(result)) | (result<floor)
    ids,values=fixed
    bad[ids]=False
    result[bad]=np.maximum(fallback[bad],floor)
    result[ids]=values
    return result,int(np.count_nonzero(bad))


class TurbulenceIteration:
    """Solve k and omega at fixed velocity; no momentum assembly here."""

    def __init__(self,solver,fixed,diagnostics):
        self.solver=solver
        self.fixed={name:fixed[name] for name in ("k","omega")}
        self.settings=solver.settings.turbulenceIteration
        self.diagnostics=diagnostics

    def _enforce(self,fields):
        for name,(ids,values) in self.fixed.items():
            fields[name][ids]=values
        return fields

    def _valid(self,fields):
        return (all(np.isfinite(a).all() for a in fields.values())
                and np.all(fields["k"]>=0) and np.all(fields["omega"]>0))

    def evaluate(self,velocity,fields,reference,rate,time,outerIteration):
        t=perf_counter()
        try:
            k,w,nclip=self.solver._turbulence(velocity,fields["k"],fields["omega"],reference,rate,time)
            return self._enforce(dict(k=k,omega=w)),nclip
        finally:
            self.diagnostics["turbulenceEvaluations"]+=1
            self.diagnostics["turbulenceSeconds"]+=perf_counter()-t

    def solve(self,velocity,fields,reference,rate,time,outerIteration,first,firstClipped):
        """First transport evaluation is already available from the raw map.

        Return the last admissible iterate, not an unevaluated extrapolation.
        Exhausting the inner budget is allowed; the outer gate independently
        checks the original coupled map, so inner convergence is not required
        for accepting an outer iteration.
        """
        s=self.settings
        if self.solver.progress is not None:
            self.solver.progress.emit('SST inner','outer iteration',outerIteration)
        layout=FieldLayout(fields)
        accelerator=AndersonAccelerator(s.anderson,layout)
        current={k:v.copy() for k,v in fields.items()}
        mapped,nclip=first,firstClipped
        pending=None
        clipped=0
        converged=False
        error=np.inf
        for i in range(1,s.maxInnerIterations+1):
            if i>1:
                try:
                    mapped,nclip=self.evaluate(velocity,current,reference,rate,time,outerIteration)
                except (RuntimeError,FloatingPointError,np.linalg.LinAlgError):
                    if pending is None: raise
                    current,error=pending
                    pending=None
                    accelerator.clear()
                    self.diagnostics["turbulenceAndersonRejected"]+=1
                    continue
            x,y=layout.pack(current),layout.pack(mapped)
            scales=layout.scales(x,y)
            updates=layout.updates(x,y,scales)
            error=max(updates.values())
            if self.solver.progress is not None:
                for name,value in updates.items():
                    self.solver.progress.emit("SST inner",f"relative {name} update",value,i,"nonlinear")
            valid=np.isfinite(error) and self._valid(mapped)
            if pending is not None:
                fallback,baseline=pending
                pending=None
                if not valid or error>s.anderson.safeguardGrowth*baseline:
                    current=fallback
                    error=baseline
                    accelerator.clear()
                    self.diagnostics["turbulenceAndersonRejected"]+=1
                    continue
                self.diagnostics["turbulenceAndersonAccepted"]+=1
            if not valid:
                raise RuntimeError("Nonphysical SST fixed-point map")
            clipped=max(clipped,nclip)
            if error<=min(s.tolerance,self.solver.settings.tolerance):
                converged=True
                break
            plain=self._enforce(layout.unpack(x+s.relaxation*(y-x)))
            if i<s.maxInnerIterations:
                trial=accelerator.propose(x,y,scales,s.relaxation,i)
                if trial is not None:
                    candidate=self._enforce(layout.unpack(trial))
                    if s.limitPositiveTrials:
                        for name,floor in (("k",self.solver.model.kFloor),("omega",self.solver.model.omegaFloor)):
                            candidate[name],limited=positiveTrial(candidate[name],plain[name],floor,self.fixed[name])
                            self.diagnostics["turbulenceLimitedNodes"]+=limited
                    if self._valid(candidate):
                        pending=(plain,error)
                        current=candidate
                        self.diagnostics["turbulenceAndersonProposals"]+=1
                        continue
                    accelerator.clear()
            current=plain
        self.diagnostics["turbulenceSubproblems"]+=1
        self.diagnostics["turbulenceConvergedSubproblems"]+=int(converged)
        self.diagnostics["lastInnerUpdate"]=float(error) if np.isfinite(error) else None
        return current,clipped

