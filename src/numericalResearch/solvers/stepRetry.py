"""Bounded full-order retry without advancing the physical old-time state."""
from dataclasses import dataclass, replace
from time import perf_counter


@dataclass(frozen=True)
class StepRetrySettings:
    enabled: bool = True
    iterationMultiplier: int = 2

    def __post_init__(self):
        if type(self.iterationMultiplier) is not int or self.iterationMultiplier<1:
            raise ValueError("Retry iteration multiplier must be a positive integer")


class StepRetryError(RuntimeError):
    def __init__(self, attempts):
        self.attempts=attempts
        super().__init__("Physical step solver failed: "+str(attempts[-1].get("error")))


def solveAcceptedStep(solver,state,dt,previousState,assess,settings=StepRetrySettings()):
    """At most one strict retry. assess(result, elapsed) returns physical metrics."""
    original=solver.settings
    backend=solver.linearReducer
    retry=settings.enabled and (backend is None or getattr(backend,"supportsInexact",False))
    attempts=[]
    start=perf_counter()
    progress=solver.progress
    stepBefore=progress.step if progress is not None else None
    try:
        for attempt in range(1,3 if retry else 2):
            if progress is not None:
                progress.step=stepBefore
            if attempt==2:
                if backend is not None:
                    backend.clear()
                solver.settings=replace(original,
                    maxIterations=original.maxIterations*settings.iterationMultiplier,
                    inexactLinear=replace(original.inexactLinear,enabled=False),
                    temporalPredictor=replace(original.temporalPredictor,enabled=False),
                    anderson=replace(original.anderson,enabled=False),
                    turbulenceIteration=replace(original.turbulenceIteration,enabled=False))
            t=perf_counter()
            try:
                result=solver.step(state,dt,raiseOnFailure=False,
                                   previousState=previousState if attempt==1 else None)
            except RuntimeError as exc:
                attempts.append(dict(attempt=attempt,accepted=False,
                    elapsedSeconds=perf_counter()-t,error=str(exc)))
                if attempt==2 or not retry:
                    raise StepRetryError(attempts) from exc
                continue
            row=assess(result,perf_counter()-t)
            attempts.append(dict(attempt=attempt,accepted=bool(row["accepted"]),
                elapsedSeconds=perf_counter()-t,converged=bool(result.converged),
                iterations=result.iterations,relativeUpdate=result.relativeUpdate,
                massImbalanceFraction=row.get("massImbalanceFraction"),
                graphEnergyResidualW=row.get("graphEnergyResidualW"),
                minimumTemperatureK=row.get("minimumTemperatureK"),
                minimumK=row.get("minimumK"),minimumOmega=row.get("minimumOmega"),
                nonlinear=solver.nonlinearDiagnostics.copy()))
            if row["accepted"] or attempt==2 or not retry:
                row["attempts"]=attempts
                row["elapsedSeconds"]=perf_counter()-start
                return result,row
    finally:
        solver.settings=original
        solver._activeLinearTolerance=original.linearTolerance
