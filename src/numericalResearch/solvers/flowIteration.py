"""Flow-specific fixed-point orchestration.

Owns only nonlinear iteration policy; the IncompressibleSolver supplies
the existing momentum and closure maps. Old-time fields are never replaced
by the predictor. Temperature is solved separately at strict tolerance.
"""
import numpy as np
from .nonlinear import FieldLayout, AndersonAccelerator


class FlowIteration:
    def __init__(self, solver, old, dt, previousState):
        self.solver = solver
        self.old = old
        self.dt = dt
        self.settings = solver.settings
        self.time = old.time if dt is None else old.time+dt
        self.active = ["velocity", "pressure"]
        from .turbulence import SST, PrescribedSST
        if isinstance(solver.model, SST) and not isinstance(solver.model, PrescribedSST):
            self.active += ["k", "omega"]
        self.fields = {name:getattr(old,name).copy() for name in self.active}
        self.fixed = {}
        for name in self.active:
            if name == "pressure":
                self.fixed[name] = (np.array([0]), np.array([0.])) if solver.bc.closed else (np.empty(0,int), np.empty(0))
            else:
                self.fixed[name] = solver.bc.fixed(name,self.time,solver.wallOmega)
        self.layout = FieldLayout(self.fields)
        self.accelerator = AndersonAccelerator(self.settings.anderson,self.layout)
        self.diagnostics = dict(andersonProposals=0, andersonAccepted=0,
                                andersonRejected=0, predictorFields=[], evaluations=0,
                                strictEvaluations=0, inexactEvaluations=0, fieldUpdates={})
        self._predict(previousState)
        # Projection is required for a reduced-order initial state. It also
        # seeds the full-order Krylov guess with the predicted physical state.
        if solver.linearReducer is not None:
            f = solver.fe
            ids, values = self.fixed["velocity"]
            fixed = np.concatenate([ids+i*f.n for i in range(f.dim)])
            prescribed = values.T.ravel()
            if solver.bc.closed:
                fixed = np.r_[fixed,f.dim*f.n]
                prescribed = np.r_[prescribed,0.]
            uv = solver.linearReducer.projectInitial(
                "momentum",np.r_[self.fields["velocity"].T.ravel(),
                                  self.fields["pressure"]/solver.liquid.density],
                fixed,prescribed)
            self.fields["velocity"] = uv[:f.dim*f.n].reshape(f.dim,f.n).T
            self.fields["pressure"] = uv[f.dim*f.n:]*solver.liquid.density
        self._enforce(self.fields)

    def _enforce(self, fields):
        for name, a in fields.items():
            ids, values = self.fixed[name]
            a[ids] = values
        return fields

    def _valid(self, fields):
        if not all(np.isfinite(a).all() for a in fields.values()):
            return False
        if "k" in fields:
            return bool(np.all(fields["k"]>=0) and np.all(fields["omega"]>0))
        return True

    def _predict(self, previous):
        s = self.settings.temporalPredictor
        reducer = self.solver.linearReducer
        if (not s.enabled or self.dt is None or previous is None
                or (reducer is not None and not getattr(reducer,'supportsInexact',False))):
            return
        if previous.meshId != self.old.meshId or not previous.time < self.old.time:
            raise ValueError("Predictor requires an earlier state on the same mesh")
        ratio = self.dt/(self.old.time-previous.time)
        for name in self.active:
            a, b = self.fields[name], getattr(previous,name)
            if a.shape != b.shape or not np.isfinite(b).all():
                raise ValueError("Invalid previous predictor field")
            candidate = s.predict(a,b,ratio)
            ids, values = self.fixed[name]
            candidate[ids] = values
            # Reject a nonphysical field prediction instead of clipping it.
            if np.isfinite(candidate).all() and (name!="k" or np.all(candidate>=0)) and (name!="omega" or np.all(candidate>0)):
                self.fields[name] = candidate
                self.diagnostics["predictorFields"].append(name)

    def _map(self, fields, localRate, reference, force, linearTolerance):
        solver = self.solver
        u,p = fields["velocity"],fields["pressure"]
        k = fields.get("k",self.old.k)
        omega = fields.get("omega",self.old.omega)
        solver._activeLinearTolerance = linearTolerance
        try:
            c = solver._closure(u,k,omega)
            un,pn = solver._momentum(u,c["nut"],localRate,reference.velocity,self.time,force)
            mapped = dict(velocity=un,pressure=pn)
            clipped = 0
            if "k" in fields:
                kn,wn,clipped = solver._turbulence(un,k,omega,reference,localRate,self.time)
                mapped.update(k=kn,omega=wn)
            return self._enforce(mapped),clipped
        finally:
            solver._activeLinearTolerance = self.settings.linearTolerance

    def solve(self, force, rate):
        from .incompressible import FlowState
        solver,s = self.solver,self.settings
        fields = self.fields
        previousError = np.inf
        relaxation = s.relaxation
        pending = None
        clipped = 0
        error = np.inf
        converged = False
        strictNext = False
        # Reduced models do not have an exact full-order algebraic gate.
        # Leave their tolerance unchanged; Anderson is a full-order option
        # until projected nonlinear acceleration is independently validated.
        fullOrder = solver.linearReducer is None or getattr(solver.linearReducer,"supportsInexact",False)
        for it in range(1,s.maxIterations+1):
            pseudo = self.dt is None and it<=s.pseudoIterations
            if pseudo or (self.dt is None and it==s.pseudoIterations+1):
                self.accelerator.clear()
            localRate = 1/(s.pseudoTimeStep*s.pseudoGrowth**(it-1)) if pseudo else rate
            reference = (FlowState(fields["velocity"].copy(),fields["pressure"].copy(),
                                   self.old.temperature,fields.get("k",self.old.k).copy(),
                                   fields.get("omega",self.old.omega).copy(),self.time,solver.meshId)
                         if pseudo else self.old)
            strict = s.linearTolerance
            tolerance = strict
            if (fullOrder and getattr(solver.linearReducer,"supportsInexact",False)
                    and not pseudo and not strictNext and pending is None and it<s.maxIterations
                    and (not s.anderson.enabled or it < s.anderson.startIteration)):
                tolerance = s.inexactLinear.tolerance(previousError,s.tolerance,strict)
            self.diagnostics["evaluations"] += 1
            self.diagnostics["strictEvaluations" if tolerance==strict else "inexactEvaluations"] += 1
            try:
                mapped,nclip = self._map(fields,localRate,reference,force,tolerance)
            except (RuntimeError, FloatingPointError, np.linalg.LinAlgError):
                if pending is None:
                    raise
                # A numerical failure during an extrapolated map is a rejected
                # trial. Do not accept its partial results or consume its history.
                fields, error = pending
                pending = None
                self.accelerator.clear()
                self.diagnostics["andersonRejected"] += 1
                strictNext = True
                if solver.progress is not None:
                    solver.progress.emit("Picard","Anderson rejected",1.,it,"nonlinear")
                continue
            x = self.layout.pack(fields)
            y = self.layout.pack(mapped)
            scales = self.layout.scales(x,y)
            updates = self.layout.updates(x,y,scales)
            error = max(updates.values())
            stage = "pseudo-continuation" if pseudo else "Picard"
            if solver.progress is not None:
                for name,value in updates.items():
                    solver.progress.emit(stage,f"relative {name} update",value,it,"nonlinear")
                solver.progress.emit(stage,"relative field update",error,it,"nonlinear")
                solver.progress.emit(stage,"linear tolerance",tolerance,it,"nonlinear")
            # A pending trial is evaluated at strict tolerance. Roll back to
            # the ordinary relaxed iterate if the actual map worsens.
            if pending is not None:
                fallback, baselineError = pending
                pending = None
                if not np.isfinite(error) or not self._valid(mapped) or error > s.anderson.safeguardGrowth*baselineError:
                    self.diagnostics["andersonRejected"] += 1
                    self.accelerator.clear()
                    fields = fallback
                    strictNext = True
                    if solver.progress is not None:
                        solver.progress.emit(stage,"Anderson rejected",1.,it,"nonlinear")
                    continue
                self.diagnostics["andersonAccepted"] += 1
            if not np.isfinite(error) or not self._valid(mapped):
                raise RuntimeError("Nonfinite or nonphysical fixed-point map")
            clipped = max(clipped,nclip)
            self.diagnostics["fieldUpdates"] = updates
            self.diagnostics["lastLinearTolerance"] = tolerance
            if s.adaptiveRelaxation:
                if error>1.25*previousError:
                    relaxation=max(.12,.65*relaxation)
                elif error<.9*previousError:
                    relaxation=min(s.relaxation,1.05*relaxation)
            plain = self._enforce(self.layout.unpack(x+relaxation*(y-x)))
            if not pseudo and error<=s.tolerance and tolerance==strict:
                fields=plain
                converged=True
                break
            strictNext = not pseudo and error<=s.inexactLinear.strictWithin*s.tolerance
            # Use only strict-map history for Anderson. Clear the history
            # after inexact evaluations (the sampled map has changed).
            # With Anderson enabled, loose startup evaluations are followed
            # by strict-map history so trial comparisons remain meaningful.
            if tolerance!=strict:
                self.accelerator.clear()
            if fullOrder and not pseudo and not strictNext and it<s.maxIterations:
                # Only strict maps are admitted to the Anderson history.
                if tolerance==strict:
                    trial = self.accelerator.propose(x,y,scales,relaxation,it)
                    if trial is not None:
                        candidate=self._enforce(self.layout.unpack(trial))
                        if self._valid(candidate):
                            pending=(plain,error)
                            fields=candidate
                            self.diagnostics["andersonProposals"] += 1
                            previousError=error
                            continue
                        self.accelerator.clear()
            fields=plain
            previousError=error
        self.fields=fields
        self.diagnostics.update(converged=converged,relativeUpdate=float(error) if np.isfinite(error) else None)
        return fields,it,converged,error,clipped
