"""Flow-specific fixed-point orchestration.

Owns only nonlinear iteration policy; the IncompressibleSolver supplies
the existing momentum and closure maps. Old-time fields are never replaced
by the predictor. Temperature is solved separately at strict tolerance.
"""
import os
import numpy as np
from .nonlinear import FieldLayout, AndersonAccelerator
from .turbulenceIteration import TurbulenceIteration


def _guardPseudoStep(baseline, proposed, massPassed, dt, growth):
    if not massPassed or not np.isfinite(proposed) or not proposed<baseline:
        return False,.4*dt
    return True,dt*(growth if proposed<.995*baseline else 1.)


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
                                strictEvaluations=0, inexactEvaluations=0, fieldUpdates={},
                                predictorLimitedNodes={}, momentumEvaluations=0,
                                turbulenceEvaluations=0, turbulenceSeconds=0.,
                                turbulenceSubproblems=0, turbulenceConvergedSubproblems=0,
                                turbulenceAndersonProposals=0, turbulenceAndersonAccepted=0,
                                turbulenceAndersonRejected=0, turbulenceLimitedNodes=0,
                                nestedEnabled=False, coupledVerification=False,
                                conservationRejections=0, conservationVerified=False)
        self.fullOrder=solver.linearReducer is None or getattr(solver.linearReducer,'supportsInexact',False)
        self.nested=self.fullOrder and 'k' in self.active and self.settings.turbulenceIteration.enabled
        self.diagnostics['nestedEnabled']=self.nested
        self.inner=TurbulenceIteration(solver,self.fixed,self.diagnostics) if 'k' in self.active else None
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
            mixed=solver.settings.quadraticMixedPressure and hasattr(f,"pressureProlongation")
            pressure=self.fields["pressure"]/solver.liquid.density
            if mixed:
                P=f.pressureProlongation()
                pressure=pressure[f.pressureCornerIds]
            uv = solver.linearReducer.projectInitial(
                "momentum",np.r_[self.fields["velocity"].T.ravel(),
                                  pressure],
                fixed,prescribed)
            self.fields["velocity"] = uv[:f.dim*f.n].reshape(f.dim,f.n).T
            self.fields["pressure"] = (P@uv[f.dim*f.n:] if mixed else uv[f.dim*f.n:])*solver.liquid.density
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
            ids, values = self.fixed[name]
            if s.positivityPreserving and name in ('k','omega'):
                floor=self.solver.model.kFloor if name=='k' else self.solver.model.omegaFloor
                candidate,limited=s.positivePrediction(a,b,ratio,floor)
                limited[ids]=False
                self.diagnostics['predictorLimitedNodes'][name]=int(limited.sum())
            else:
                candidate = s.predict(a,b,ratio)
            candidate[ids] = values
            # Reject a nonphysical field prediction instead of clipping it.
            if np.isfinite(candidate).all() and (name!="k" or np.all(candidate>=0)) and (name!="omega" or np.all(candidate>0)):
                self.fields[name] = candidate
                self.diagnostics["predictorFields"].append(name)

    def _map(self, fields, localRate, reference, force, linearTolerance, iteration, nested):
        """Return nested candidate and original one-pass coupled map.

        The latter is always evaluated at the input iterate. It is the
        convergence gate even when additional turbulence sweeps are used.
        """
        solver = self.solver
        u,p = fields["velocity"],fields["pressure"]
        k = fields.get("k",self.old.k)
        omega = fields.get("omega",self.old.omega)
        solver._activeLinearTolerance = linearTolerance
        try:
            c = solver._closure(u,k,omega)
            self.diagnostics["momentumEvaluations"]+=1
            un,pn = solver._momentum(u,c["nut"],localRate,reference.velocity,self.time,force)
            raw = dict(velocity=un,pressure=pn)
            clipped = 0
            if "k" in fields:
                # Nested SST always uses the original strict linear tolerance;
                # only momentum can use the adaptive forcing schedule.
                if nested:
                    solver._activeLinearTolerance=self.settings.linearTolerance
                initial=dict(k=k,omega=omega)
                first,clipped=self.inner.evaluate(un,initial,reference,localRate,self.time,iteration)
                raw.update(first)
            raw=self._enforce(raw)
            mapped=raw
            if nested:
                x,y=self.layout.pack(fields),self.layout.pack(raw)
                rawError=max(self.layout.updates(x,y,self.layout.scales(x,y)).values())
                # No redundant inner solves once the original map satisfies
                # the coupled criterion; if momentum was inexact, verify on
                # the next strict evaluation.
                if rawError>self.settings.tolerance:
                    transport,nclip=self.inner.solve(un,initial,reference,localRate,self.time,
                                                     iteration,first,clipped)
                    clipped=max(clipped,nclip)
                    mapped=self._enforce(dict(velocity=un,pressure=pn,**transport))
            return mapped,raw,clipped
        finally:
            solver._activeLinearTolerance = self.settings.linearTolerance

    def solve(self, force, rate, *, checkpoint=None, pseudoCheckpoint=None):
        from .incompressible import FlowState
        from .turbulence import Laminar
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
        fullOrder = self.fullOrder
        previousMomentumError=np.inf
        if (self.dt is None and isinstance(solver.model,Laminar) and s.quadraticMixedPressure
                and rate==0. and os.environ.get("B4_CONVECTION_CONTINUATION")=="1"):
            # Initialization only: all ordinary controls and checkpoint hooks
            # below see the original, unmodified convection scale of one.
            for lam in (0.,.5,.75,.9):
                u=fields["velocity"]
                un,pn=solver._momentum(u,np.zeros(solver.fe.W.shape),0.,u,self.time,force,convectionScale=lam)
                mass=solver.massFlux.measure(un,s.conservation)
                if not (np.isfinite(un).all() and np.isfinite(pn).all() and mass["passed"]):
                    raise RuntimeError("Convection continuation stage failed conservation or finiteness")
                fields=self._enforce(dict(velocity=un,pressure=pn))
                if solver.progress is not None:
                    solver.progress.emit("convection initializer","convection scale",lam,0,"nonlinear")
        guardedPseudo=(self.dt is None and s.pseudoIterations>0
                       and isinstance(solver.model,Laminar)
                       and os.environ.get("B4_GUARDED_PSEUDO")=="1")
        pseudoDt=s.pseudoTimeStep
        pseudoState=None
        def originalResidual(state, scale=None):
            f=solver.fe
            u=state["velocity"]
            p=state["pressure"]/solver.liquid.density
            if s.quadraticMixedPressure and hasattr(f,"pressureProlongation"):
                p=p[f.pressureCornerIds]
            uv=np.r_[u.T.ravel(),p]
            A,b,ids,values=solver._momentum(u,np.zeros(f.W.shape),0.,u,self.time,force,assembleOnly=True)
            uv[ids]=values
            free=np.ones(len(uv),dtype=bool)
            free[ids]=False
            if scale is None:
                scale=1./np.maximum(np.asarray(abs(A).max(axis=1).toarray()).ravel()[free],1e-30)
            return float(np.linalg.norm(scale*(A@uv-b)[free])),scale
        for it in range(1,s.maxIterations+1):
            pseudo = self.dt is None and it<=s.pseudoIterations
            if pseudo or (self.dt is None and it==s.pseudoIterations+1):
                self.accelerator.clear()
            localRate = 1/(pseudoDt if guardedPseudo else s.pseudoTimeStep*s.pseudoGrowth**(it-1)) if pseudo else rate
            if pseudo and guardedPseudo and pseudoState is None:
                pseudoState=originalResidual(fields)
            reference = (FlowState(fields["velocity"].copy(),fields["pressure"].copy(),
                                   self.old.temperature,fields.get("k",self.old.k).copy(),
                                   fields.get("omega",self.old.omega).copy(),self.time,solver.meshId)
                         if pseudo else self.old)
            strict = s.linearTolerance
            tolerance = strict
            nested=self.nested and not pseudo
            if (fullOrder and getattr(solver.linearReducer,"supportsInexact",False)
                    and not pseudo and not strictNext and pending is None and it<s.maxIterations
                    and (nested or not s.anderson.enabled or it < s.anderson.startIteration)):
                forcingError=previousMomentumError if nested else previousError
                tolerance = s.inexactLinear.tolerance(forcingError,s.tolerance,strict)
            self.diagnostics["evaluations"] += 1
            self.diagnostics["strictEvaluations" if tolerance==strict else "inexactEvaluations"] += 1
            try:
                mapped,raw,nclip = self._map(fields,localRate,reference,force,tolerance,it,nested)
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
            rawVector=self.layout.pack(raw)
            updates = self.layout.updates(x,rawVector,self.layout.scales(x,rawVector))
            previousMomentumError=max(updates['velocity'],updates['pressure'])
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
            if not np.isfinite(error) or not self._valid(mapped) or not self._valid(raw):
                raise RuntimeError("Nonfinite or nonphysical fixed-point map")
            clipped = max(clipped,nclip)
            if s.conservation.massImbalanceTolerance is not None and not pseudo:
                self.diagnostics["lastRawMapMass"]=solver.massFlux.measure(raw["velocity"],s.conservation)
            self.diagnostics["fieldUpdates"] = updates
            self.diagnostics["lastLinearTolerance"] = tolerance
            if checkpoint is not None and not pseudo and tolerance==strict:
                checkpoint(fields,it,error)
            if s.adaptiveRelaxation:
                if error>1.25*previousError:
                    relaxation=max(.12,.65*relaxation)
                elif error<.9*previousError:
                    relaxation=min(s.relaxation,1.05*relaxation)
            plain = self._enforce(self.layout.unpack(x+relaxation*(y-x)))
            if pseudo and guardedPseudo:
                baseline,scale=pseudoState
                proposed,_=originalResidual(plain,scale)
                mass=solver.massFlux.measure(plain["velocity"],s.conservation)
                accepted,pseudoDt=_guardPseudoStep(baseline,proposed,mass['passed'],pseudoDt,s.pseudoGrowth)
                if solver.progress is not None:
                    solver.progress.emit(stage,"original residual ratio",proposed/max(baseline,1e-300),it,"nonlinear")
                    solver.progress.emit(stage,"pseudo residual step accepted",float(accepted),it,"nonlinear")
                if not accepted:
                    continue
                pseudoState=proposed,scale
            if pseudo and pseudoCheckpoint is not None:
                pseudoCheckpoint(plain,it,error,localRate)
            if nested:
                plain.update(k=mapped['k'].copy(),omega=mapped['omega'].copy())
            if not pseudo and error<=s.tolerance and tolerance==strict:
                if s.conservation.massImbalanceTolerance is not None:
                    # Accept only the evaluated input, never an unchecked
                    # relaxed update. If it is not conservative, move to the
                    # strict raw map and verify it in another coupled evaluation.
                    candidate=solver.massFlux.measure(fields["velocity"],s.conservation)
                    strictMap=solver.massFlux.measure(raw["velocity"],s.conservation)
                    self.diagnostics.update(candidateMass=candidate,strictMapMass=strictMap)
                    if solver.progress is not None:
                        for name,measurement in (("candidate",candidate),("strict map",strictMap)):
                            value=measurement["massImbalanceFraction"]
                            if value is not None:
                                solver.progress.emit(stage,name+" mass imbalance fraction",value,it,"conservation")
                    if not (candidate["passed"] and strictMap["passed"]):
                        self.diagnostics["conservationRejections"]+=1
                        self.accelerator.clear()
                        fields=raw
                        strictNext=True
                        previousError=error
                        continue
                    self.diagnostics["conservationVerified"]=True
                else:
                    fields=fields if nested else plain
                self.diagnostics['coupledVerification']=nested or s.conservation.massImbalanceTolerance is not None
                converged=True
                break
            strictNext = not pseudo and error<=s.inexactLinear.strictWithin*s.tolerance
            # Use only strict-map history for Anderson. Clear the history
            # after inexact evaluations (the sampled map has changed).
            # With Anderson enabled, loose startup evaluations are followed
            # by strict-map history so trial comparisons remain meaningful.
            if tolerance!=strict:
                self.accelerator.clear()
            if fullOrder and not nested and not pseudo and not strictNext and it<s.maxIterations:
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
        if s.conservation.massImbalanceTolerance is not None:
            self.diagnostics["returnedMass"]=solver.massFlux.measure(fields["velocity"],s.conservation)
        self.diagnostics.update(converged=converged,relativeUpdate=float(error) if np.isfinite(error) else None)
        return fields,it,converged,error,clipped

