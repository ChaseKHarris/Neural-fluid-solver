"""Prescribed mechanical loading of a dry, linear rectangular laboratory beam.

No thermal, fluid, contact or geometry feedback. SI units. Forces are samples
at the beam nodes, with piecewise linear interpolation between samples.
"""
from dataclasses import dataclass
from enum import Enum
import numpy as np
from scipy.linalg import expm
from numericalResearch.structures.beam import BeamModel, _readonly


class Integrator(str, Enum):
    """Time integration choices for the same mass-normalized modal equations."""
    EXACT_LINEAR = 'exact_linear'
    NEWMARK = 'newmark_average_acceleration'


@dataclass(frozen=True)
class HistoryResult:
    """Nodal displacement [m], velocity [m/s], acceleration [m/s²].

    Nodal histories have shape (time, node), modal histories (time, mode).
    Acceleration is evaluated from equilibrium at the supplied load samples.
    Energy and work diagnostics refer to the retained modal system only.
    """
    timeS: np.ndarray
    xM: np.ndarray
    displacement: np.ndarray
    velocity: np.ndarray
    acceleration: np.ndarray
    modalDisplacement: np.ndarray
    modalVelocity: np.ndarray
    modalFrequencyHz: np.ndarray
    energyJ: np.ndarray
    inputWorkJ: np.ndarray
    dissipatedEnergyJ: np.ndarray
    balanceResidualJ: np.ndarray
    method: Integrator


class MechanicalHistorySolver:
    """Linear modal response of an existing BeamModel to nodal mechanical forces.

    beam: V0.23 laboratory beam model; modes: number retained (None = all).
    Damping is inherited from BeamConfig. Initial state is rest. No fluid or
    temperature inputs. Nonuniform output time increments are supported.
    """
    def __init__(self, beam: BeamModel, modes: int | None = None):
        if not isinstance(beam, BeamModel):
            raise TypeError('beam must be a BeamModel')
        self.beam = beam
        self.modal = beam.modes(modes)

    @staticmethod
    def _linearTransitions(omega, damping, dt):
        """Exact state transition for linearly interpolated modal forcing.

        Augmented state [q, qdot, f, fdot]; last two components enforce
        a constant force slope over each time interval. Scale q by omega
        for improved conditioning of the exponential.
        """
        transition = np.empty((len(omega), 2, 4))
        for i, w in enumerate(omega):
            a = np.array([[0., w, 0., 0.], [-w, -2*damping*w, 1., 0.],
                          [0., 0., 0., 1.], [0., 0., 0., 0.]])
            transition[i] = expm(dt*a)[:2]
        return transition

    def solve(self, timeS, nodalForcesN, *, method=Integrator.EXACT_LINEAR):
        """Solve from rest at first time sample (must be zero).

        timeS: strictly increasing finite time vector [s].
        nodalForcesN: finite array (time, node) of transverse forces [N].
        method: Integrator enum. Exact mode solves the interpolated force
        history, not the unknown continuous force between samples.
        """
        t = np.asarray(timeS, dtype=float)
        forces = np.asarray(nodalForcesN, dtype=float)
        if t.ndim != 1 or len(t)<2 or not np.isfinite(t).all() or t[0]!=0 or np.any(np.diff(t)<=0):
            raise ValueError('time must start at zero and increase strictly')
        if forces.shape != (len(t),len(self.beam.x)) or not np.isfinite(forces).all():
            raise ValueError('forces must be finite with shape (time, node)')
        if not isinstance(method, Integrator):
            raise ValueError('method must be an Integrator')
        shapes = self.modal.shapes[::2]
        f = forces @ shapes
        w = 2*np.pi*self.modal.frequencyHz
        z = self.beam.config.dampingRatio
        c = 2*z*w
        k = w*w
        q = np.zeros_like(f); v = np.zeros_like(f); a = np.zeros_like(f)
        a[0] = f[0]
        cache = {}
        for j, dt in enumerate(np.diff(t)):
            if method == Integrator.EXACT_LINEAR:
                # Identical floating-point step sizes share a transition.
                # Bound the cache for arbitrary nonuniform time histories.
                key = float(dt)
                if key not in cache:
                    if len(cache)>=128: cache.clear()
                    cache[key] = self._linearTransitions(w,z,dt)
                state = np.stack((w*q[j],v[j],f[j],(f[j+1]-f[j])/dt),axis=1)
                next_state = np.einsum('mij,mj->mi',cache[key],state)
                q[j+1] = next_state[:,0]/w
                v[j+1] = next_state[:,1]
                a[j+1] = f[j+1]-c*v[j+1]-k*q[j+1]
            else:
                # Newmark beta=1/4, gamma=1/2 (average acceleration).
                qp = q[j] + dt*v[j] + 0.25*dt**2*a[j]
                vp = v[j] + 0.5*dt*a[j]
                a[j+1] = (f[j+1]-c*vp-k*qp)/(1+0.5*dt*c+0.25*dt**2*k)
                q[j+1] = qp+0.25*dt**2*a[j+1]
                v[j+1] = vp+0.5*dt*a[j+1]
        if not all(np.isfinite(x).all() for x in (q,v,a)):
            raise RuntimeError('nonfinite modal response')
        energy = 0.5*np.sum(v*v+k*q*q,axis=1)
        # Common trapezoidal power quadrature. The residual includes quadrature
        # error and is not the exact discrete energy identity of Newmark.
        power = np.sum(f*v,axis=1); diss = np.sum(c*v*v,axis=1)
        def integral(y):
            return np.r_[0.,np.cumsum(0.5*np.diff(t)*(y[:-1]+y[1:]))]
        work = integral(power); loss = integral(diss)
        residual = energy-energy[0]-work+loss
        return HistoryResult(*map(_readonly,(t,self.beam.x,q@shapes.T,v@shapes.T,
                     a@shapes.T,q,v,self.modal.frequencyHz,energy,work,loss,residual)),method)
