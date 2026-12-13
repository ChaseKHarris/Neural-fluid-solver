"""Linear vibration of a solid rectangular laboratory beam; SI units throughout."""
from dataclasses import dataclass
from enum import Enum
import numpy as np
from scipy.linalg import eigh, solve


class Support(str, Enum):
    """Ideal end constraints: free, pinned (translation), clamped (both DOFs)."""
    FREE = 'free'
    PINNED = 'pinned'
    CLAMPED = 'clamped'


@dataclass(frozen=True, kw_only=True)
class BeamConfig:
    """Uniform solid rectangular specimen.

    length, width, depth: m; depth is along the bending displacement direction.
    youngs_modulus: Pa; density: kg/m³; elements: uniform Hermite elements.
    left, right: ideal stationary support types. No rigid-body modes allowed.
    damping_ratio: common modal viscous damping ratio, dimensionless [0, 1).
    """
    length: float
    width: float
    depth: float
    youngs_modulus: float
    density: float
    elements: int = 24
    left: Support = Support.CLAMPED
    right: Support = Support.FREE
    damping_ratio: float = 0.02

    def __post_init__(self):
        for name in ('length','width','depth','youngs_modulus','density'):
            value = getattr(self, name)
            if not np.isfinite(value) or value <= 0:
                raise ValueError(f'{name} must be finite and positive')
        if isinstance(self.elements, bool) or not isinstance(self.elements, (int, np.integer)) or self.elements < 2:
            raise ValueError('elements must be an integer >= 2')
        if not isinstance(self.left, Support) or not isinstance(self.right, Support):
            raise ValueError('end conditions must be Support values')
        if Support.CLAMPED not in (self.left,self.right) and (self.left,self.right) != (Support.PINNED,Support.PINNED):
            raise ValueError('unsupported rigid-body motion')
        if not np.isfinite(self.damping_ratio) or not 0 <= self.damping_ratio < 1:
            raise ValueError('damping_ratio must be in [0, 1)')

    @property
    def area(self):
        """Cross-sectional area [m²]."""
        return self.width*self.depth

    @property
    def inertia(self):
        """Second moment of area [m⁴]."""
        return self.width*self.depth**3/12


def _readonly(value):
    result = np.array(value, copy=True)
    result.setflags(write=False)
    return result


@dataclass(frozen=True)
class StaticResult:
    """Nodal positions [m], displacement [m], rotation [rad], and reactions.

    Reactions use interleaved force [N], moment [N m] at each node.
    Free DOF entries are numerical equilibrium residuals.
    """
    x: np.ndarray
    displacement: np.ndarray
    rotation: np.ndarray
    reactions: np.ndarray


@dataclass(frozen=True)
class ModalResult:
    """Frequency [Hz] and mass-normalized modes, columns correspond to modes.

    DOF rows interleave displacement and rotation. Constrained rows are zero.
    """
    frequency_hz: np.ndarray
    shapes: np.ndarray


@dataclass(frozen=True)
class StepResult:
    """Mechanical step response, from rest; arrays ordered (time, node).

    time_s [s], displacement [m], velocity [m/s].
    """
    time_s: np.ndarray
    displacement: np.ndarray
    velocity: np.ndarray
    modes_used: int


class BeamModel:
    """Small-deflection Euler–Bernoulli beam, linear elastic and undamped stiffness.

    No thermal loading, fluids, contact, axial effects or nonlinear deformation.
    Static nodal point forces and modal response to a constant mechanical step.
    """
    def __init__(self, config: BeamConfig):
        self.config = config
        self.x = _readonly(np.linspace(0, config.length, config.elements+1))
        size = 2*len(self.x)
        K = np.zeros((size,size)); M = np.zeros_like(K)
        l = config.length/config.elements
        ke = config.youngs_modulus*config.inertia/l**3*np.array([
            [12,6*l,-12,6*l],[6*l,4*l*l,-6*l,2*l*l],
            [-12,-6*l,12,-6*l],[6*l,2*l*l,-6*l,4*l*l]])
        me = config.density*config.area*l/420*np.array([
            [156,22*l,54,-13*l],[22*l,4*l*l,13*l,-3*l*l],
            [54,13*l,156,-22*l],[-13*l,-3*l*l,-22*l,4*l*l]])
        for e in range(config.elements):
            sl = slice(2*e,2*e+4)
            K[sl,sl] += ke; M[sl,sl] += me
        constrained = []
        for end, offset in ((config.left,0),(config.right,size-2)):
            if end != Support.FREE: constrained.append(offset)
            if end == Support.CLAMPED: constrained.append(offset+1)
        self._free = np.setdiff1d(np.arange(size), constrained)
        self._K = K; self._M = M
        ix = np.ix_(self._free,self._free)
        self._Kr = K[ix]; self._Mr = M[ix]

    def _load(self, forces):
        f = np.asarray(forces,dtype=float)
        if f.shape != self.x.shape or not np.isfinite(f).all():
            raise ValueError('forces must have one finite value [N] per node')
        full = np.zeros(2*len(self.x)); full[::2] = f
        return full

    def point_load(self, *, node: int, force: float):
        """Create a nodal transverse force vector [N], positive in bending direction."""
        if isinstance(node,bool) or not isinstance(node,(int,np.integer)) or not 0 <= node < len(self.x):
            raise ValueError('node out of range')
        if not np.isfinite(force): raise ValueError('force must be finite')
        f = np.zeros_like(self.x); f[node] = force
        return f

    def static(self, forces):
        """Solve equilibrium for the specified nodal force array [N]."""
        full = self._load(forces); q = np.zeros_like(full)
        q[self._free] = solve(self._Kr,full[self._free],assume_a='pos')
        return StaticResult(self.x,_readonly(q[::2]),_readonly(q[1::2]),_readonly(self._K@q-full))

    def modes(self, count: int = 6):
        """Return lowest count mass-normalized modes; count=None retains all."""
        n = len(self._free)
        if count is None: count = n
        if isinstance(count,bool) or not isinstance(count,(int,np.integer)) or not 1 <= count <= n:
            raise ValueError('invalid mode count')
        lam, phi = eigh(self._Kr,self._Mr,subset_by_index=(0,count-1))
        if np.any(lam <= 0): raise RuntimeError('nonpositive eigenvalue')
        shapes = np.zeros((2*len(self.x),count)); shapes[self._free,:] = phi
        return ModalResult(_readonly(np.sqrt(lam)/(2*np.pi)),_readonly(shapes))

    def step(self, forces, time_s, *, modes: int | None = None):
        """Exact underdamped modal response to a mechanical step applied at t=0.

        Initially zero displacement/velocity. time_s: increasing nonnegative
        time samples [s]. No integration time-step approximation; output sampling
        and modal truncation still require convergence checks.
        """
        full = self._load(forces)
        t = np.asarray(time_s,dtype=float)
        if t.ndim != 1 or len(t)<2 or not np.isfinite(t).all() or t[0]<0 or np.any(np.diff(t)<=0):
            raise ValueError('time_s must be finite, increasing and nonnegative')
        modal = self.modes(modes); w = 2*np.pi*modal.frequency_hz
        z = self.config.damping_ratio; wd = w*np.sqrt(1-z*z)
        phase = t[:,None]*wd; decay = np.exp(-t[:,None]*z*w)
        qstatic = (modal.shapes.T@full)/w**2
        q = qstatic*(1-decay*(np.cos(phase)+z*w/wd*np.sin(phase)))
        dq = qstatic*decay*(w*w/wd)*np.sin(phase)
        return StepResult(_readonly(t),_readonly(q@modal.shapes[::2].T),_readonly(dq@modal.shapes[::2].T),len(w))
