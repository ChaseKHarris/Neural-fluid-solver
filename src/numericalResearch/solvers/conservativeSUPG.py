"""Experimental conservative weak advection for the steady excess-temperature equation.

The physical flux is integrated on the actual boundary using the same face
quadrature as the hydraulic solver. Unlike strong-form u.grad(T), summing
the Galerkin rows cancels all interior advection even when discrete velocity
is not pointwise solenoidal. Streamline stabilization has zero row sum as
well. Neither conservation nor a small linear residual alone establishes
physical accuracy: independently evaluate end conduction, positivity, and
wall gradients on each refined mesh.
"""
import numpy as np
from scipy.sparse import coo_matrix
from .flowElements import constrainedSolve


def assembleConservativeSUPG(solver, u, diffusivity, *, directional=False):
    f = solver.fe
    velocity = f.at(u)
    adv = np.einsum("eqad,eqd->eqa", f.G, velocity)
    div = np.trace(f.grad(u), axis1=-2, axis2=-1)
    # Conservative transport div(u*T) tested by the streamline perturbation.
    # As in the existing SUPG implementation, the stabilization uses the
    # first-order advective residual (not an element strong diffusion residual).
    strong = adv + div[..., None] * f.shape
    if directional:
        # Metric-aware length: the long axial and short wall-normal
        # scales must not be replaced by a volume-equivalent isotropic h.
        # For 1D P1, denominators reduce to 2|u|/h and 4 alpha/h^2.
        conv = np.sum(np.abs(adv), axis=-1)
        diff = diffusivity * np.sum(np.linalg.norm(f.G, axis=-1), axis=-1)**2
        tau = solver.settings.stabilization / np.maximum(np.hypot(conv, diff), 1e-30)
    else:
        tau = f.tau(velocity, diffusivity, 0., solver.settings.stabilization)
    A = -f.bilinear(adv, f.shape) + f.diffusion(diffusivity)
    A += f.bilinear(tau[..., None] * adv, strong)
    rows, cols, data = [], [], []
    flux = np.zeros(f.n)
    for bc, _, rules in solver.bc.patches:
        if bc.wall:
            continue
        for ids, N, _, area in rules:
            vn = float((N @ u[ids]) @ area)
            rows.extend(np.repeat(ids, len(ids)))
            cols.extend(np.tile(ids, len(ids)))
            data.extend((vn * np.outer(N, N)).ravel())
            np.add.at(flux, ids, vn * N)
    A = (A + coo_matrix((data, (rows, cols)), shape=(f.n, f.n))).tocsr()
    defect = np.asarray(A.sum(axis=0)).ravel() - flux
    scale = max(np.linalg.norm(flux), 1e-30)
    return A, flux, float(np.linalg.norm(defect) / scale)


def conservativeSUPGTemperature(solver, u, diffusivity, source, fixed, values, *, directional=False):
    if not np.allclose(values, values[0]):
        raise ValueError("Conservative SUPG excess temperature requires a uniform inlet")
    A, flux, columnError = assembleConservativeSUPG(solver, u, diffusivity, directional=directional)
    if columnError > 1e-8:
        raise RuntimeError("Conservative SUPG boundary flux identity failed")
    x = constrainedSolve(A, source, fixed, np.zeros_like(values), solver.settings.linearTolerance)
    residual = A @ x - source
    free = np.ones(len(x), bool)
    free[fixed] = False
    solver.thermalDiagnostics = dict(
        scalarResidualRelative=float(np.linalg.norm(residual[free]) / max(np.linalg.norm(source), 1e-30)),
        conservativeColumnError=columnError,
        # These are diagnostics, not the independently integrated physical
        # Fourier heat flow required by the benchmark gate.
        advectiveExcessTransport=float(flux @ x),
        inletDirichletReaction=float(residual[fixed].sum()))
    return x + values[0]
