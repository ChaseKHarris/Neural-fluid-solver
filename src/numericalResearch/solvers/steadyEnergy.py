"""Steady scalar energy on the existing three-dimensional FE operator."""
import numpy as np
from scipy.sparse.linalg import spsolve

def steadyEnergy(solver, velocity, *, scheme='galerkin'):
    """Solve temperature excess with physical diffusion, optional existing SUPG.

    Requires a uniform prescribed inlet temperature. Velocity is a supplied
    full nodal field (either verified steady flow or a labelled diagnostic).
    Returns absolute temperature and true free-row residual.
    """
    if scheme not in ('galerkin','supg','conservative-galerkin'):raise ValueError('Unknown steady scalar scheme')
    f=solver.fe;i,v=solver.bc.fixed('temperature',0.)
    if not len(i) or not np.allclose(v,v[0]):raise ValueError('Uniform prescribed temperature required')
    _,q=solver.bc.loads(0,solver.liquid.density,solver.liquid.specificHeat)
    adv=np.einsum('eqad,eqd->eqa',f.G,f.at(velocity));test=f.shape
    diff=np.full(f.W.shape,solver.liquid.alpha)
    if scheme=='supg':
        test=test+f.tau(f.at(velocity),diff,0.,solver.settings.stabilization)[...,None]*adv
    if scheme=='conservative-galerkin':
        # Divergence-form transport with physical outward advective flux.
        # The velocity is only weakly divergence-free in equal-order FE.
        # Integration by parts preserves the global scalar balance.
        from scipy.sparse import coo_matrix
        rows=[];cols=[];data=[]
        for bc,_,rules in solver.bc.patches:
            if bc.wall:continue
            for ids,N,_,area in rules:
                flux=float((N@velocity[ids])@area)
                rows.extend(np.repeat(ids,len(ids)));cols.extend(np.tile(ids,len(ids)))
                data.extend((flux*np.outer(N,N)).ravel())
        B=coo_matrix((data,(rows,cols)),shape=(f.n,f.n)).tocsr()
        A=-f.bilinear(adv,f.shape)+B+f.diffusion(diff)
    else:A=f.bilinear(test,adv)+f.diffusion(diff)
    free=np.ones(f.n,bool);free[i]=False;T=np.zeros(f.n)
    T[free]=spsolve(A[free][:,free].tocsc(),q[free])
    e=A@T-q
    return T+v[0],dict(relativeResidual=float(np.linalg.norm(e[free])/max(np.linalg.norm(q[free]),1e-30)),inletReactionHeat_W=-float(e[i].sum())*solver.liquid.density*solver.liquid.specificHeat)
