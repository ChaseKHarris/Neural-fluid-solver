"""Steady scalar energy on the existing three-dimensional FE operator."""
import numpy as np
from scipy.sparse.linalg import spsolve

def steadyEnergy(solver, velocity, *, scheme='galerkin', linearReducer=None):
    """Solve temperature excess with physical diffusion, optional existing SUPG.

    Requires a uniform prescribed inlet temperature. Velocity is a supplied
    full nodal field (either verified steady flow or a labelled diagnostic).
    Returns absolute temperature and true free-row residual.
    """
    if scheme not in ('galerkin','supg','conservative-galerkin','conservative-supg','conservative-supg-rz'):raise ValueError('Unknown steady scalar scheme')
    f=solver.fe;i,v=solver.bc.fixed('temperature',0.)
    if not len(i) or not np.allclose(v,v[0]):raise ValueError('Uniform prescribed temperature required')
    _,q=solver.bc.loads(0,solver.liquid.density,solver.liquid.specificHeat)
    adv=np.einsum('eqad,eqd->eqa',f.G,f.at(velocity));test=f.shape
    diff=np.full(f.W.shape,solver.liquid.alpha)
    if scheme=='supg':
        test=test+f.tau(f.at(velocity),diff,0.,solver.settings.stabilization)[...,None]*adv
    conservative=scheme=='conservative-galerkin' or scheme.startswith('conservative-supg')
    if conservative:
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
        if scheme.startswith('conservative-supg'):
            # Consistent strong residual for divergence-form transport.
            # Sum of streamline tests is zero, preserving global balance.
            div=np.trace(f.grad(velocity),axis1=-2,axis2=-1)
            op=adv+div[...,None]*f.shape
            if hasattr(f,'ensureLaplacian'):
                op=op-diff[...,None]*f.ensureLaplacian()
            elif hasattr(f,'ensureHessian'):
                op=op-diff[...,None]*np.trace(f.ensureHessian(),axis1=-2,axis2=-1)
            if scheme=='conservative-supg-rz':
                # Match meridional cell lengths and velocity projections of
                # the independent 2D diagnostic without changing the 3D PDE.
                xyz=f.at(solver.fe.mesh.points)
                uv=f.at(velocity)
                r=np.linalg.norm(xyz[...,:2],axis=-1)
                ur=np.sum(xyz[...,:2]*uv[...,:2],axis=-1)/r
                dr=np.empty(f.W.shape[0]); dz=np.empty_like(dr)
                # Use only valid cell node IDs, accounting for padded mixed cells.
                for lo in range(0,len(dr),2048):
                    hi=min(lo+2048,len(dr))
                    nodes=solver.fe.mesh.cells[lo:hi]
                    x=solver.fe.mesh.points[nodes]
                    valid=np.arange(nodes.shape[1])[None,:] < 3*solver.fe.mesh.widths[lo:hi,None]
                    rad=np.linalg.norm(x[...,:2],axis=-1)
                    dr[lo:hi]=.5*(np.max(np.where(valid,rad,-np.inf),axis=1)-np.min(np.where(valid,rad,np.inf),axis=1))
                    dz[lo:hi]=.5*(np.max(np.where(valid,x[...,2],-np.inf),axis=1)-np.min(np.where(valid,x[...,2],np.inf),axis=1))
                if np.any(dr<=0) or np.any(dz<=0):
                    raise ValueError('Invalid meridional element dimensions')
                dr,dz=dr[:,None],dz[:,None]
                tau=.5/np.sqrt((ur/dr)**2+(uv[...,2]/dz)**2+9*diff**2*(dr**-4+dz**-4))
            else:
                tau=getattr(f,'metricTau',f.tau)(f.at(velocity),diff,0.,solver.settings.stabilization)
            S=f.bilinear(tau[...,None]*adv,op)
            supgBalance=np.asarray(S.sum(axis=0)).ravel()
            A=A+S
            del S
    else:A=f.bilinear(test,adv)+f.diffusion(diff)
    free=np.ones(f.n,bool);free[i]=False;T=np.zeros(f.n)
    if linearReducer is None:T[free]=spsolve(A[free][:,free].tocsc(),q[free])
    else:T=linearReducer.solve(A,q,i,np.zeros(len(i)),solver.settings.linearTolerance,field="temperature")
    e=A@T-q
    if linearReducer is not None and getattr(linearReducer,"sector",False):
        R=linearReducer.scalar[free]
        relative=float(np.linalg.norm(R.T@e[free])/max(np.linalg.norm(R.T@q[free]),1e-30))
    else:relative=float(np.linalg.norm(e[free])/max(np.linalg.norm(q[free]),1e-30))
    if not np.isfinite(T).all() or not np.isfinite(relative) or relative>solver.settings.linearTolerance:
        raise RuntimeError(f'Steady energy residual failure: {relative:.3e}')
    units=solver.liquid.density*solver.liquid.specificHeat
    report=dict(relativeResidual=relative,inletReactionHeat_W=-float(e[i].sum())*units,
                freeRowResidualSum_W=float(e[free].sum())*units,
                sourceLoad_W=float(q.sum())*units)
    if conservative:
        report.update(discreteBoundaryAdvection_W=float((B@T).sum())*units,
                      conservativeTransport=True)
    if scheme.startswith('conservative-supg'):
        report.update(supgGlobalContribution_W=float(supgBalance@T)*units,
                      tauMin_s=float(tau.min()),tauMax_s=float(tau.max()))
    return T+v[0],report
