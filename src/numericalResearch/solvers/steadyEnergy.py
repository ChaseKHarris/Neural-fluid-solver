"""Steady scalar energy on the existing three-dimensional FE operator."""
import numpy as np
from scipy.sparse.linalg import spsolve
from .sparseDirect import precisionMatvec

def meridionalTau(xyz, velocity, dr, dz, diffusivity, weights):
    """Evaluate axisymmetric length scales only at physical quadrature points."""
    active = weights > 0
    xr = xyz[active, :2]
    uv = velocity[active]
    radius = np.linalg.norm(xr, axis=-1)
    if np.any(radius<=0) or not np.isfinite(radius).all():
        raise ValueError("Invalid active radius for meridional SUPG")
    ur = np.sum(xr*uv[:, :2], axis=-1)/radius
    dR=np.broadcast_to(dr[:,None],weights.shape)[active]
    dZ=np.broadcast_to(dz[:,None],weights.shape)[active]
    alpha=np.broadcast_to(diffusivity,weights.shape)[active]
    denom=(ur/dR)**2+(uv[:,2]/dZ)**2+9*alpha**2*(dR**-4+dZ**-4)
    result=np.zeros_like(weights)
    result[active]=.5/np.sqrt(denom)
    if not np.all(np.isfinite(result[active]) & (result[active]>0)):
        raise ValueError("Invalid active meridional SUPG stabilization")
    return result


def steadyEnergy(solver, velocity, *, scheme='galerkin', linearReducer=None, tauScale=1.):
    """Solve temperature excess with physical diffusion, optional existing SUPG.

    Requires a uniform prescribed inlet temperature. Velocity is a supplied
    full nodal field (either verified steady flow or a labelled diagnostic).
    Returns absolute temperature and true free-row residual.
    """
    if not np.isfinite(tauScale) or tauScale <= 0:raise ValueError('Invalid streamline scale')
    if scheme not in ('galerkin','supg','conservative-galerkin','conservative-supg','conservative-supg-rz','conservative-supg-localdiffusion'):raise ValueError('Unknown steady scalar scheme')
    f=solver.fe;i,v=solver.bc.fixed('temperature',0.)
    if not len(i) or not np.allclose(v,v[0]):raise ValueError('Uniform prescribed temperature required')
    _,q=solver.bc.loads(0,solver.liquid.density,solver.liquid.specificHeat)
    bounded=getattr(linearReducer,'directFilePack',False)
    if bounded:print('THERMAL_PHASE: original conservative assembly started',flush=True)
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
            if bounded and hasattr(f,'ensureLaplacian'):
                print('THERMAL_PHASE: bounded strong residual inputs',flush=True)
                op=np.empty_like(adv)
                hadLaplacian=hasattr(f,'Laplacian')
                lap=f.ensureLaplacian()
                for first in range(0,len(adv),512):
                    part=slice(first,first+512)
                    op[part]=(adv[part]+div[part,...,None]*f.shape[part])-diff[part,...,None]*lap[part]
                del lap
                if not hadLaplacian:del f.Laplacian
                del div
            else:op=adv+div[...,None]*f.shape
            if not bounded and hasattr(f,'ensureLaplacian'):
                op=op-diff[...,None]*f.ensureLaplacian()
            elif hasattr(f,'ensureHessian') and not (bounded and hasattr(f,'ensureLaplacian')):
                op=op-diff[...,None]*np.trace(f.ensureHessian(),axis1=-2,axis2=-1)
            if scheme=='conservative-supg-rz':
                # Match meridional cell lengths and velocity projections of
                # the independent 2D diagnostic without changing the 3D PDE.
                xyz=f.at(solver.fe.mesh.points)
                uv=f.at(velocity)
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
                tau=meridionalTau(xyz,uv,dr,dz,diff,f.W)
            else:
                tau=getattr(f,'metricTau',f.tau)(f.at(velocity),diff,0.,solver.settings.stabilization)
            active=f.W>0
            if tauScale != 1.:tau *= tauScale
            activeTau=tau[active]
            if not len(activeTau) or not np.all(np.isfinite(activeTau) & (activeTau>0)):
                raise ValueError('Invalid active SUPG stabilization')
            if bounded:
                streamline=adv
                streamline[~active]=0.
            else:streamline=np.zeros_like(adv)
            np.multiply(tau[...,None],adv,out=streamline,where=active[...,None])
            if bounded:
                del adv
                for first in range(0,len(active),512):
                    part=slice(first,first+512); mask=active[part]
                    if not (np.isfinite(streamline[part][mask]).all() and np.isfinite(op[part][mask]).all()):
                        raise ValueError('Nonfinite active SUPG assembly inputs')
                print('THERMAL_PHASE: assembling original SUPG matrix',flush=True)
            elif not (np.isfinite(streamline[active]).all() and np.isfinite(op[active]).all()):
                raise ValueError('Nonfinite active SUPG assembly inputs')
            if not np.isfinite(op).all():
                op=np.where(active[...,None],op,0.)
            if bounded:
                # Keep the original full FE operator and exactly the same
                # local BLAS products, but release large scalar scratch and
                # use the row-bounded sparse assembly already used by momentum.
                from types import SimpleNamespace
                from .rotationalOrbit import _spillBacking,spillCSRBacking,evictMappedPages
                if hasattr(f,'_metric'):f._metric=None
                scratch=SimpleNamespace(streamline=streamline,op=op)
                del streamline,op,tau
                diskBytes=_spillBacking(scratch,('streamline','op'))
                if not isinstance(A.data,np.memmap):diskBytes+=spillCSRBacking(A)
                for backing in (scratch.streamline,scratch.op,A.data,A.indices,A.indptr):
                    if isinstance(backing,np.memmap):evictMappedPages(backing,fileCache=True)
                previous=getattr(f.assembly,'momentumScratchBounded',False)
                f.assembly.momentumScratchBounded=True
                try:
                    print(f'THERMAL_PHASE: disk-backed SUPG intermediates {diskBytes} bytes; bounded original-row assembly',flush=True)
                    S=f.bilinear(scratch.streamline,scratch.op)
                finally:
                    f.assembly.momentumScratchBounded=previous
                    del scratch
            else:S=f.bilinear(streamline,op)
            if not np.isfinite(S.data).all():raise ValueError('Nonfinite SUPG matrix coefficients')
            supgBalance=np.asarray(S.sum(axis=0)).ravel()
            A=A+S
            del S
    else:A=f.bilinear(test,adv)+f.diffusion(diff)
    if bounded:
        import ctypes
        trim=getattr(ctypes.CDLL(None),'malloc_trim',None)
        if trim is not None:trim(0)
        print('THERMAL_PHASE: original scalar matrix assembled; solving',flush=True)
    free=np.ones(f.n,bool);free[i]=False;T=np.zeros(f.n)
    def solve(M):
        if linearReducer is None:
            result=np.zeros(f.n)
            result[free]=spsolve(M[free][:,free].tocsc(),q[free])
            return result
        return linearReducer.solve(M,q,i,np.zeros(len(i)),solver.settings.linearTolerance,field="temperature")
    T=solve(A)
    correction=None
    if scheme=='conservative-supg-localdiffusion':
        if linearReducer is not None and getattr(linearReducer,'sector',False):
            raise ValueError('Local diffusion requires full-domain rows')
        from .thermalLocalDiffusion import solveLocalDiffusion
        orbit=None if linearReducer is None else linearReducer.scalar
        # Each full node must have exactly one scalar orbit coefficient.
        if orbit is not None and not np.all(np.diff(orbit.indptr)==1):
            raise ValueError('Unexpected scalar orbit support')
        baseline=T.copy()
        T,D,correction=solveLocalDiffusion(A,q,T,free,solve,orbit)
        added=precisionMatvec(D,T)
        units=solver.liquid.density*solver.liquid.specificHeat
        correction.update(baselineMinimumRise_K=float(baseline.min()),
                          maximumChange_K=float(np.max(np.abs(T-baseline))),
                          unmodifiedSUPGResidual=float(np.linalg.norm((precisionMatvec(A,T)-q)[free])/max(np.linalg.norm(q[free]),1.e-30)),
                          correctionSum_W=float(added.sum())*units,
                          correctionAbsoluteRowSum_W=float(np.abs(added).sum())*units,
                          correctionFixedRowSum_W=float(added[i].sum())*units)
        e=precisionMatvec(A,T)+added-q
    else:e=precisionMatvec(A,T)-q
    if linearReducer is not None and getattr(linearReducer,"sector",False):
        R=linearReducer.scalar[free]
        relative=float(np.linalg.norm(R.T@e[free])/max(np.linalg.norm(R.T@q[free]),1e-30))
    else:relative=float(np.linalg.norm(e[free])/max(np.linalg.norm(q[free]),1e-30))
    if not np.isfinite(T).all() or not np.isfinite(relative) or relative>solver.settings.linearTolerance:
        raise RuntimeError(f'Steady energy residual failure: {relative:.3e}')
    units=solver.liquid.density*solver.liquid.specificHeat
    report=dict(relativeResidual=relative,scalarStateDtype=str(T.dtype),inletReactionHeat_W=-float(e[i].sum())*units,
                freeRowResidualSum_W=float(e[free].sum())*units,
                sourceLoad_W=float(q.sum())*units)
    if correction is not None:report['localDiffusion']=correction
    if conservative:
        report.update(discreteBoundaryAdvection_W=float(precisionMatvec(B,T).sum())*units,
                      conservativeTransport=True)
    if scheme.startswith('conservative-supg'):
        report.update(supgGlobalContribution_W=float(supgBalance@T)*units,
                      tauMin_s=float(activeTau.min()),tauMax_s=float(activeTau.max()),
                      paddedQuadraturePoints=int((~active).sum()))
    return T+v[0],report
