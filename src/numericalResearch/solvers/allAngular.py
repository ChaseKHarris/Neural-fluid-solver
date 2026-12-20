"""Unrestricted full angular basis solve of a fully assembled Cartesian operator.

The block Fourier transform includes every angular harmonic. Representative
block rows define a memory-bounded cyclic inverse; the computed answer is
accepted only by the unchanged original *full* Cartesian residual. This is
not a sector mesh or a restriction of the unknowns to the zero harmonic.
"""
import numpy as np
from time import perf_counter
from .rotationalOrbit import RotationalOrbitReducer,spillCSRBacking,evictMappedPages
from .sparseDirect import equilibratedSolve


def allAngularSolve(A,b,free,Q,phase,sectors,*,beforeFactor=None):
    """Solve with every Fourier mode in the rotating local component basis."""
    ids=[np.flatnonzero(free&(phase==j)) for j in range(sectors)]
    base=Q[ids[0]].tocsr()
    active=np.unique(base.indices)
    m=len(active)
    if m*sectors!=int(free.sum()):
        raise ValueError('Angular free rows do not form complete rotational copies')
    maps=[Q[i][:,active].tocsr() for i in ids]
    for R in maps:
        if R.shape!=(m,m) or not np.allclose(np.asarray(R.power(2).sum(axis=0)).ravel(),1.,rtol=0,atol=1e-12):
            raise ValueError('Nonuniform rotational boundary constraints')
    # Use exact coefficients of the original full CSR, not a sector-assembled
    # matrix. Only a representative block row is needed for the circulant
    # inverse; every original row is used by the caller's strict check.
    rows=A[ids[0]].tocsr()
    blocks={}
    for j,(i,R) in enumerate(zip(ids,maps)):
        part=rows[:,i]
        if part.nnz:
            M=(maps[0].T@part@R).tocsc()
            M.eliminate_zeros()
            if M.nnz:blocks[j]=M
    del rows,part
    rhs=np.stack([R.T@b[i] for i,R in zip(ids,maps)])
    spectrum=np.fft.rfft(rhs,axis=0)
    result=np.empty_like(spectrum)
    if beforeFactor:beforeFactor()
    for k in range(len(spectrum)):
        real=(k==0 or (sectors%2==0 and k==sectors//2))
        M=None
        for j,B in blocks.items():
            weight=(1. if k==0 else (-1.)**j) if real else np.exp(2j*np.pi*k*j/sectors)
            term=B*weight
            M=term if M is None else M+term
        result[k]=equilibratedSolve(M,spectrum[k].real if real else spectrum[k])
        print(f'ALL_ANGLE: solved harmonic {k}/{len(spectrum)-1}',flush=True)
        del M,term
    values=np.fft.irfft(result,n=sectors,axis=0)
    x=np.zeros(len(b))
    for j,(i,R) in enumerate(zip(ids,maps)):x[i]=R@values[j]
    return x,dict(fourierModes=sectors,independentRealComplexFactors=len(spectrum),
                  fullFreeUnknowns=int(free.sum()),blockUnknowns=m,nonzeroBlockOffsets=list(blocks))


class AllAngularReducer(RotationalOrbitReducer):
    """Full-space momentum verification, with unchanged scalar orbit path."""
    def solve(self,A,b,fixed,values,rtol,*,progress=None,stage='linear',field,inexact=False):
        if field!='momentum':
            return super().solve(A,b,fixed,values,rtol,progress=progress,stage=stage,field=field,inexact=inexact)
        if self.sector:raise ValueError('All angular modes require a full mesh')
        start=perf_counter()
        A=A.tocsr()
        x=np.zeros(len(b));x[fixed]=values
        free=np.ones(len(b),bool);free[fixed]=False
        rhs=b-A@x
        spilled=0
        if self.spillFullMomentum:
            spilled=sum(a.nbytes for a in (A.data,A.indices,A.indptr)) if all(isinstance(a,np.memmap) for a in (A.data,A.indices,A.indptr)) else spillCSRBacking(A)
        def release():
            for backing in (A.data,A.indices,A.indptr,*self.dormantQuadrature):
                if isinstance(backing,np.memmap):evictMappedPages(backing,fileCache=self.directFilePack)
            if self.directFilePack:
                import ctypes
                trim=getattr(ctypes.CDLL(None),'malloc_trim',None)
                if trim is not None:trim(0)
        v,details=allAngularSolve(A,rhs,free,self.momentum,self.momentumPhase,self.sectors,beforeFactor=release)
        x+=v
        residual=float(np.linalg.norm((A@x-b)[free])/max(np.linalg.norm(rhs[free]),1e-30))
        release()
        stat=self.statistics.setdefault(field,dict(solves=0,maximumStrictResidual=0.,seconds=0.,sectorProjection=False,unrestrictedAngularBasis=True))
        stat.update(details,diskBackedFullCSRBytes=spilled)
        stat['solves']+=1;stat['seconds']+=perf_counter()-start
        stat['maximumStrictResidual']=max(stat['maximumStrictResidual'],residual)
        print(f'ALL_ANGLE: original full-row relative residual {residual:.9e}',flush=True)
        if not np.isfinite(residual) or residual>min(rtol,self.tol):
            raise RuntimeError(f'All angular full-system residual gate failed: {residual:.3e}')
        if progress:progress.emit(stage,'all angular original full residual',residual)
        return x
