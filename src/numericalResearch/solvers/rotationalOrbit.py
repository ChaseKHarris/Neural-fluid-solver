"""Optional exact rotational-orbit linear accelerator for axisymmetric verification.

The full Cartesian FE operator is assembled and boundary-eliminated before
projection. All full-system residuals are checked; no approximate solution
is accepted. This symmetric-subspace accelerator is not a general helical
solver or a test for symmetry-breaking branches.
"""
import numpy as np
from scipy.sparse import coo_matrix,block_diag,csr_matrix
from .sparseDirect import equilibratedSolve, fullDefectCorrection, residualRoundoffDiagnostic, widerResidual, polishDualResidual, precisionMatvec
from .sparseSystems import ReuseSettings, ReusedLinearSystems
from time import perf_counter
import mmap, os, shutil, tempfile

def streamedMomentumProjection(A,Q,free,rows=16384):
    """Form R.T A R without a second full constrained CSR matrix.

    Fixed rows of R are zero and inactive columns are removed, making the
    result algebraically identical to R_free.T A_free,free R_free.
    """
    R=Q.tocsr(copy=True)
    R.data*=np.repeat(free,np.diff(R.indptr))
    R.eliminate_zeros()
    C=R.tocsc()
    active=np.flatnonzero(np.diff(C.indptr)>0)
    R=C[:,active].tocsr()
    del C
    reduced=csr_matrix((len(active),len(active)),dtype=A.dtype)
    for lo in range(0,A.shape[0],rows):
        part=slice(lo,min(lo+rows,A.shape[0]))
        r=R[part]
        if r.nnz:
            reduced+=r.T@(A[part]@R)
    return reduced.tocsc(),R,active


def spillCSRBacking(A):
    """Keep exact CSR coefficients on local disk during the reduced factor.

    Caller and reducer share this CSR object; replace its three backing
    arrays in place so the large resident copies are no longer referenced.
    Linux keeps the mapping valid after unlinking its temporary files.
    """
    if os.name!='posix':raise ValueError('Disk-backed CSR requires POSIX mmap')
    return _spillBacking(A,('data','indices','indptr'))


def spillQuadratureBacking(fe):
    """Optionally map static exact basis and gradient caches from runner disk."""
    return _spillBacking(fe,('N','G'))


def _spillBacking(A,names):
    sizes=sum(getattr(A,k).nbytes for k in names)
    with tempfile.TemporaryDirectory(prefix='orbit-assembly-') as tmp:
        if shutil.disk_usage(tmp).free < sizes + 512*1024**2:
            raise RuntimeError('Insufficient scratch space for original CSR coefficients')
        for k in names:
            a=getattr(A,k)
            if not a.size:continue
            path=os.path.join(tmp,k)
            with open(path,'wb') as file:
                a.tofile(file)
                file.flush()
                os.fsync(file.fileno())
                if hasattr(os,'posix_fadvise'):
                    os.posix_fadvise(file.fileno(),0,0,os.POSIX_FADV_DONTNEED)
            backing=np.memmap(path,dtype=a.dtype,mode='r',shape=a.shape)
            backing._cacheFile=open(path,'rb')
            setattr(A,k,backing)
            del a
    return sizes

 
def evictMappedPages(backing, *, fileCache=False):
    """Drop process mappings first, then optional owned inode page cache."""
    backing._mmap.madvise(mmap.MADV_DONTNEED)
    handle=getattr(backing,'_cacheFile',None)
    if fileCache and handle is not None and hasattr(os,'posix_fadvise'):
        os.posix_fadvise(handle.fileno(),0,0,os.POSIX_FADV_DONTNEED)
 
 
class RotationalOrbitReducer:
    supportsInexact=True
    projectionRows=16384
    spillFullMomentum=False
    directFilePack=False
    dormantQuadrature=()

    def __init__(self, points, pressureProlongation, sectors, relativeTolerance=1e-9,sector=False,reuse=False,projectionRows=16384,spillFullMomentum=False,directFilePack=False):
        if type(projectionRows) is not int or projectionRows<1:raise ValueError('Invalid momentum projection row chunk')
        self.projectionRows=projectionRows
        self.spillFullMomentum=bool(spillFullMomentum)
        self.directFilePack=bool(directFilePack)
        if self.directFilePack and (not self.spillFullMomentum or sector):raise ValueError('Direct file packing requires full orbit spill mode')
        self.points=np.asarray(points);self.n=len(points);self.tol=relativeTolerance;self.sector=sector
        if sectors<2:raise ValueError('At least two rotational sectors')
        r=np.linalg.norm(points[:,:2],axis=1);theta=np.arctan2(points[:,1],points[:,0]);period=2*np.pi/sectors
        angle=np.mod(theta,period)
        angle[np.isclose(angle,period,atol=1e-8,rtol=0)|np.isclose(angle,0.,atol=1e-8,rtol=0)]=0.
        keys=np.column_stack((np.round(r,11),np.round(points[:,2],11),np.round(angle,8)))
        _,index,counts=np.unique(keys,axis=0,return_inverse=True,return_counts=True)
        if not np.all(np.isin(counts,[1,2]) if sector else counts==sectors):raise ValueError(f'Nonuniform rotational orbits: {np.unique(counts)}')
        n=len(points);m=len(counts);ids=np.arange(n);co=np.cos(theta);si=np.sin(theta)
        self.scalar=coo_matrix((np.ones(n),(ids,index)),shape=(n,m)).tocsr()
        velocity=coo_matrix((np.r_[co,-si,si,co,np.ones(n)],(np.r_[ids,ids,ids+n,ids+n,ids+2*n],np.r_[index,index+m,index,index+m,index+2*m])),shape=(3*n,3*m)).tocsr()
        P=pressureProlongation.tocsr()
        corner=np.full(P.shape[1],-1,int)
        mask=np.diff(P.indptr)==1
        corner[P.indices[P.indptr[:-1][mask]]]=np.flatnonzero(mask)
        if (corner<0).any():raise ValueError('Pressure corners missing')
        _,pi,pc=np.unique(index[corner],return_inverse=True,return_counts=True)
        if not np.all(np.isin(pc,[1,2]) if sector else pc==sectors):raise ValueError('Incomplete pressure orbits')
        pressure=coo_matrix((np.ones(len(pi)),(np.arange(len(pi)),pi)),shape=(len(pi),len(pc))).tocsr()
        self.momentum=block_diag((velocity,pressure),format='csr')
        if not sector:
            phase=np.rint((theta-angle)/period).astype(np.int64)%sectors
            self.momentumPhase=np.r_[phase,phase,phase,phase[corner]]
            self.sectors=sectors
        self.statistics={}
        self.reducedSolver=ReusedLinearSystems(ReuseSettings(method="lu",reuse=True,relativeTolerance=1e-11,maxCycles=3,restart=40)) if reuse else None

    def projectInitial(self,field,x,fixed,values):
        x=x.copy();x[fixed]=values;return x

    def solve(self,A,b,fixed,values,rtol,*,progress=None,stage='linear',field,inexact=False):
        begin=perf_counter();x=np.zeros(len(b));x[fixed]=values
        free=np.ones(len(b),bool);free[fixed]=False
        Q=self.momentum if field=='momentum' else self.scalar
        if Q.shape[0]!=len(b):raise ValueError('Rotational projection dimension mismatch')
        A=A.tocsr();fullRhs=b-A@x
        rhs=fullRhs[free]
        streaming=not self.sector and field=='momentum'
        spilled=0
        if streaming and self.spillFullMomentum:
            print('ORBIT_PHASE: moving original CSR to disk before projection',flush=True)
            arrays=(A.data,A.indices,A.indptr)
            spilled=sum(a.nbytes for a in arrays) if all(isinstance(a,np.memmap) for a in arrays) else spillCSRBacking(A)
            del arrays
        if streaming:
            reduced,R,active=streamedMomentumProjection(A,Q,free,rows=self.projectionRows)
            rr=R.T@fullRhs
        else:
            B=A[free][:,free].tocsr()
            R=Q[free].tocsc();active=np.flatnonzero(np.diff(R.indptr)>0);R=R[:,active].tocsr()
            reduced=(R.T@B@R).tocsc();rr=R.T@rhs
        if not len(active):return x
        if spilled:
            for name in ('data','indices','indptr'):
                backing=getattr(A,name)
                if isinstance(backing,np.memmap):evictMappedPages(backing,fileCache=self.directFilePack)
            quadBytes=0
            for backing in self.dormantQuadrature:
                if isinstance(backing,np.memmap):
                    evictMappedPages(backing,fileCache=self.directFilePack)
                    quadBytes+=backing.nbytes
            if self.directFilePack:
                # Return unused row/chunk buffers to the host before sparse LU.
                import ctypes
                trim=getattr(ctypes.CDLL(None),'malloc_trim',None)
                if trim is not None:trim(0)
                print('ORBIT_PHASE: dropped owned CSR/quadrature page cache before factor',flush=True)
            if quadBytes:print(f'ORBIT_PHASE: released resident pages of {quadBytes} exact quadrature bytes before factor',flush=True)
            print(f'ORBIT_PHASE: projection complete; factoring reduced system with {spilled} original CSR bytes on disk',flush=True)
        if self.reducedSolver is None:solution=equilibratedSolve(reduced,rr)
        else:
            # Normalize the system so the reusable solver's absolute floor is
            # well below the strict relative target. Same reduced equations.
            norm=max(np.linalg.norm(rr),1e-30)
            solution=self.reducedSolver.solve(reduced/norm,rr/norm,np.empty(0,int),np.empty(0),1e-11,field=field)
        lift=R@solution
        if streaming:
            v=lift[free]
            raw=(A@lift-fullRhs)[free]
        else:
            v=lift
            raw=B@v-rhs
        # In a one-sector assembly the seam has cancelling reactions, so
        # check the complete cyclic system residual (not one seam reaction).
        residual=float(np.linalg.norm(R.T@raw if self.sector else raw)/max(np.linalg.norm(rr if self.sector else rhs),1e-30))
        stat=self.statistics.setdefault(field,dict(solves=0,maximumStrictResidual=0.,reducedUnknowns=len(active),fullUnknowns=len(rhs),seconds=0.,sectorProjection=self.sector,streamedMomentum=streaming,projectionRows=self.projectionRows))
        # A reduced Galerkin solution need not satisfy the unprojected
        # rows to the same precision, particularly in nanometre corner
        # layers. Correct the scalar in the actual full free-row space
        # without imposing or averaging rotational orbits. This is not a
        # sector correction, nor is it a full unrestricted momentum solve.
        if not self.sector and field=='temperature' and residual>min(rtol,self.tol):
            before=residual
            rhsNorm=max(np.linalg.norm(rhs),1e-30)
            # A sharp corner has extreme element aspect ratios; six
            # accepted monotone corrections may not reach the original
            # strict gate. Extend only the outer budget, never the gate
            # or Krylov storage. Stop immediately on success/stagnation.
            correctionBudget=24
            v,history=fullDefectCorrection(B,rhs,v,min(rtol,self.tol)*rhsNorm,maxCorrections=correctionBudget,stagnationCycles=12)
            residual=float(np.linalg.norm(B@v-rhs)/rhsNorm)
            stat['fullScalarDefectCorrection']={'before':before,'after':residual,'acceptedCorrections':len(history)-1,'unrestricted':True,
                                               'budget':correctionBudget,'stagnationCycles':12,'relativeHistory':[float(e/rhsNorm) for e in history]}
            if residual>min(rtol,self.tol):
                stat['scalarRoundoffDiagnostic']=residualRoundoffDiagnostic(B,rhs,v)
                print('FULL_SCALAR_ROUNDOFF:',stat['scalarRoundoffDiagnostic'],flush=True)
                # Strong full-space angular inverse for the accurately
                # accumulated original defect; retain the raw gate as well.
                from .allAngular import allAngularSolve
                wide=widerResidual(B,rhs,v)
                wideNorm=float(np.linalg.norm(wide))
                historyWide=[wideNorm/rhsNorm]
                for _ in range(3):
                    if residual<=min(rtol,self.tol):break
                    defect=np.zeros(len(b));defect[free]=-np.asarray(wide,dtype=float)
                    dv,detail=allAngularSolve(A,defect,free,Q,self.momentumPhase[:len(b)],self.sectors)
                    accepted=False
                    for frac in (1.,.5,.25,1.5):
                        trial=v+frac*dv[free]
                        rw=widerResidual(B,rhs,trial)
                        norm=float(np.linalg.norm(rw))
                        rawNorm=float(np.linalg.norm(B@trial-rhs)/rhsNorm)
                        if np.isfinite(norm) and (norm<wideNorm or (rawNorm<=min(rtol,self.tol) and norm<=min(rtol,self.tol)*rhsNorm)):
                            v,wide,wideNorm=trial,rw,norm
                            residual=rawNorm
                            historyWide.append(wideNorm/rhsNorm);accepted=True;break
                    if not accepted:break
                stat['fullScalarExtendedPrecisionDefect']=dict(history=historyWide,rawFloat64Relative=residual,precisionBits=int(np.finfo(np.longdouble).nmant),unrestricted=True)
                print('FULL_SCALAR_ACCURATE_ORIGINAL_ROWS:',stat['fullScalarExtendedPrecisionDefect'],flush=True)
                # Both independently accumulated residuals must pass.
                residual=max(residual,wideNorm/rhsNorm)
                if residual>min(rtol,self.tol):
                    v,dual=polishDualResidual(B,rhs,v,min(rtol,self.tol)*rhsNorm)
                    residual=max(dual[-1])/rhsNorm
                    stat['dualResidualPolish']={'relativeHistory':[[float(x/rhsNorm) for x in row] for row in dual],
                                                'acceptedCorrections':len(dual)-1,'unrestricted':True}
                    print('FULL_SCALAR_DUAL_POLISH:',stat['dualResidualPolish'],flush=True)
                if residual>min(rtol,self.tol) and np.finfo(np.longdouble).nmant>np.finfo(float).nmant:
                    # Precision escalation of the *solution*, not a relaxed
                    # relative residual. Keep the actual wider unknowns and
                    # evaluate the original unscaled CSR on those unknowns.
                    # Never cast the accepted state back to float64 here.
                    v=np.asarray(v,dtype=np.longdouble)
                    wide=widerResidual(B,rhs,v)
                    beforeWide=float(np.linalg.norm(wide)/rhsNorm)
                    for _ in range(3):
                        if float(np.linalg.norm(wide)/rhsNorm)<=min(rtol,self.tol):break
                        defect=np.zeros(len(b));defect[free]=-np.asarray(wide,dtype=float)
                        dv,_=allAngularSolve(A,defect,free,Q,self.momentumPhase[:len(b)],self.sectors)
                        trial=v+dv[free].astype(np.longdouble)
                        rw=widerResidual(B,rhs,trial)
                        if np.linalg.norm(rw)>=np.linalg.norm(wide):break
                        v,wide=trial,rw
                    actual=float(np.linalg.norm(precisionMatvec(B,v)-rhs)/rhsNorm)
                    independent=float(np.linalg.norm(wide)/rhsNorm)
                    stat['extendedScalarState']=dict(dtype=str(v.dtype),precisionBits=int(np.finfo(v.dtype).nmant),
                        before=beforeWide,originalCSRRelative=actual,independentWidenedCSRRelative=independent,
                        castFloat64Relative=float(np.linalg.norm(B@v.astype(float)-rhs)/rhsNorm))
                    residual=max(actual,independent)
                    x=x.astype(np.longdouble)
                    print('FULL_SCALAR_EXTENDED_STATE:',stat['extendedScalarState'],flush=True)
            print(f'  {stage}: full scalar defect correction {before:.6e} -> {residual:.6e} ({len(history)-1} accepted)',flush=True)
        if spilled and self.directFilePack:
            # The strict original-row check reread the full CSR. Evict it
            # again before the next nonlinear assembly, not just before LU.
            for backing in (A.data,A.indices,A.indptr,*self.dormantQuadrature):
                if isinstance(backing,np.memmap):evictMappedPages(backing,fileCache=True)
            print('ORBIT_PHASE: dropped owned reread cache after strict residual',flush=True)
        if spilled:stat['diskBackedFullCSRBytes']=spilled
        if self.reducedSolver is not None:stat['reducedSolver']=self.reducedSolver.statistics.get(field,{}).copy()
        stat['solves']+=1;stat['maximumStrictResidual']=max(stat['maximumStrictResidual'],residual);stat['seconds']+=perf_counter()-begin
        if not np.isfinite(residual) or residual>min(rtol,self.tol):
            raise RuntimeError(f'Rotational lift failed full-system residual gate: {residual:.3e}')
        if progress:progress.emit(stage,'cyclic projected residual' if self.sector else 'full rotational lift residual',residual)
        x[free]=v;return x
