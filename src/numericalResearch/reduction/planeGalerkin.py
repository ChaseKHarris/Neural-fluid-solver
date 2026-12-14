"""Transverse POD Galerkin reduction of assembled steady flow equations.

The full Cartesian mesh supplies quadrature and the original discretization.
Independent modal coefficients are solved on each axial station. Physical
Dirichlet values are lifted exactly; all trial and test modes vanish there.
No solution snapshots are used as online initial guesses or forcing.
"""
from dataclasses import dataclass
from time import perf_counter
import numpy as np
from scipy.sparse import coo_matrix,block_diag
from .basis import fitBasis
from numericalResearch.solvers.linear import solveLinear


@dataclass(frozen=True)
class PlaneBasis:
    modes: np.ndarray
    rank: int
    retained: int
    enrichment: int
    singularValues: np.ndarray


def fitPlaneBasis(samples,weights,fraction,homogeneous=None,constant=None):
    """Uncentered weighted POD of homogeneous snapshots with exact enrichment.

    Retain ceil(fraction * empirical rank) POD modes of the residual after
    removing the optional constant/conservation vector; count enrichment
    separately. Euclidean QR only changes modal coordinates, not the span.
    """
    X=np.asarray(samples,float);w=np.asarray(weights,float)
    if X.ndim!=2 or X.shape[1]!=len(w) or np.any(w<=0) or not 0<fraction<=1:
        raise ValueError("Invalid section snapshot, weights or fraction")
    keep=np.ones(len(w),bool) if homogeneous is None else ~np.asarray(homogeneous,bool)
    if not keep.any():raise ValueError("No free transverse DOFs")
    X=X[:,keep]*np.sqrt(w[keep])
    E=np.empty((keep.sum(),0))
    if constant is not None:
        c=np.asarray(constant,float)[keep]*np.sqrt(w[keep])
        if np.linalg.norm(c)>0:E=(c/np.linalg.norm(c))[:,None]
    X=X-(X@E)@E.T
    _,s,V=np.linalg.svd(X,full_matrices=False)
    rank=int(np.count_nonzero(s>s[0]*1e-12)) if len(s) and s[0]>1e-30 else 0
    m=int(np.ceil(fraction*rank));B=np.column_stack((E,V[:m].T))/np.sqrt(w[keep,None])
    if B.shape[1]==0:raise ValueError("Zero-rank field without enrichment")
    Q=np.linalg.qr(B,mode="reduced")[0]
    full=np.zeros((len(w),Q.shape[1]));full[keep]=Q
    return PlaneBasis(full,rank,m,E.shape[1],s)


class PlaneGalerkin:
    """Projection of the *assembled equations*, not snapshot interpolation.

    One basis per field, one coefficient vector per plane. Momentum and
    pressure are solved as a coupled reduced saddle-point system. Scalar
    equations use the same projection. Pressure has a constant section mode;
    temperature has a constant on the free nodes to retain the summed energy
    equation. The auxiliary graph flux projection remains full order.
    """
    def __init__(self,planes,nodesPerPlane,bases):
        self.planes=int(planes);self.n=int(nodesPerPlane);self.total=self.n*self.planes
        self.bases=dict(bases);self.cache={};self.stats={}
        self.buildSeconds=0.;self.projectionSeconds=0.;self.factorSolveSeconds=0.

    def _field(self,name,fixed):
        N=self.total;n=self.n;d=3 if name=="velocity" else 1
        B=self.bases[name].modes
        mask=np.zeros(d*N,bool);mask[np.asarray(fixed,int)]=True
        key=(name,mask.tobytes())
        if key in self.cache:return self.cache[key]
        start=perf_counter();rows=[];cols=[];data=[];k=0
        for z in range(self.planes):
            ids=np.concatenate([np.arange(z*n,(z+1)*n)+i*N for i in range(d)])
            free=~mask[ids];C=B[free];active=ids[free]
            if not len(active):continue
            # Only change a basis if additional Dirichlet DOFs remove rank.
            # SVD yields an orthonormal basis on the actual free nodes.
            u,s,_=np.linalg.svd(C,full_matrices=False);rank=int(np.count_nonzero(s>1e-11))
            Q=u[:,:rank]
            if not rank:continue
            rows.append(np.repeat(active,rank));cols.append(np.tile(np.arange(k,k+rank),len(active)));data.append(Q.ravel());k+=rank
        P=coo_matrix((np.concatenate(data),(np.concatenate(rows),np.concatenate(cols))),shape=(d*N,k)).tocsr()
        P.eliminate_zeros();self.cache[key]=P;self.buildSeconds+=perf_counter()-start
        return P

    def projection(self,field,fixed):
        fixed=np.asarray(fixed,int)
        if field=="momentum":
            return block_diag((self._field("velocity",fixed[fixed<3*self.total]),
                self._field("pressure",fixed[fixed>=3*self.total]-3*self.total)),format="csr")
        return self._field(field,fixed)

    def projectInitial(self,field,x,fixed,values):
        P=self.projection(field,fixed);lift=np.zeros(len(x));lift[fixed]=values
        return lift+P@(P.T@(x-lift))

    def solve(self,A,b,fixed,values,rtol,*,progress=None,stage="linear",field):
        P=self.projection(field,fixed);lift=np.zeros(len(b));lift[fixed]=values
        start=perf_counter();rhs=b-A@lift
        Ar=(P.T@(A@P)).tocsc();br=np.asarray(P.T@rhs).ravel()
        self.projectionSeconds+=perf_counter()-start
        start=perf_counter()
        result=solveLinear(Ar,br,method="lu",rtol=rtol,atol=1e-11)
        self.factorSolveSeconds+=perf_counter()-start
        x=lift+P@result.solution
        free=np.ones(len(b),bool);free[fixed]=False
        correction=0.;corrected=0
        if field in ("k","omega"):
            # Shift along the exactly retained free constant vector per
            # plane only if needed for positivity. This remains in the
            # trial space but perturbs Galerkin stationarity; report it.
            floor=0. if field=="k" else 1e-10
            before=x.copy()
            for z in range(self.planes):
                ids=np.arange(z*self.n,(z+1)*self.n);ids=ids[free[ids]]
                if len(ids) and x[ids].min()<floor:
                    corrected+=int(np.count_nonzero(x[ids]<floor))
                    x[ids]+=floor-x[ids].min()
            correction=float(np.linalg.norm(x-before)/max(np.linalg.norm(before[free]),1e-30))
        residual=A@x-b;denom=max(np.linalg.norm(rhs[free]),1e-30)
        record=dict(fullUnknowns=int(free.sum()),reducedUnknowns=P.shape[1],
            reducedNNZ=Ar.nnz,relativeProjectedResidual=float(np.linalg.norm(P.T@residual)/max(np.linalg.norm(br),1e-30)),
            relativeFullResidual=float(np.linalg.norm(residual[free])/denom),
            positivityCorrection=correction,correctedNodes=corrected)
        prev=self.stats.get(field,{})
        record["solves"]=prev.get("solves",0)+1
        record["maxPositivityCorrection"]=max(correction,prev.get("maxPositivityCorrection",0.))
        self.stats[field]=record
        if progress is not None:progress.emit(stage,"relative projected residual",record["relativeProjectedResidual"],method="POD-LU")
        return x

    def diagnostics(self):
        return dict(bases={key:dict(empiricalRank=b.rank,retainedPOD=b.retained,enrichment=b.enrichment,dimension=b.modes.shape[1]) for key,b in self.bases.items()},
            linearSystems=self.stats,basisAssemblySeconds=self.buildSeconds,operatorProjectionSeconds=self.projectionSeconds,reducedFactorSolveSeconds=self.factorSolveSeconds)
