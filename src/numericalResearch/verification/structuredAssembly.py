"""Measured scalar assembly and SPD linear solve proxy on reduced node meshes."""
from time import perf_counter
import numpy as np
from scipy.sparse.linalg import cg
from numericalResearch.execution import ExecutionSettings
from .hybridAssembly import ElementBlock


def measure(points,wedges,hexes,repeats=3):
    import pyamg
    start=perf_counter()
    blocks=[ElementBlock(points,c,k,ExecutionSettings("csr")) for c,k in ((wedges,"prism"),(hexes,"hexahedron")) if len(c)]
    setup=perf_counter()-start
    def assemble():
        v=[b.matrices() for b in blocks];M,K=v[0]
        for a,b in v[1:]:M=M+a;K=K+b
        return M,K
    M,K=assemble();times=[]
    for _ in range(repeats):
        start=perf_counter();M,K=assemble();times.append(perf_counter()-start)
    one=np.ones(len(points));x=points[:,0];volume=float(one@(M@one));energy=float(x@(K@x))
    if not np.isclose(energy,volume,rtol=1e-8,atol=1e-18):raise RuntimeError("Scalar linear patch check failed")
    # Same manufactured discrete linear axial solution, Dirichlet end planes.
    # The implied load includes the lateral flux required by this field.
    # This is not a coupled incompressible pressure/velocity solve.
    z=points[:,2];exact=(z-z.min())/(z.max()-z.min());free=(z>z.min())&(z<z.max())
    A=K[free][:,free].tocsr();rhs=A@exact[free]
    start=perf_counter();mg=pyamg.smoothed_aggregation_solver(A,symmetry="hermitian");pre=perf_counter()-start
    residual=[];start=perf_counter()
    u,info=cg(A,rhs,M=mg.aspreconditioner(),rtol=1e-8,atol=0.,maxiter=500,callback=lambda x:residual.append(1))
    solve=perf_counter()-start
    error=float(np.linalg.norm(u-exact[free])/np.linalg.norm(exact[free]))
    return dict(nodes=len(points),cells=len(wedges)+len(hexes),matrixNonzeros=int(K.nnz),freeNonzeros=int(A.nnz),
                setupSeconds=setup,medianAssemblySeconds=float(np.median(times)),amgSetupSeconds=pre,solveSeconds=solve,
                iterations=len(residual),cgInfo=int(info),relativeResidual=float(np.linalg.norm(A@u-rhs)/np.linalg.norm(rhs)),
                relativeFieldError=error,volume=volume,quadraturePoints=sum(b.W.size for b in blocks))
