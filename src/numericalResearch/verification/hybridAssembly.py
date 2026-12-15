"""Element-level scalar assembly comparison, not a fluid solve."""
from time import perf_counter
import numpy as np
from numericalResearch.execution import ExecutionSettings
from numericalResearch.solvers.assembly import createAssembly
from numericalResearch.solvers.flowElements import rule
from numericalResearch.meshing.sweptHex import hexRule


class ElementBlock:
    """One homogeneous block on a shared global DOF space."""
    def __init__(self,points,cells,kind,execution):
        self.cells=cells;self.plan=createAssembly(cells,len(points),execution)
        x=points[cells];N=[];G=[];W=[]
        for n,g,w in hexRule() if kind=="hexahedron" else rule("prism"):
            J=np.einsum("eai,aj->eij",x,g);d=np.linalg.det(J)
            if np.any(d<=0):raise ValueError("Nonpositive integration Jacobian")
            N.append(n);G.append(np.einsum("aj,eji->eai",g,np.linalg.inv(J)));W.append(w*d)
        self.G=np.stack(G,axis=1);self.W=np.stack(W,axis=1)
        self.N=np.broadcast_to(np.array(N),self.G.shape[:-1])

    def matrices(self):
        return self.plan.bilinear(self.W,self.N,self.N),self.plan.diffusion(self.W,1.,self.G)


def benchmarkAssembly(source,mixed,repeats: int=5,execution=ExecutionSettings("csr")) -> dict:
    """Equal nodes, geometry and physical volume; compare actual CSR matrices.

    A scalar mass/diffusion assembly proxy, including the addition of the
    two mixed sparse blocks. Does not measure pressure coupling or iterations.
    """
    p=mixed.points;one=np.ones(len(p));x=p[:,0];results={}
    for label,entries in (("prism",((source,"prism"),)),("hybrid",((mixed.wedges,"prism"),(mixed.hexes,"hexahedron")))):
        start=perf_counter()
        blocks=[ElementBlock(p,c,k,execution) for c,k in entries if len(c)]
        setup=perf_counter()-start
        def run():
            values=[b.matrices() for b in blocks]
            M,K=values[0]
            for a,b in values[1:]:M=M+a;K=K+b
            return M,K
        M,K=run();times=[]
        for _ in range(repeats):
            start=perf_counter();M,K=run();times.append(perf_counter()-start)
        volume=float(one@(M@one));energy=float(x@(K@x))
        if not np.isclose(volume,mixed.report["sourceVolume"],rtol=1e-9,atol=1e-18) or not np.isclose(energy,volume,rtol=1e-8,atol=1e-18):
            raise RuntimeError("Scalar constant/linear patch check failed")
        results[label]=dict(setupSeconds=setup,medianAssemblySeconds=float(np.median(times)),samples=times,
            matrixNonzeros=int(K.nnz),massNonzeros=int(M.nnz),quadraturePoints=sum(b.W.size for b in blocks),
            localMatrixEntries=sum(len(b.cells)*b.cells.shape[1]**2 for b in blocks),
            constantMassIntegral=volume,linearDiffusionEnergy=energy,
            quadratureBytes=sum(b.G.nbytes+b.W.nbytes for b in blocks))
    results["assemblySpeedup"]=results["prism"]["medianAssemblySeconds"]/results["hybrid"]["medianAssemblySeconds"]
    return results
