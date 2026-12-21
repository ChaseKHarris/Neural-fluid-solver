"""Incomplete local pivot recovery changes the preconditioner, not the equation."""
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import gmres
from numericalResearch.solvers import axialSchwarz as ax


def test_local_ilu_shift_recovers_pivot_failure(monkeypatch):
    A=diags([-np.ones(11),4*np.ones(12),-np.ones(11)],[-1,0,1],format='csr')
    original=A.copy()
    actual=ax.spilu
    local_calls=[]
    def forced_failure(local,**kwargs):
        local_calls.append(local.copy())
        if len(local_calls)==1:
            raise RuntimeError('Factor is exactly singular')
        return actual(local,**kwargs)
    monkeypatch.setattr(ax,'spilu',forced_failure)
    pre=ax.AxialSchwarz(A,np.arange(12),blockPlanes=2,overlap=1,
                        localDrop=1e-4,localFill=6.,localShift=1e-7,additive=True)
    diff=(local_calls[1]-local_calls[0]).tocoo()
    assert diff.nnz and np.all(diff.row==diff.col)
    assert pre.shiftedBlocks==1 and pre.maximumLocalShift==1e-7
    assert (A-original).nnz==0
    b=np.arange(1.,13.)
    x,info=gmres(A,b,M=pre.asPreconditioner(),rtol=1e-12)
    assert info==0 and np.linalg.norm(A@x-b)/np.linalg.norm(b)<1e-9
