"""Replay instrumentation must not change the equations being compared."""
import numpy as np
import pytest
from scipy.sparse import eye
from numericalResearch.diagnostics.linearReplay import LinearReplayRecorder, ReplayCaptured
from numericalResearch.solvers import ReusedLinearSystems, ReuseSettings


def testRecorderDelegatesAndStopsBeforeFinalSolve():
    delegate=ReusedLinearSystems(ReuseSettings(method="ilu-gmres"))
    recorder=LinearReplayRecorder(delegate,"momentum",2)
    A=eye(4,format="csr")
    b=np.arange(4,dtype=float)
    fixed=np.array([0]); values=np.array([2.])
    recorder.projectInitial("momentum",np.zeros(4),fixed,values)
    x=recorder.solve(A,b,fixed,values,1e-8,field="momentum")
    assert np.array_equal(x,[2.,1.,2.,3.])
    assert recorder.systems[0].relativeResidual(x)<1e-8
    b[1]=10.
    with pytest.raises(ReplayCaptured):
        recorder.solve(A,b,fixed,values,1e-8,field="momentum")
    assert len(recorder.systems)==2
    assert recorder.systems[0].rhs[1]==1.
    assert recorder.systems[1].rhs[1]==10.
    assert delegate.diagnostics()["systems"]["momentum"]["solves"]==1
    assert recorder.initialGuess[0]==2.
    y=recorder.systems[1].solve(delegate,"momentum")
    assert recorder.systems[1].relativeResidual(y)<1e-8
    assert delegate.diagnostics()["systems"]["momentum"]["reusedSolves"]==1
