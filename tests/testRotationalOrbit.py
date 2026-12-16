import numpy as np
from scipy.sparse import eye
from numericalResearch.meshing.quadraticStep import steppedQuadraticMesh
from numericalResearch.solvers.quadraticFlowElements import QuadraticFlowElements
from numericalResearch.solvers.rotationalOrbit import RotationalOrbitReducer
from numericalResearch.execution import ExecutionSettings

def test_orbit_projection_and_sector_laplacian():
    args=(.00762,.01016,.0127,.01016,.01524,.0762)
    for sector in (False,True):
        mesh,_,_=steppedQuadraticMesh(*args,nr=3,nz=4,nt=8,sector=sector)
        f=QuadraticFlowElements(mesh,ExecutionSettings('csr'))
        r=RotationalOrbitReducer(mesh.points,f.pressureProlongation(),8,sector=sector)
        x=np.arange(r.momentum.shape[1],dtype=float)
        expected=r.momentum@x
        out=r.solve(eye(len(expected)),expected,np.empty(0,int),np.empty(0),1e-9,field='momentum')
        assert np.allclose(out,expected)
        assert np.allclose(f.ensureLaplacian(),np.trace(f.ensureHessian(),axis1=-2,axis2=-1),rtol=2e-5,atol=1e-4)
        assert bool(mesh.periodicSurfaceNames)==sector
