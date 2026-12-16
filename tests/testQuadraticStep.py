import numpy as np
from numericalResearch.meshing.quadraticStep import steppedQuadraticMesh
from numericalResearch.solvers.quadraticFlowElements import QuadraticFlowElements
from numericalResearch.solvers.steadyAxisymmetricStep import AxisymmetricStep

def test_step_geometry_and_pressure_map():
    a,c,b,z0,z1,L=.00762,.01016,.0127,.01016,.01524,.0254
    mesh,r,z=steppedQuadraticMesh(a,c,b,z0,z1,L,nr=3,nz=4,nt=8)
    assert len(mesh.hex24)>0 and len(mesh.wedge18)>0
    assert set(mesh.surfaceNames)=={'inlet','outlet','pin','duct','stepWall','stepShoulders'}
    from numericalResearch.execution import ExecutionSettings
    f=QuadraticFlowElements(mesh,ExecutionSettings("csr"))
    volume=np.pi*((b*b-a*a)*(L-z1+z0)+(b*b-c*c)*(z1-z0))
    assert abs(f.W.sum()/volume-1)<.01
    assert f.scaledJacobian.min()>0
    P=f.pressureProlongation()
    assert np.allclose(P@np.ones(P.shape[1]),1.)
    m=AxisymmetricStep(r,z,a,c,b,z0,z1)
    assert np.isclose(m.W.sum(),volume)
