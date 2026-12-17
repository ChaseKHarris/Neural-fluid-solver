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

def test_collar_axial_redistribution_retains_geometry_and_cell_budget():
    from numericalResearch.meshing.quadraticStep import steppedPartitions
    geom=(.00762,.01016,.0127,.01016,.01524,.0762)
    opts=dict(nr=24,nz=40,radialStretch=3.5,axialStretch=3.5,downstreamSplit=.01016,cornerLayers=6)
    r,z=steppedPartitions(*geom,**opts)
    rr,zz=steppedPartitions(*geom,**opts,collarAxialExtra=6)
    np.testing.assert_array_equal(r,rr)
    assert len(z)==len(zz) and np.all(np.diff(zz)>0)
    z0,z1=geom[3:5];split=z1+opts["downstreamSplit"]
    assert sum((zz>z0)&(zz<z1)) == sum((z>z0)&(z<z1))+6
    assert sum(zz>split) == sum(z>split)-6
    for station in [0.,z0,z1,split,geom[-1]]:
        assert station in zz
