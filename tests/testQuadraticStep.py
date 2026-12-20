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

def test_quadratic_chunked_kernels_preserve_local_matrices():
    rng=np.random.default_rng(309)
    n=1029
    fe=QuadraticFlowElements.__new__(QuadraticFlowElements)
    fe.cells=np.empty((n,24),int)
    fe.N=rng.standard_normal((n,27,24))
    fe.G=rng.standard_normal((n,27,24,3))
    fe.W=rng.random((n,27))
    fe.matrix=lambda values:values
    fe.assembly=object()
    left=rng.standard_normal((1,27,24))
    right=rng.standard_normal(fe.N.shape)
    c=rng.random((n,27))
    bilinear=np.broadcast_to(left,fe.N.shape).swapaxes(1,2)@(fe.W[...,None]*right)
    ga=fe.G.transpose(0,1,3,2).reshape(n,-1,24)
    gb=(fe.G*(fe.W*c)[...,None,None]).transpose(0,1,3,2).reshape(n,-1,24)
    np.testing.assert_array_equal(fe.bilinear(left,right),bilinear)
    np.testing.assert_array_equal(fe.diffusion(c),ga.swapaxes(1,2)@gb)

def test_nested_radial_warm_start_preserves_rotation_and_linear_profiles():
    from numericalResearch.diagnostics.steppedInterpolation import warmStartNestedRadial
    nt=8
    theta=np.arange(nt)*2*np.pi/nt
    def nodes(rad):
        return np.array([[r*np.cos(t),r*np.sin(t),z]
                         for r in rad for z in (.0,.01)
                         for phase in (0.,np.pi/nt) for t in theta+phase])
    src=nodes([.01,.011,.012]); dst=nodes([.01,.01025,.0105,.011,.0115,.012])
    def field(p):
        R=np.linalg.norm(p[:,:2],axis=1); t=np.arctan2(p[:,1],p[:,0])
        ur=2*R; ut=R; uz=3*R+p[:,2]
        return np.column_stack((ur*np.cos(t)-ut*np.sin(t),ur*np.sin(t)+ut*np.cos(t),uz)),4*R+2*p[:,2]
    u,p=field(src); expected,ep=field(dst)
    orbit=np.repeat(np.arange(len(dst)//nt),nt)
    v,q,_=warmStartNestedRadial(src,u,p,dst,nt,orbit)
    np.testing.assert_allclose(v,expected,atol=1e-14,rtol=0)
    np.testing.assert_allclose(q,ep,atol=1e-14,rtol=0)


def test_bounded_scalar_scratch_preserves_full_bilinear_operator():
    from types import SimpleNamespace
    from numericalResearch.execution import ExecutionSettings
    from numericalResearch.solvers.rotationalOrbit import _spillBacking,spillCSRBacking
    mesh,_,_=steppedQuadraticMesh(.00762,.01016,.0127,.01016,.01524,.0254,nr=3,nz=4,nt=8)
    fe=QuadraticFlowElements(mesh,ExecutionSettings("csr"))
    rng=np.random.default_rng(412)
    left=rng.standard_normal(fe.N.shape);right=rng.standard_normal(fe.N.shape)
    original=fe.bilinear(left,right); base=fe.diffusion(np.ones_like(fe.W))
    expected=base+original
    scratch=SimpleNamespace(left=left,right=right)
    assert _spillBacking(scratch,('left','right'))==left.nbytes+right.nbytes
    spillCSRBacking(base)
    fe.assembly.momentumScratchBounded=True
    try:actual=base+fe.bilinear(scratch.left,scratch.right)
    finally:fe.assembly.momentumScratchBounded=False
    for attr in ('indices','indptr'):
        np.testing.assert_array_equal(getattr(actual,attr),getattr(expected,attr))
    np.testing.assert_allclose(actual.data,expected.data,rtol=1e-13,atol=1e-14)


def test_corner_tip_bisection_is_strictly_nested():
    from numericalResearch.meshing.quadraticStep import steppedPartitions
    geom=(.00762,.01016,.0127,.01016,.01524,.0762)
    opts=dict(nr=18,nz=62,radialStretch=3.,axialStretch=3.5,downstreamSplit=.01016,
              cornerLayers=6,cornerRatio=.25,radialCornerRatio=.235,midOutletFromInlet=8,
              coldPocketRadius=.010686187322507019,coldPocketZ=.010884558412879705,
              radialRefineAt=.010852918430869291)
    r,z=steppedPartitions(*geom,**opts)
    rr,zz=steppedPartitions(*geom,**opts,cornerTipRatio=.5)
    for old,new,added in ((r,rr,2),(z,zz,4)):
        assert len(new)==len(old)+added
        assert np.all(np.diff(new)>0)
        assert np.all(np.isin(old,new))
        np.testing.assert_allclose(np.diff(new).min(),.5*np.diff(old).min(),rtol=1e-7,atol=1e-15)


def testCornerWarmStartOrbitConsistency():
    from numericalResearch.diagnostics.steppedInterpolation import warmStartNestedCorner
    import numpy as np
    sectors=8
    a=np.arange(sectors)*2*np.pi/sectors
    points=np.array([[r*np.cos(t),r*np.sin(t),z] for r in (.01,.0101) for z in (0.,.0001) for t in a])
    velocity=np.column_stack((points[:,0]*100,points[:,1]*100,1+points[:,2]))
    pressure=points[:,2]*1000
    target=np.array([[.010000001*np.cos(t),.010000001*np.sin(t),.000000001] for t in a])
    u,p,d=warmStartNestedCorner(points,velocity,pressure,target,sectors,np.zeros(sectors,int))
    np.testing.assert_allclose(u[:,0]*np.cos(a)+u[:,1]*np.sin(a),1.,atol=1e-14)
    np.testing.assert_allclose(-u[:,0]*np.sin(a)+u[:,1]*np.cos(a),0.,atol=1e-14)
    np.testing.assert_allclose(u[:,2],1.,atol=1e-14)
    np.testing.assert_allclose(p,0.,atol=1e-14)
    assert d<1.e-8
