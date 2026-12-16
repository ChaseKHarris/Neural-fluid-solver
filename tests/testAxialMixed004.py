import numpy as np
from scipy.sparse import diags
from numericalResearch.solvers.sparseSystems import ReuseSettings,ReusedLinearSystems

def test_axial_schwarz_true_global_residual_and_reuse():
    n=100
    A=diags([-np.ones(n-1),4*np.ones(n),-2*np.ones(n-1)],[-1,0,1],format='csr')
    b=np.arange(n,dtype=float)
    r=ReusedLinearSystems(ReuseSettings(method='axial-gmres',relativeTolerance=1e-9,absoluteTolerance=0,equilibrationPasses=4,restart=25,maxCycles=5),dofPlanes=np.arange(n)//2)
    for rhs in (b,2*b):
        x=r.solve(A,rhs,np.array([0]),np.array([0.]),1e-9,field='momentum')
        assert np.linalg.norm((A@x-rhs)[1:])/np.linalg.norm(rhs[1:])<1e-9
    assert r.statistics['momentum']['reusedSolves']==1

def test_quadratic_pressure_and_physical_laplacian():
    from numericalResearch.solvers.quadraticFlowElements import QuadraticFlowElements
    from numericalResearch.meshing.quadraticSweep import QuadraticSweepMesh
    from numericalResearch.execution import ExecutionSettings
    # One flat Q8 section swept with a very long pitch (valid curved map).
    points=np.array([[1.,0.],[2.,0.],[2.,1.],[1.,1.],[1.5,0.],[2.,.5],[1.5,1.],[1.,.5]])*.001
    section=dict(points=points,quads=np.array([[0,1,2,3,4,5,6,7]]),tri=np.empty((0,6),int),
                 edges=np.array([[0,1,4],[1,2,5],[2,3,6],[3,0,7]]),tags=np.array(['pin','wire','duct','pin']),pitch=.05)
    m=QuadraticSweepMesh(section,np.array([0.,.01]))
    f=QuadraticFlowElements(m,ExecutionSettings('csr'))
    P=f.pressureProlongation()
    assert P.shape==(24,8)
    np.testing.assert_allclose(P@np.ones(8),1.,atol=1e-14)
    np.testing.assert_allclose(P[f.pressureCornerIds].toarray(),np.eye(8))
    lap=f.ensureLaplacian()
    active=f.W>0
    # Constant and physical axial coordinate exactly reproduced by basis.
    np.testing.assert_allclose(lap.sum(axis=-1)[active],0.,atol=.05)
    z=m.points[m.cells,2]
    np.testing.assert_allclose(np.einsum('eqa,ea->eq',lap,z)[active],0.,atol=1e-4)

def test_triangular_only_and_empty_quadratic_sections():
    from numericalResearch.meshing.quadraticSweep import QuadraticSweepMesh
    from numericalResearch.solvers.quadraticFlowElements import QuadraticFlowElements
    from numericalResearch.execution import ExecutionSettings
    points=np.array([[1.,0.],[2.,0.],[1.,1.],[1.5,0.],[1.5,.5],[1.,.5]])*.001
    section=dict(points=points,quads=np.empty((0,8),int),tri=np.array([[0,1,2,3,4,5]]),
                 edges=np.array([[0,1,3],[1,2,4],[2,0,5]]),tags=np.array(['pin','wire','duct']),pitch=.05)
    m=QuadraticSweepMesh(section,np.array([0.,.01]))
    assert m.nodeCount==18 and m.cellCount==1 and m.widths[0]==6
    f=QuadraticFlowElements(m,ExecutionSettings('csr'))
    P=f.pressureProlongation()
    assert P.shape==(18,6)
    np.testing.assert_allclose(P@np.ones(6),1.,atol=1e-14)
    section['tri']=np.empty((0,6),int)
    try:
        QuadraticSweepMesh(section,np.array([0.,.01]))
    except ValueError as exc:
        assert 'Empty quadratic section' in str(exc)
    else:
        raise AssertionError('Empty section was accepted')
