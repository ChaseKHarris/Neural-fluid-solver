import numpy as np
from numericalResearch.solvers.steadyAxisymmetricStep import AxisymmetricStep
from numericalResearch.solvers.sparseDirect import equilibratedSolve
from scipy.sparse import csc_matrix

def test_equilibrated_sparse_original_residual():
    A=csc_matrix([[1e-10,2e-9,0],[5e-6,3,1],[0,2e4,3e7]])
    truth=np.array([3.,-2.,1.]);rhs=A@truth
    x=equilibratedSolve(A,rhs)
    assert np.allclose(x,truth,rtol=1e-12,atol=1e-12)
    assert np.linalg.norm(A@x-rhs)/np.linalg.norm(rhs)<1e-12

def test_axisymmetric_steady_seed_and_checkpoint():
    a,c,b,z0,z1,L=.00762,.01016,.0127,.01016,.01524,.0762
    r=np.r_[np.linspace(a,c,5)[:-1],np.linspace(c,b,5)]
    z=np.r_[np.linspace(0,z0,7)[:-1],np.linspace(z0,z1,4)[:-1],np.linspace(z1,L,10)]
    m=AxisymmetricStep(r,z,a,c,b,z0,z1)
    U=.005;rho=1000.;mu=.001;k=.6;cp=4180.
    gamma=8*mu*U/(a*a+b*b-(b*b-a*a)/np.log(b/a))
    def velocity(r):return gamma/(4*mu)*(b*b-r*r-(b*b-a*a)*np.log(b/r)/np.log(b/a))
    def shear(r):return gamma/4*(-2*r+(b*b-a*a)/(r*np.log(b/a)))
    options=dict(nu=mu/rho,alpha=k/(rho*cp),rho=rho,cp=cp,k=k,heat=100.,Tin=293.15,inlet=velocity,shear=shear)
    u,p,T,d=m.solve(**options)
    checkpoints=[]
    v,p2,T2,d2=m.solve(**options,initial={'velocity':u,'pressure':m.pressureNodes(p)},checkpoint=lambda sol,fraction,res:checkpoints.append((fraction,res)))
    assert checkpoints[-1][0]==1. and checkpoints[-1][1]<1e-9
    assert d2['nonlinearUpdate']<1e-9 and d2['thermalResidual']<1e-9 and d2['linearResidual']<1e-9
    assert np.allclose(v,u,rtol=1e-6,atol=1e-9)
    assert np.allclose(T2,T,rtol=1e-6,atol=1e-8)
