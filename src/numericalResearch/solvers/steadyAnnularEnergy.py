"""Steady axisymmetric laminar annulus with exact developed momentum solution.

Tensor-product quadratic Galerkin energy with physical axial diffusion.
Constant properties, no buoyancy; analytic momentum is independent of temperature.
"""
import numpy as np
from scipy.sparse import coo_matrix, kron
from scipy.sparse.linalg import spsolve

def gradedRadius(a,b,n,stretch=3.):
    t=np.linspace(0,1,n+1)
    return a+(b-a)*t if stretch==0 else a+(b-a)*(.5+.5*np.tanh(stretch*(2*t-1))/np.tanh(stretch))

def _basis(x):
    return np.array([x*(x-1)/2,1-x*x,x*(x+1)/2]),np.array([x-.5,-2*x,x+.5])

def _matrices(edges,weight,velocity=lambda x:0.):
    n=2*len(edges)-1; coords=np.empty(n);coords[::2]=edges;coords[1::2]=(edges[:-1]+edges[1:])/2
    ix=[]; jy=[]; mass=[]; diffusion=[]; adv=[]; vm=[]; v2m=[]
    for i,(a,b) in enumerate(zip(edges[:-1],edges[1:])):
        h=(b-a)/2;loc=np.arange(2*i,2*i+3);ls=[np.zeros((3,3)) for _ in range(5)]
        for t,w in zip(*np.polynomial.legendre.leggauss(5)):
            N,dN=_basis(t);dN=dN/h;x=(a+b)/2+h*t;W=w*h*weight(x);u=velocity(x)
            for L,V in zip(ls,[np.outer(N,N),np.outer(dN,dN),np.outer(N,dN),u*np.outer(N,N),u*u*np.outer(N,N)]):L+=W*V
        ix.extend(np.repeat(loc,3));jy.extend(np.tile(loc,3))
        for out,L in zip([mass,diffusion,adv,vm,v2m],ls):out.extend(L.ravel())
    return coords,tuple(coo_matrix((v,(ix,jy)),shape=(n,n)).tocsr() for v in [mass,diffusion,adv,vm,v2m])

def solveSteadyAnnularEnergy(a,b,length,speed,rho,mu,k,cp,heat,radialEdges,axialEdges):
    """Return nodal rise and physical flux diagnostics; no time marching."""
    rE=np.asarray(radialEdges);zE=np.asarray(axialEdges)
    if not (0<a<b and min(length,speed,rho,mu,k,cp)>0 and heat>0 and np.all(np.diff(rE)>0) and np.all(np.diff(zE)>0) and np.allclose(rE[[0,-1]],[a,b],atol=1e-12) and np.allclose(zE[[0,-1]],[0,length],atol=1e-12)):
        raise ValueError("Invalid geometry, material, or mesh")
    log=np.log(b/a);G=8*mu*speed/(a*a+b*b-(b*b-a*a)/log)
    def u(r):return G/(4*mu)*(b*b-r*r-(b*b-a*a)*np.log(b/r)/log)
    r,(Mr,Kr,_,Ur,U2r)=_matrices(rE,lambda r:2*np.pi*r,u)
    z,(Mz,Kz,Cz,_,_)=_matrices(zE,lambda z:1.)
    # Galerkin energy in temperature excess; use fine axial spacing near inlet
    # and retain physical axial diffusion. No artificial heat diffusion.
    A=k*(kron(Mz,Kr)+kron(Kz,Mr))+rho*cp*kron(Cz,Ur)
    q=np.zeros(len(r)*len(z));q[::len(r)]=heat*2*np.pi*a*(Mz@np.ones(len(z)))
    free=np.arange(len(r),len(q));T=np.zeros(len(q));T[free]=spsolve(A.tocsr()[free][:,free],q[free]);res=np.linalg.norm((A@T-q)[free])/np.linalg.norm(q[free]);T=T.reshape(len(z),len(r))
    d0=_basis(-1)[1]/((rE[1]-rE[0])/2);gradient=-T[:,:3]@d0
    # Integrate the independently recovered wall gradient, and end heat flow.
    w=Mz@np.ones(len(z));rel=np.sqrt(w@((gradient-heat/k)**2)/length)/(heat/k)
    fluxWeights=Ur@np.ones(len(r));massFlux=fluxWeights.sum();adv=rho*cp*(fluxWeights@T[-1])
    # Dirichlet inlet heat loss from exact algebraic reactions, plus direct
    # physical end derivatives as an independent discretization diagnostic.
    reaction=-(A@T.ravel()-q)[:len(r)].sum()
    areaWeights=Mr@np.ones(len(r))
    dz0=_basis(-1)[1]/((zE[1]-zE[0])/2);dz1=_basis(1)[1]/((zE[-1]-zE[-2])/2)
    cond=k*areaWeights@(dz0@T[:3]-dz1@T[-3:])
    power=heat*2*np.pi*a*length
    m=dict(pressureDrop_Pa=G*length,meanVelocity_m_s=massFlux/(np.pi*(b*b-a*a)),bulkRise_K=adv/(rho*cp*massFlux),peakWallRise_K=T[:,0].max(),wallMeanRise_K=w@T[:,0]/length,gradientRelativeL2=rel,minimumRise_K=T.min(),energyError=abs(adv+cond-power)/power,reactionEnergyError=abs(adv+reaction-power)/power,relativeResidual=res,firstRadial_um=(rE[1]-rE[0])*1e6,firstAxial_um=(zE[1]-zE[0])*1e6)
    return r,z,T,u(r),gradient,m
