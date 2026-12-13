"""Conservative axisymmetric finite volume projection for stepped annuli."""
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu
from .turbulence import SST

class SteppedAnnulus:
    """Exact cylindrical control-volume measures; z/r-aligned sharp shoulders."""
    def __init__(self,a=.00762,b=.0127,step=.01016,length=.0254,z0=.01016,z1=.01524,nr=8,nz=40):
        self.a,self.b,self.step,self.length,self.z0,self.z1=a,b,step,length,z0,z1
        self.nr,self.nz=nr,nz; self.dr=(b-a)/nr; self.dz=length/nz
        rf=np.linspace(a,b,nr+1); zf=np.linspace(0,length,nz+1)
        if min(a,step-a,b-step,z0,z1-z0,length-z1)<=0 or any(min(abs(edges-x))>1e-12 for edges,x in ((rf,step),(zf,z0),(zf,z1))): raise ValueError('Step must align with cell faces')
        self.rf,self.zf=rf,zf
        r,z=np.meshgrid((rf[:-1]+rf[1:])/2,(zf[:-1]+zf[1:])/2,indexing='ij'); fluid=~((r<step)&(z>z0)&(z<z1)); self.mask=fluid
        self.r,self.z=r[fluid],z[fluid]; self.n=len(self.r); ids=np.full(fluid.shape,-1,int); ids[fluid]=np.arange(self.n); self.ids=ids
        self.V=(2*np.pi*r*self.dr*self.dz)[fluid]; self.xyz=np.column_stack((self.z,self.r)); self.distance=np.minimum.reduce([self.b-self.r,self.r-self.a,np.hypot(np.maximum(self.r-step,0),np.maximum(np.maximum(z0-self.z,self.z-z1),0))]); self.distance=np.maximum(self.distance,1e-15)
        O=[];N=[];A=[];D=[];axis=[];sign=[];kind=[];coords=[]
        for i,j in zip(*np.where(fluid)):
            for di,dj,ax,sg in [(0,-1,0,-1),(0,1,0,1),(-1,0,1,-1),(1,0,1,1)]:
                ii,jj=i+di,j+dj; inside=0<=ii<nr and 0<=jj<nz and fluid[ii,jj]
                if inside and sg<0:continue
                faceR=rf[i+(sg>0)] if ax==1 else r[i,j]; faceZ=zf[j+(sg>0)] if ax==0 else z[i,j]
                area=2*np.pi*faceR*(self.dr if ax==0 else self.dz); dist=(self.dz if ax==0 else self.dr)*(1 if inside else .5)
                tag='interior' if inside else ('inlet' if jj<0 else 'outlet' if jj>=nz else 'outer' if ii>=nr else 'heated')
                O.append(ids[i,j]);N.append(ids[ii,jj] if inside else -1);A.append(area);D.append(dist);axis.append(ax);sign.append(sg);kind.append(tag);coords.append((faceZ,faceR))
        self.O=np.array(O);self.N=np.array(N);self.A=np.array(A);self.D=np.array(D);self.axis=np.array(axis);self.sign=np.array(sign);self.kind=np.array(kind);self.coords=np.array(coords)
        self.I=np.flatnonzero(self.N>=0);self.B=np.flatnonzero(self.N<0);self.inlet=np.flatnonzero(self.kind=='inlet');self.outlet=np.flatnonzero(self.kind=='outlet');self.wall=np.flatnonzero((self.kind=='heated')|(self.kind=='outer'));self.hot=np.flatnonzero(self.kind=='heated');self.Oi=self.O[self.I];self.Ni=self.N[self.I]
        self.pressureLU=splu(self.laplacian(np.ones(self.n),self.outlet).tocsc())
    def sumFaces(self,v):
        return np.bincount(self.O,weights=v,minlength=self.n)-np.bincount(self.Ni,weights=v[self.I],minlength=self.n)
    def faceValues(self,x):
        v=x[self.O].copy();v[self.I]=(v[self.I]+x[self.Ni])/2;return v
    def grad(self,x,faces=(),values=0.):
        f=self.faceValues(x);f[faces]=values
        # Subtract constant local value to account for radial face-area difference.
        return np.column_stack([(self.sumFaces(f*self.A*self.sign*(self.axis==i))-x*self.sumFaces(self.A*self.sign*(self.axis==i)))/self.V for i in (0,1)])
    def laplacian(self,diff,faces=()):
        c=self.faceValues(diff)*self.A/self.D; o,n=self.Oi,self.Ni; v=c[self.I]
        diag=np.bincount(o,weights=v,minlength=self.n)+np.bincount(n,weights=v,minlength=self.n)
        if len(faces):diag+=np.bincount(self.O[faces],weights=c[faces],minlength=self.n)
        return diags(diag)+coo_matrix((np.r_[-v,-v],(np.r_[o,n],np.r_[n,o])),shape=(self.n,self.n)).tocsr()
    def transport(self,old,flux,diff,dt,faces,values,source=0.,sink=0.,extra=0.):
        """Implicit conservative upwind/diffusion; source/sink per unit volume."""
        o,n=self.Oi,self.Ni; q=flux[self.I]; qp=np.maximum(q,0); qm=np.minimum(q,0)
        diag=np.bincount(o,weights=qp,minlength=self.n)+np.bincount(n,weights=-qm,minlength=self.n)
        b=self.V*(old/dt+source)+extra
        # Boundary outflow: use interior upwind value; inlet uses prescribed value.
        bc=np.zeros(len(self.O));bc[faces]=values
        q=flux[self.B]; diag+=np.bincount(self.O[self.B],weights=np.maximum(q,0),minlength=self.n)
        b=b+np.bincount(self.O[self.B],weights=-np.minimum(q,0)*bc[self.B],minlength=self.n)
        c=self.faceValues(diff)[faces]*self.A[faces]/self.D[faces]
        b+=np.bincount(self.O[faces],weights=c*bc[faces],minlength=self.n)
        A=self.laplacian(diff,faces)+diags(diag+self.V*(1/dt+sink))+coo_matrix((np.r_[qm,-qp],(np.r_[o,n],np.r_[n,o])),shape=(self.n,self.n)).tocsr()
        return splu(A.tocsc()).solve(b)


class AxisymmetricSolver:
    """Laminar or SST URANS, incremental pressure projection, no swirl."""
    def __init__(self,mesh,mode='laminar',speed=.05,heat=5000.,rho=1000.,mu=.001,conductivity=.6,cp=4180.,T0=293.15):
        if mode not in ('laminar','sst'):raise ValueError('Unknown closure')
        self.m=mesh;self.mode=mode;self.model=SST();self.speed=speed;self.heat=heat;self.rho=rho;self.nu=mu/rho;self.alpha=conductivity/(rho*cp);self.conductivity=conductivity;self.cp=cp;self.T0=T0
        m=mesh; a,b=m.a,m.b; l=np.log(b/a); G=8*self.nu*speed/(a*a+b*b-(b*b-a*a)/l)
        r=m.coords[m.inlet,1]; vel=G/(4*self.nu)*(b*b-r*r-(b*b-a*a)*np.log(b/r)/l)
        self.inletU=vel*(speed*np.pi*(b*b-a*a)/(m.A[m.inlet]@vel));self.Q=float(m.A[m.inlet]@self.inletU)
        self.fixed=np.r_[m.inlet,m.wall];self.uBC=np.r_[self.inletU,np.zeros(len(m.wall))];self.vBC=np.zeros(len(self.fixed));self.kIn,self.wIn=self.model.inlet(speed,.05,.07*2*(b-a));self.kBC=np.r_[np.full(len(m.inlet),self.kIn),np.zeros(len(m.wall))];self.wBC=np.r_[np.full(len(m.inlet),self.wIn),60*self.nu/(.075*m.D[m.wall]**2)]
        self.u=np.zeros((m.n,2)); self.p=np.zeros(m.n);self.T=np.zeros(m.n);self.k=np.full(m.n,self.kIn);self.w=np.full(m.n,self.wIn);self.t=0.;self.flux=np.zeros(len(m.O));self.nut=np.zeros(m.n);self.clips=0;self.energyError=0.;self.cumIn=0.;self.cumOut=0.;self.cumDiff=0.
    def closure(self):
        m=self.m;G=np.zeros((m.n,3,3));G[:,0,:2]=m.grad(self.u[:,0],self.fixed,self.uBC);G[:,1,:2]=m.grad(self.u[:,1],self.fixed,self.vBC);G[:,2,2]=self.u[:,1]/m.r
        c=self.model.coefficients(self.nu,self.k,self.w,m.distance,G,m.grad(self.k,self.fixed,self.kBC),m.grad(self.w,self.fixed,self.wBC))
        return tuple(c[key] for key in ("nut","production","omegaProduction","beta","sigmaK","sigmaOmega","cross"))
    def step(self,dt):
        m=self.m;gradp=m.grad(self.p,m.outlet,0.);nu=self.nu+self.nut;old=self.u.copy();gNu=m.grad(nu); gu=[m.grad(old[:,i],self.fixed,bc) for i,bc in enumerate((self.uBC,self.vBC))]
        # Variable-viscosity transpose-gradient correction; cylindrical hoop term implicit.
        correction=np.column_stack([gNu[:,0]*gu[0][:,i]+gNu[:,1]*gu[1][:,i] for i in (0,1)])
        us=np.column_stack([m.transport(old[:,i],self.flux,nu,dt,self.fixed,bc,source=-gradp[:,i]+correction[:,i],sink=nu/m.r**2 if i==1 else 0.) for i,bc in enumerate((self.uBC,self.vBC))])
        # Rhie-Chow-style face prediction using prior pressure gradient.
        fs=np.zeros(len(m.O))
        for i in (0,1):
            f=m.I[m.axis[m.I]==i];fs[f]=m.A[f]*(m.faceValues(us[:,i]+dt*gradp[:,i])[f]-dt*(self.p[m.N[f]]-self.p[m.O[f]])/m.D[f])
        f=m.outlet;fs[f]=m.A[f]*(us[m.O[f],0]+dt*gradp[m.O[f],0]+dt*self.p[m.O[f]]/m.D[f]);fs[m.inlet]=-m.A[m.inlet]*self.inletU
        dp=m.pressureLU.solve(-m.sumFaces(fs)/dt);self.p+=dp;self.u=us-dt*m.grad(dp,m.outlet,0.)
        f=m.I;fs[f]-=dt*m.A[f]*(dp[m.N[f]]-dp[m.O[f]])/m.D[f];f=m.outlet;fs[f]+=dt*m.A[f]*dp[m.O[f]]/m.D[f];self.flux=fs
        if self.mode=='sst':
            nut,P,wp,beta,sk,sw,cross=self.closure();w=np.maximum(self.w,1e-10)
            k=m.transport(self.k,fs,self.nu+sk*nut,dt,self.fixed,self.kBC,source=P,sink=.09*w)
            omega=m.transport(self.w,fs,self.nu+sw*nut,dt,self.fixed,self.wBC,source=wp+np.maximum(cross,0),sink=beta*w+np.maximum(-cross,0)/w)
            self.clips+=int(np.count_nonzero(k<1e-14)+np.count_nonzero(omega<1e-10));self.k=np.maximum(k,1e-14);self.w=np.maximum(omega,1e-10);self.nut=self.closure()[0]
        thermal=self.alpha+self.nut/.9;extra=np.bincount(m.O[m.hot],weights=self.heat*m.A[m.hot]/(self.rho*self.cp),minlength=m.n)
        self.T=m.transport(self.T,fs,thermal,dt,m.inlet,np.zeros(len(m.inlet)),extra=extra)
        self.t+=dt;out=m.outlet;self.cumOut+=dt*np.sum(np.maximum(fs[out],0)*self.T[m.O[out]])*self.rho*self.cp;self.cumDiff+=dt*np.sum(thermal[m.O[m.inlet]]*m.A[m.inlet]/m.D[m.inlet]*self.T[m.O[m.inlet]])*self.rho*self.cp
        self.energyError=(self.rho*self.cp*(m.V@self.T)+self.cumOut+self.cumDiff-self.heat*m.A[m.hot].sum()*self.t)/(self.heat*m.A[m.hot].sum()*self.t)
    def metrics(self):
        m=self.m;f=m.outlet;out=self.flux[f];hot=m.hot; Tw=self.T[m.O[hot]]+self.heat*m.D[hot]/(self.conductivity+self.rho*self.cp*self.nut[m.O[hot]]/.9)
        return dict(t=self.t,dp=self.rho*np.average(self.p[m.O[m.inlet]],weights=m.A[m.inlet]),outletU=out.sum()/m.A[f].sum(),bulkRise=out@self.T[m.O[f]]/out.sum(),wallMean=np.average(Tw,weights=m.A[hot]),wallMax=Tw.max(),fluidMean=m.V@self.T/m.V.sum(),minimumT=self.T.min(),rmsU=np.sqrt(m.V@np.sum(self.u**2,axis=1)/m.V.sum()),massResidual=np.max(np.abs(m.sumFaces(self.flux)))/self.Q,energyError=self.energyError,nutMax=self.nut.max(),kMean=m.V@self.k/m.V.sum() if self.mode=='sst' else 0.,clips=self.clips,backflow=float(np.minimum(out,0).sum()/self.Q))
