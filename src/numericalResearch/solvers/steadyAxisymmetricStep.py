"""Independent meridional Q2/Q1 steady laminar finite-element reference.

Axisymmetric (r,z) velocities, exact cylindrical weight and hoop stress.
No 3D assembly, azimuthal periodic solver, analytic interior field or time marching.
"""
import numpy as np
from scipy.sparse import coo_matrix,bmat,csr_matrix
from .sparseDirect import equilibratedSolve
from .steadyAnnularEnergy import _basis

class AxisymmetricStep:
    def __init__(self,r,z,a,c,b,z0,z1):
        self.r,self.z=np.asarray(r),np.asarray(z)
        R=np.sort(np.r_[r,(r[:-1]+r[1:])/2]);Z=np.sort(np.r_[z,(z[:-1]+z[1:])/2])
        rr,zz=np.meshgrid(R,Z,indexing='ij');p=np.column_stack((rr.ravel(),zz.ravel()))
        I,J=np.meshgrid(np.arange(len(r)-1),np.arange(len(z)-1),indexing='ij')
        mask=~((r[I]<c-1e-12)&(z[J]>=z0-1e-12)&(z[J+1]<=z1+1e-12))
        I,J=I[mask],J[mask]
        local=np.array([(i,j) for i in range(3) for j in range(3)])
        cells=((2*I[:,None]+local[:,0])*len(Z)+2*J[:,None]+local[:,1])
        used=np.unique(cells);inv=np.full(len(p),-1,int);inv[used]=np.arange(len(used))
        self.points=p[used];self.cells=inv[cells];self.n=len(used);self.I,self.J=I,J
        self.dR=(r[I+1]-r[I])/2;self.dZ=(z[J+1]-z[J])/2
        self.rc=(r[I+1]+r[I])/2;self.zc=(z[J+1]+z[J])/2
        self.N=[];self.G=[];self.H=[];self.W=[];self.X=[];self.P=[]
        x,w=np.polynomial.legendre.leggauss(4)
        self.qrule=list(zip(x,w))
        for s,ws in self.qrule:
            for t,wt in self.qrule:
                N,G,H,xyz,W,P=self.rule(s,t)
                self.N.append(N);self.G.append(G);self.H.append(H);self.W.append(W*ws*wt);self.X.append(xyz);self.P.append(P)
        self.N=np.stack(self.N,1);self.G=np.stack(self.G,1);self.H=np.stack(self.H,1);self.W=np.stack(self.W,1);self.X=np.stack(self.X,1);self.P=np.stack(self.P,1)
        corners=self.cells[:,[0,2,6,8]];pids=np.unique(corners);pmap=np.full(self.n,-1,int);pmap[pids]=np.arange(len(pids))
        self.pc=pmap[corners];self.pids=pids;self.np=len(pids)
        self.rows=np.repeat(self.cells,9,axis=1).ravel();self.cols=np.tile(self.cells,(1,9)).ravel()
        self.pr=np.repeat(self.pc,9,axis=1).ravel();self.uc=np.tile(self.cells,(1,4)).ravel()
        # Exterior faces by exact active cell topology.
        active=set(zip(I,J));faces=[]
        for e,(i,j) in enumerate(zip(I,J)):
            for k,(di,dj) in enumerate(((-1,0),(1,0),(0,-1),(0,1))):
                if (i+di,j+dj) in active:continue
                tag='inlet' if k==2 and j==0 else 'outlet' if k==3 and j==len(z)-2 else 'duct' if k==1 and i==len(r)-2 else 'heated'
                faces.append((e,k,tag))
        self.faces=faces
    def rule(self,s,t):
        A,dA=_basis(s);B,dB=_basis(t);d2=np.array([1.,-2.,1.])
        N=np.broadcast_to(np.outer(A,B).ravel(),(len(self.I),9))
        G=np.stack((np.outer(dA,B).ravel()/self.dR[:,None],np.outer(A,dB).ravel()/self.dZ[:,None]),axis=-1)
        H=np.outer(d2,B).ravel()/self.dR[:,None]**2+np.outer(A,d2).ravel()/self.dZ[:,None]**2
        rr=self.rc+self.dR*s;zz=self.zc+self.dZ*t;X=np.column_stack((rr,zz))
        W=2*np.pi*rr*self.dR*self.dZ;P=np.broadcast_to(np.outer([(1-s)/2,(1+s)/2],[(1-t)/2,(1+t)/2]).ravel(),(len(rr),4))
        return N,G,H,X,W,P
    def faceRules(self):
        for e,k,tag in self.faces:
            for u,w in self.qrule:
                s,t=((-1,u),(1,u),(u,-1),(u,1))[k]
                A,dA=_basis(s);B,dB=_basis(t);N=np.outer(A,B).ravel()
                G=np.stack((np.outer(dA,B).ravel()/self.dR[e],np.outer(A,dB).ravel()/self.dZ[e]),axis=-1)
                rr=self.rc[e]+self.dR[e]*s;zz=self.zc[e]+self.dZ[e]*t
                normal=np.array([(-1,0),(1,0),(0,-1),(0,1)][k])
                da=2*np.pi*rr*(self.dZ[e] if k<2 else self.dR[e])*w
                P=np.outer([(1-s)/2,(1+s)/2],[(1-t)/2,(1+t)/2]).ravel()
                yield self.cells[e],self.pc[e],N,G,P,np.array([rr,zz]),normal*da,tag
    def at(self,v):return np.einsum('eqa,ea...->eq...',self.N,v[self.cells])
    def grad(self,v):return np.einsum('eqai,ea...->eq...i',self.G,v[self.cells])
    def mat(self,a,b):
        v=a.swapaxes(1,2)@(self.W[...,None]*b)
        return coo_matrix((v.ravel(),(self.rows,self.cols)),shape=(self.n,self.n)).tocsr()
    def pmat(self,b):
        v=self.P.swapaxes(1,2)@(self.W[...,None]*b)
        return coo_matrix((v.ravel(),(self.pr,self.uc)),shape=(self.np,self.n)).tocsr()
    def pressureNodes(self,p):
        accum=np.zeros(self.n);cnt=np.zeros(self.n)
        weights=np.array([np.outer([(1-s)/2,(1+s)/2],[(1-t)/2,(1+t)/2]).ravel() for s in [-1,0,1] for t in [-1,0,1]])
        v=p[self.pc]@weights.T;np.add.at(accum,self.cells.ravel(),v.ravel());np.add.at(cnt,self.cells.ravel(),1.)
        return accum/cnt
    def solve(self,*,nu,alpha,rho,cp,k,heat,Tin,inlet,shear,tol=2e-5,maxIterations=100,initial=None,checkpoint=None):
        N,G,W=self.N,self.G,self.W;rr=self.X[...,0];D=[G[...,0]+N/rr[...,None],G[...,1]]
        B=[self.pmat(d) for d in D];base=nu*(self.mat(G[...,0],G[...,0])+self.mat(G[...,1],G[...,1]))
        visc=[[nu*self.mat(G[...,j],G[...,i]) for j in range(2)] for i in range(2)]
        visc[0][0]+=2*nu*self.mat(N/rr[...,None],N/rr[...,None])
        traction=np.zeros((self.n,2));q=np.zeros(self.n);wall=set();inids=set()
        rules=list(self.faceRules())
        for ids,pc,n,g,p,x,A,tag in rules:
            on=ids[abs(n)>1e-12]
            if tag=='inlet':inids.update(on)
            if tag in ('heated','duct'):wall.update(on)
            if tag=='heated':q[ids]+=n*np.linalg.norm(A)*heat/(rho*cp)
            if tag=='outlet':traction[ids,0]+=n*np.linalg.norm(A)*shear(x[0])/rho
        wall=np.array(sorted(wall));inids=np.array(sorted(inids));fix=np.union1d(wall,inids)
        u=np.zeros((self.n,2));u[inids,1]=inlet(self.points[inids,0]);u[wall]=0
        # Pressure in kinematic units; fully developed profile initializes only.
        p=np.zeros(self.np);fixed=np.r_[fix,fix+self.n];bc=u[fix].T.ravel()
        free=np.ones(2*self.n+self.np,bool);free[fixed]=False
        rhs0=np.r_[traction.T.ravel(),np.zeros(self.np)]
        # Damped Newton with exact advective Jacobian. The pressure remains
        # Q1 and the same weak continuity equation is enforced at each step.
        def operator(v, fraction=1.):
            adv=np.einsum('eqai,eqi->eqa',G,self.at(v))
            C=fraction*self.mat(N,adv);M=base+C
            return bmat([[M+visc[0][0],visc[0][1],-B[0].T],[visc[1][0],M+visc[1][1],-B[1].T],[B[0],B[1],csr_matrix((self.np,self.np))]],format='csr')
        sol=np.r_[u.T.ravel(),p];sol[fixed]=bc
        # Residual scaled by the initial free-row residual; physical equations
        # unchanged. A Stokes initial solve avoids a discontinuous velocity guess.
        S=operator(np.zeros_like(u));rhs=rhs0[free]-S[free][:,fixed]@bc
        if initial is None:
            sol[free]=equilibratedSolve(S[free][:,free].tocsc(),rhs)
        del S
        scale=max(np.linalg.norm(rhs),1e-30)
        # Continue the advective term from Stokes to its full physical value.
        # Intermediate problems are only nonlinear initializers, never results.
        fraction=0.;increment=.1;iterations=0;lin=0.;history=[]
        if initial is not None:
            sol=np.r_[initial['velocity'].T.ravel(),initial['pressure'][self.pids]/rho]
            sol[fixed]=bc
            # Solve the full physical problem directly; if Newton fails,
            # return to the same continuation approach.
            fraction=.99;increment=.01
        while fraction<1.-1e-12:
            target=min(1.,fraction+increment);trialSol=sol.copy()
            for it in range(1,maxIterations+1):
                u=trialSol[:2*self.n].reshape(2,self.n).T
                A=operator(u,target);res=(A@trialSol-rhs0)[free];err=np.linalg.norm(res)/scale
                if err<1e-9:break
                grad=self.grad(u)
                J=target*bmat([[self.mat(N,grad[...,i,j,None]*N) for j in range(2)]+[csr_matrix((self.n,self.np))] for i in range(2)]+[[csr_matrix((self.np,self.n)),csr_matrix((self.np,self.n)),csr_matrix((self.np,self.np))]],format='csr')+A
                sub=J[free][:,free].tocsc();delta=equilibratedSolve(sub,-res,krylovTolerance=1e-9)
                lin=np.linalg.norm(sub@delta+res)/max(np.linalg.norm(res),1e-30)
                if not np.isfinite(lin) or lin>1e-9:
                    print('2D Newton linear gate',target,it,err,lin,flush=True);break
                for step in (1.,.5,.25,.125,.0625,.03125,.015625,.0078125):
                    trial=trialSol.copy();trial[free]+=step*delta
                    v=trial[:2*self.n].reshape(2,self.n).T
                    rr0=(operator(v,target)@trial-rhs0)[free]
                    if np.linalg.norm(rr0)<np.linalg.norm(res):trialSol=trial;break
                else:
                    print('2D Newton line search stalled',target,it,err,lin,flush=True);break
                iterations+=1
            if err<1e-9:
                sol=trialSol;fraction=target;history.append((fraction,it,float(err)))
                print("2D continuation",fraction,it,err,flush=True)
                if checkpoint is not None:checkpoint(sol,fraction,err)
                increment=min(.25,increment*1.5)
            else:
                increment*=.5
                print('2D continuation backtrack',fraction,target,it,err,lin,increment,flush=True)
                if increment<1e-6:break
        if fraction<1.-1e-12:
            # Pseudo-transient recovery on the original full-advection residual.
            # Mass regularizes Newton updates only; the final residual is steady.
            mass=self.mat(N,N)
            zero=csr_matrix((self.n,self.n))
            M=bmat([[mass,zero,csr_matrix((self.n,self.np))],
                    [zero,mass,csr_matrix((self.n,self.np))],
                    [csr_matrix((self.np,self.n)),csr_matrix((self.np,self.n)),csr_matrix((self.np,self.np))]],format='csr')[free][:,free]
            dt=.001
            for recovery in range(1,301):
                u=sol[:2*self.n].reshape(2,self.n).T
                A=operator(u);res=(A@sol-rhs0)[free];err=np.linalg.norm(res)/scale
                if err<1e-9:break
                grad=self.grad(u)
                J=bmat([[self.mat(N,grad[...,i,j,None]*N) for j in range(2)]+[csr_matrix((self.n,self.np))] for i in range(2)]+[[csr_matrix((self.np,self.n)),csr_matrix((self.np,self.n)),csr_matrix((self.np,self.np))]],format='csr')+A
                sub=(J[free][:,free]+M/dt).tocsc();delta=equilibratedSolve(sub,-res,krylovTolerance=1e-9)
                lin=np.linalg.norm(sub@delta+res)/max(np.linalg.norm(res),1e-30)
                if not np.isfinite(lin) or lin>1e-9:
                    print('2D recovery linear gate',recovery,err,lin,dt,flush=True)
                    dt=max(1e-6,dt*.2);continue
                trial=sol.copy();trial[free]+=delta
                v=trial[:2*self.n].reshape(2,self.n).T
                new=np.linalg.norm((operator(v)@trial-rhs0)[free])/scale
                if np.isfinite(new) and new<max(2*err,1e-9):
                    sol=trial;iterations+=1;dt=np.clip(dt*err/max(new,1e-15)*1.05,1e-6,1e3)
                else:dt=max(1e-6,dt*.25)
                if recovery%10==0:
                    print('2D pseudo-transient recovery',recovery,err,dt,lin,flush=True)
                    if checkpoint is not None:checkpoint(sol,1.,float(np.linalg.norm((operator(sol[:2*self.n].reshape(2,self.n).T)@sol-rhs0)[free])/scale))
            else:raise RuntimeError(f"2D steady continuation stalled at {fraction:.6f}; full residual {err:.3e}")
            history.append((1.,recovery,float(err)))
        u=sol[:2*self.n].reshape(2,self.n).T;p=sol[2*self.n:]
        err=float(np.linalg.norm((operator(u)@sol-rhs0)[free])/scale)
        if not np.isfinite(err) or err>=1e-9:raise RuntimeError(f'2D final full steady residual {err:.3e}')
        if checkpoint is not None:checkpoint(sol,1.,err)
        uv=self.at(u);adv=np.einsum('eqai,eqi->eqa',G,uv)
        div=np.trace(self.grad(u),axis1=-2,axis2=-1)+uv[...,0]/rr
        lap=self.H+G[...,0]/rr[...,None]
        tau=.5/np.sqrt((uv[...,0]/self.dR[:,None])**2+(uv[...,1]/self.dZ[:,None])**2+9*alpha**2*(self.dR[:,None]**-4+self.dZ[:,None]**-4))
        A=-self.mat(adv,N)+alpha*(self.mat(G[...,0],G[...,0])+self.mat(G[...,1],G[...,1]))+self.mat(tau[...,None]*adv,adv+div[...,None]*N-alpha*lap)
        br=[];bc2=[];bv=[]
        for ids,pc,n,g,pp,x,area,tag in rules:
            if tag in ('inlet','outlet'):
                flux=(n@u[ids])@area;br.extend(np.repeat(ids,9));bc2.extend(np.tile(ids,9));bv.extend((flux*np.outer(n,n)).ravel())
        A+=coo_matrix((bv,(br,bc2)),shape=(self.n,self.n)).tocsr()
        freeT=np.ones(self.n,bool);freeT[inids]=False;T=np.zeros(self.n)
        T[freeT]=equilibratedSolve(A[freeT][:,freeT].tocsc(),q[freeT])
        residual=A@T-q;tr=float(np.linalg.norm(residual[freeT])/np.linalg.norm(q[freeT]))
        if not np.isfinite(tr) or tr>1e-9:raise RuntimeError(f'2D energy residual {tr:.3e}')
        return u,p*rho,T,dict(iterations=iterations,continuationHistory=history,nonlinearUpdate=float(err),linearResidual=float(lin),thermalResidual=tr,inletReactionHeat_W=-float(residual[inids].sum())*rho*cp)
