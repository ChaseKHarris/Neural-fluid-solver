"""Fully developed screw-invariant 2D3C Taylor-Hood finite elements.

Physical pressure and temperature include affine axial terms. Geometry is a
fixed polygonal section. No inlet-development boundary condition is implied.
All inputs and outputs use SI; assembly nondimensionalizes length and velocity.
"""
from dataclasses import dataclass
from time import perf_counter
import numpy as np
from scipy.sparse import coo_matrix,bmat,csr_matrix,diags
from scipy.sparse.linalg import spsolve, splu
from scipy.spatial import cKDTree
from .turbulence import SST


@dataclass(frozen=True)
class HelicalSection:
    """A positively oriented triangle mesh with named physical wall edges."""
    points: np.ndarray
    cells: np.ndarray
    edges: np.ndarray
    tags: np.ndarray

    def __post_init__(self):
        for name,dtype in (("points",float),("cells",int),("edges",int),("tags",str)):
            object.__setattr__(self,name,np.asarray(getattr(self,name),dtype=dtype))
        if self.points.ndim!=2 or self.points.shape[1]!=2 or self.cells.ndim!=2 or self.cells.shape[1]!=3:
            raise ValueError("Expected planar triangle mesh")
        if self.edges.ndim!=2 or self.edges.shape[1]!=2 or len(self.edges)!=len(self.tags):
            raise ValueError("One tag required per boundary edge")
        if not np.isfinite(self.points).all() or np.any(self.cells<0) or np.any(self.cells>=len(self.points)) or np.any(areas(self.points,self.cells)<=0):
            raise ValueError("Invalid triangle geometry")
        e,c=np.unique(np.sort(self.cells[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0,return_counts=True)
        if np.any(c>2) or not np.array_equal(e[c==1],np.unique(np.sort(self.edges,axis=1),axis=0)) or len(np.unique(self.cells))!=len(self.points):
            raise ValueError("Incomplete or nonmanifold boundary")
        if set(self.tags)!={"pin","wire","duct"}:
            raise ValueError("Expected pin, wire and duct wall patches")

    @classmethod
    def fromMesh(cls,mesh):
        """Extract a transverse section from the existing rotating prism mesh."""
        n=mesh.metrics["sectionNodeCount"]; slabs=mesh.metrics["axialStations"]-1
        cells=mesh.cells.reshape(-1,slabs,6)[:,0,:3]
        edges=[]; tags=[]
        for name in ("pin","wire","duct"):
            for face in mesh.surface(name).facets:
                ids=np.asarray(face)[np.isclose(mesh.points[face,2],0.,rtol=0.,atol=1e-14)]
                if len(ids)==2: edges.append(np.sort(ids));tags.append(name)
        return cls(mesh.points[:n,:2],cells,edges,tags)

    def refine(self):
        """Nested red refinement of the same polygonal geometry."""
        p,t,em=p2nodes(self.points,self.cells)
        a,b,c,d,e,f=t.T
        tri=np.vstack((np.column_stack((a,d,f)),np.column_stack((d,b,e)),np.column_stack((f,e,c)),np.column_stack((d,e,f))))
        ids=np.array([em[tuple(sorted(e))] for e in self.edges])
        ed=np.vstack((np.column_stack((self.edges[:,0],ids)),np.column_stack((ids,self.edges[:,1]))))
        return HelicalSection(p,tri,ed,np.tile(self.tags,2))


def areas(p,t):
    a,b,c=p[t].transpose(1,0,2);u=b-a;v=c-a
    return .5*(u[:,0]*v[:,1]-u[:,1]*v[:,0])


def p2nodes(p,t):
    edges=np.sort(t[:,[[0,1],[1,2],[2,0]]],axis=-1)
    un,inv=np.unique(edges.reshape(-1,2),axis=0,return_inverse=True)
    mid=np.arange(len(p),len(p)+len(un)); em=dict(zip(map(tuple,un),mid))
    return np.vstack((p,p[un].mean(axis=1))),np.column_stack((t,mid[inv].reshape(-1,3))),em


def mat(a,b,w,ia,ib,shape):
    a=a.reshape(*w.shape,a.shape[2],-1); b=b.reshape(*w.shape,b.shape[2],-1)
    local=np.einsum('eq,eqai,eqbi->eab',w,a,b,optimize=True)
    return coo_matrix((local.ravel(),(np.broadcast_to(ia[:,:,None],local.shape).ravel(),np.broadcast_to(ib[:,None,:],local.shape).ravel())),shape=shape).tocsr()


def load(a,w,cells,n):
    local=np.einsum('eq,eqa->ea',w,a); return np.bincount(cells.ravel(),weights=local.ravel(),minlength=n)


def fixedSolve(A,b,ids,vals):
    x=np.zeros(len(b));x[ids]=vals;free=np.ones(len(b),bool);free[ids]=False
    x[free]=spsolve(A[free][:,free].tocsc(),(b-A@x)[free]);return x


def sst(nu,k,w,y,grad,dk,dw):
    """Reuse the same SST-2003m coefficients as the 3D solver."""
    c=SST().coefficients(nu,k,w,y,grad,dk,dw)
    return tuple(c[name] for name in ("nut","production","omegaProduction","beta","sigmaK","sigmaOmega","cross"))


def solveHelical(section,pitch=.0508,meanSpeed=.8,heatFlux=50000.,rho=1000.,nu=1e-6,cp=4180.,conductivity=.6,case='laminar',intensity=.05,referenceTemperature=293.15,tol=2e-5,maxIter=110,initial=None,streamline=.12):
    """Fixed mass flux, no-slip walls, constant pin flux, adiabatic other walls.

    Frozen SST uses inlet-like prescribed k/omega; transported SST is developed
    with no inlet source of turbulence. Velocity/pressure use P2/P1. Temperature
    uses a conservative P1 graph on the P2 subtriangles; turbulence uses a
    positive P1 graph. The pressure gradient is solved from the flux constraint.
    Report nonlinear convergence independently from mesh convergence.
    """
    if case not in ("laminar","prescribed_sst","k_omega_sst"):
        raise ValueError("Unknown closure")
    if min(pitch,meanSpeed,rho,nu,cp,conductivity,tol,maxIter)<=0 or streamline<0 or heatFlux<=0:
        raise ValueError("Invalid physical or numerical settings")
    start=perf_counter();R=np.max(np.linalg.norm(section.points,axis=1));U=meanSpeed;kap=2*np.pi*R/pitch
    x1=section.points/R;t1=section.cells;n1=len(x1);x2,t2,emap=p2nodes(x1,t1);n2=len(x2);nv=3*n2
    a=[.05971587178977,.470142064105115,.470142064105115];b=[.797426985353087,.101286507323456,.101286507323456]
    N=np.array([[1/3]*3,*[a[i:]+a[:i] for i in range(3)],*[b[i:]+b[:i] for i in range(3)]])
    W=areas(x1,t1)[:,None]*np.array([.225]+[.132394152788506]*3+[.125939180544827]*3);E,Q=W.shape
    N1=np.broadcast_to(N,(E,Q,3));N2=np.broadcast_to(np.column_stack((N*(2*N-1),4*N[:,[0,1,2]]*N[:,[1,2,0]])),(E,Q,6))
    gt=np.array([[-1.,-1.],[1.,0.],[0.,1.]]);J=np.einsum('eai,aj->eij',x1[t1],gt)
    G1=np.broadcast_to(np.einsum('aj,eji->eai',gt,np.linalg.inv(J))[:,None],(E,Q,3,2))
    G2=np.concatenate(((4*N1-1)[...,None]*G1,4*(N1[:,:,[0,1,2],None]*G1[:,:,[1,2,0]]+N1[:,:,[1,2,0],None]*G1[:,:,[0,1,2]])),axis=2)
    xy=np.einsum('eqa,eai->eqi',N1,x1[t1]);jxy=np.stack((-xy[...,1],xy[...,0]),axis=-1)
    def helical(G):return np.concatenate((G,(-kap*np.einsum('eqad,eqd->eqa',G,jxy))[...,None]),axis=-1)
    G1=helical(G1);G2=helical(G2);rot=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,0.]])
    D=np.zeros((E,Q,18,3,3));V=np.zeros((E,Q,18,3))
    for i in range(3):
        D[:,:,6*i:6*i+6,i,:]=G2;D[:,:,6*i:6*i+6,:,2]+=kap*N2[...,None]*rot[:,i];V[:,:,6*i:6*i+6,i]=N2
    S=.5*(D+D.swapaxes(-1,-2));div=np.trace(D,axis1=-2,axis2=-1);vc=np.hstack([t2+i*n2 for i in range(3)])
    wall1=np.unique(section.edges);wall2=np.unique(np.r_[wall1,[emap[tuple(sorted(e))] for e in section.edges]])
    fixed=np.r_[np.concatenate([wall2+i*n2 for i in range(3)]),nv];free=np.setdiff1d(np.arange(nv+n1),fixed)
    area=W.sum();mass=load(N2,W,t2,n2);flux=np.r_[np.zeros(2*n2),mass];B=mat(N1,div,W,t1,vc,(n1,nv));M=mat(V,V,W,vc,vc,(nv,nv));Z=csr_matrix((n1,n1));z1=csr_matrix((1,1))
    gd=mat(div,div,W*.025,vc,vc,(nv,nv));h=np.sqrt(W.sum(axis=1))[:,None]
    pinLength=0.;perimeter=0.
    for ed,tag in zip(section.edges,section.tags):
        a,b=x1[ed];delta=b-a;ell=np.linalg.norm(delta);normal=np.array([delta[1],-delta[0]])/ell;perimeter+=ell*R
        if tag!='pin':continue
        for f,w in ((.5*(1-np.sqrt(3/5)),5/18),(.5,4/9),(.5*(1+np.sqrt(3/5)),5/18)):
            q=(1-f)*a+f*b;stretch=np.sqrt(1+(kap*np.array([-q[1],q[0]])@normal)**2)
            ds=w*ell*stretch*R;pinLength+=ds
    dh=4*area*R**2/perimeter;k0=1.5*(U*intensity)**2;w0=np.sqrt(k0)/(.09**.25*.07*dh)
    import shapely as sh
    from shapely.geometry import LineString
    line=sh.union_all([LineString(section.points[e]) for e in section.edges]);dist=sh.distance(sh.points(section.points),line);dist[wall1]=0
    k=k0*np.clip(dist/.0002,0,1)**2;omega=np.full(n1,w0);k[wall1]=0.
    internal=np.setdiff1d(np.arange(n1),wall1);omegaWall=60*nu/(.075*cKDTree(section.points[internal]).query(section.points[wall1])[0]**2)
    if case=='k_omega_sst':omega[wall1]=omegaWall
    u=np.zeros(nv);u[2*n2:]=1;u[fixed[fixed<nv]]=0;u*=area/(flux@u);p=np.zeros(n1);force=0.;history=[]
    if initial is not None:
        from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator
        def interp(points,values,target):
            v=LinearNDInterpolator(points,values)(target);bad=~np.isfinite(v).all(axis=1) if v.ndim>1 else ~np.isfinite(v);v[bad]=NearestNDInterpolator(points,values)(target[bad]);return v
        u=interp(initial["velocityPoints"],initial["velocity"],x2*R).T.ravel()/U;u[fixed[fixed<nv]]=0.;u*=area/(flux@u)
        if case=="k_omega_sst":
            k=interp(initial["points"],initial["k"],section.points);omega=interp(initial["points"],initial["omega"],section.points);k[wall1]=0.;omega[wall1]=omegaWall
    startup=16 if initial is None else 3
    def fields(u):return np.einsum('eqai,ea->eqi',V,u[vc]),np.einsum('eqaij,ea->eqij',D,u[vc])
    def at(a):return np.einsum('eqa,ea->eq',N1,a[t1])
    def grad(a):return np.einsum('eqad,ea->eqd',G1,a[t1])/R
    def coeff(u):
        if case=='laminar':return (np.zeros_like(W),)*7
        _,du=fields(u);return sst(nu,at(k),at(omega),at(dist),du*U/R,grad(k),grad(omega))
    def scalar(v,diff,sink,source,old,ids,vals,rate):
        adv=np.einsum('eqad,eqd->eqa',G1,v);C=mat(N1,adv,W,t1,t1,(n1,n1));A=.5*(C-C.T)+mat(G1,G1,W*diff,t1,t1,(n1,n1))
        off=A-diags(A.diagonal());pos=off.maximum(off.T).maximum(0);A=A+diags(np.asarray(pos.sum(axis=1)).ravel())-pos
        lump=load(N1,W*(sink+rate),t1,n1);b=load(N1,W*source,t1,n1)+rate*load(N1,W,t1,n1)*old
        return fixedSolve(A+diags(lump),b,ids,vals)
    for it in range(maxIter):
        v,du=fields(u);c=coeff(u);viscosity=(nu+c[0])/(U*R)
        adv=np.einsum('eqaij,eqj->eqai',D,v);C=mat(V,adv,W,vc,vc,(nv,nv));C=.5*(C-C.T)
        tau=streamline*h/np.maximum(np.linalg.norm(v,axis=-1),.1)
        A=mat(S,S,W*2*viscosity,vc,vc,(nv,nv))+C+gd+mat(adv,adv,W*tau,vc,vc,(nv,nv))
        # Newton derivative of skew convection and streamline diffusion.
        advU=np.einsum('eqij,eqaj->eqai',du,V)
        left=np.einsum('eqaij,eqi->eqaj',D,v)
        extra=.5*(mat(V,advU,W,vc,vc,(nv,nv))-mat(left,V,W,vc,vc,(nv,nv)))
        accel=np.einsum('eqij,eqj->eqi',du,v)
        leftS=np.einsum('eqaij,eqi->eqaj',D,accel)
        extra+=mat(leftS,V,W*tau,vc,vc,(nv,nv))+mat(adv,advU,W*tau,vc,vc,(nv,nv))
        speed2=np.sum(v*v,axis=-1);deriv=-tau*np.where(speed2>.01,1/np.maximum(speed2,.01),0.)
        extra+=mat(np.einsum('eqai,eqi->eqa',adv,accel),np.einsum('eqai,eqi->eqa',V,v),W*deriv,vc,vc,(nv,nv))
        rate=1/(.05*1.4**it) if it<startup else 0.
        J=A+extra+rate*M
        K=bmat([[J,-B.T],[B,Z]],format='csr')
        rhs=np.column_stack((np.r_[extra@u+rate*(M@u),np.zeros(n1)],np.r_[flux,np.zeros(n1)]));sol=np.zeros_like(rhs);sol[free]=splu(K[free][:,free].tocsc(),permc_spec="COLAMD",diag_pivot_thresh=.01).solve(rhs[free]);fn=(area-flux@sol[:nv,0])/(flux@sol[:nv,1]);un=sol[:nv,0]+fn*sol[:nv,1];pn=sol[nv:,0]+fn*sol[nv:,1]
        err=np.linalg.norm(un-u)/max(np.linalg.norm(un),1e-15);relax=.65 if it<startup else .85
        u=(1-relax)*u+relax*un;p=(1-relax)*p+relax*pn;force=(1-relax)*force+relax*fn
        if case=='k_omega_sst':
            v,_=fields(u);nut,P,op,beta,sk,sw,cross=coeff(u);ww=np.maximum(at(omega),1e-10);scale=R/U
            kn=scalar(v,(nu+sk*nut)/(U*R),.09*ww*scale,P*scale,k,wall1,np.zeros(len(wall1)),rate)
            wn=scalar(v,(nu+sw*nut)/(U*R),(beta*ww+np.maximum(-cross,0)/ww)*scale,(op+np.maximum(cross,0))*scale,omega,wall1,omegaWall,rate)
            kn=np.maximum(kn,0);wn=np.maximum(wn,1e-10)
            err=max(err,np.linalg.norm(kn-k)/max(np.linalg.norm(kn),np.linalg.norm(k),k0*np.sqrt(n1)*1e-4),np.linalg.norm(wn-omega)/max(np.linalg.norm(wn),1e-15));k=.6*k+.4*kn;omega=.6*omega+.4*wn
        history.append(float(err))
        if it%10==0:print(f"{case}: iteration {it+1}, update {err:.4g}, time {perf_counter()-start:.2f}s",flush=True)
        if it>=startup and err<tol:break
    v,du=fields(u);c=coeff(u);diff=(conductivity/(rho*cp)+c[0]/.9)/(U*R)
    # Temperature is P1 on the four-subtriangle grid of the P2 velocity nodes.
    # Project the skew edge flux onto a conservative graph before upwinding.
    a,b,c2,d,e,f=t2.T
    tc=np.vstack((np.column_stack((a,d,f)),np.column_stack((d,b,e)),np.column_stack((f,e,c2)),np.column_stack((d,e,f))))
    Nt0=np.array([[2/3,1/6,1/6],[1/6,2/3,1/6],[1/6,1/6,2/3]])
    Wt=areas(x2,tc)[:,None]*np.ones((1,3))/3
    Nt=np.broadcast_to(Nt0,(*Wt.shape,3))
    Jt=np.einsum('eai,aj->eij',x2[tc],gt)
    Gt=np.broadcast_to(np.einsum('aj,eji->eai',gt,np.linalg.inv(Jt))[:,None],(*Wt.shape,3,2))
    xt=np.einsum('eqa,eai->eqi',Nt,x2[tc]);jt=np.stack((-xt[...,1],xt[...,0]),axis=-1)
    Gt=np.concatenate((Gt,(-kap*np.einsum('eqad,eqd->eqa',Gt,jt))[...,None]),axis=-1)
    velNodes=u.reshape(3,n2).T*U;vt=np.einsum('eqa,eai->eqi',Nt,velNodes[tc]/U)
    fluxScale=area/np.sum(Wt*vt[...,2]);vt[...,2]*=fluxScale
    difft=np.broadcast_to(np.tile(np.sum(W*diff,axis=1)/W.sum(axis=1),4)[:,None],Wt.shape)
    adv=np.einsum('eqad,eqd->eqa',Gt,vt);C=mat(Nt,adv,Wt,tc,tc,(n2,n2))
    F=(C-C.T).tocsr();F.eliminate_zeros()
    Df=mat(Gt,Gt,Wt*difft,tc,tc,(n2,n2));weight=(abs(F)+abs(Df)).tocsr();weight=weight-diags(weight.diagonal());weight=.5*(weight+weight.T);weight.eliminate_zeros()
    lap=diags(np.asarray(weight.sum(axis=1)).ravel())-weight
    pot=fixedSolve(lap,-np.asarray(F.sum(axis=1)).ravel(),np.array([0]),np.array([0.]))
    wc=weight.tocoo();correction=coo_matrix((wc.data*(pot[wc.row]-pot[wc.col]),(wc.row,wc.col)),shape=F.shape).tocsr();Fnew=(F+correction).tocsr()
    conv=Fnew.minimum(0.)+diags(np.asarray(Fnew.maximum(0.).sum(axis=1)).ravel())
    off=Df-diags(Df.diagonal());pos=off.maximum(off.T).maximum(0);A=Df+diags(np.asarray(pos.sum(axis=1)).ravel())-pos+conv
    heat=np.zeros(n2)
    for ed,tag in zip(section.edges,section.tags):
        if tag!='pin':continue
        m=emap[tuple(sorted(ed))]
        for edge in (np.array([ed[0],m]),np.array([m,ed[1]])):
            a,b=x2[edge];delta=b-a;ell=np.linalg.norm(delta);normal=np.array([delta[1],-delta[0]])/ell
            for f in ((1-1/np.sqrt(3))/2,(1+1/np.sqrt(3))/2):
                shape=np.array([1-f,f]);q=shape@np.array([a,b]);stretch=np.sqrt(1+(kap*np.array([-q[1],q[0]])@normal)**2)
                heat[edge]+=shape*.5*ell*stretch*R*heatFlux/(rho*cp*U*R)
    g=heat.sum()/area;rhs=heat-load(Nt,Wt*g*vt[...,2],tc,n2)-load(Gt[...,2],Wt*g*difft,tc,n2)
    ft=load(Nt,Wt*vt[...,2],tc,n2);fT=csr_matrix(ft[:,None]);thermal=spsolve(bmat([[A,fT],[fT.T,z1]],format='csc'),np.r_[rhs,0.]);theta=thermal[:-1]
    bulk=g*pitch/R;wall=section.edges[section.tags=='pin'];wallIds=np.unique(np.r_[wall.ravel(),[emap[tuple(sorted(e))] for e in wall]])
    dRMS=np.sqrt(np.sum(W*np.trace(du,axis1=-2,axis2=-1)**2)/area)*U/R
    qa=areas(section.points,t1);a,b,c0=section.points[t1].transpose(1,0,2);quality=4*np.sqrt(3)*qa/np.sum((b-a)**2+(c0-a)**2+(c0-b)**2,axis=1)
    row=dict(case=case,triangles=len(t1),velocityNodes=n2,pressureNodes=n1,minQuality=float(quality.min()),iterations=it+1,converged=bool(err<tol),relativeUpdate=float(err),divergenceRMS=float(dRMS),pressureDropPa=float(force*rho*U**2*pitch/R),bulkRiseK=float(bulk),maxPinTemperatureK=float(referenceTemperature+bulk+theta[wallIds].max()),maxPinExcessK=float(theta[wallIds].max()),maxSpeed=float(np.linalg.norm(velNodes,axis=1).max()),maxCrossflow=float(np.linalg.norm(velNodes[:,:2],axis=1).max()),meanEddyViscosityRatio=float(np.sum(W*c[0])/area/nu),massFlowKgS=float(rho*U*area*R**2),heatInputW=float(heatFlux*pinLength*pitch),fluxRelativeError=float(abs(flux@u-area)/area),heatBalanceRelativeError=float(abs(rho*U*area*R**2*cp*bulk-heatFlux*pinLength*pitch)/(heatFlux*pinLength*pitch)),thermalAlgebraicResidual=float(np.linalg.norm(A@theta+ft*thermal[-1]-rhs)/max(np.linalg.norm(rhs),1e-30)),thermalCompatibility=float(abs(thermal[-1])*area/max(abs(heat.sum()),1e-30)),thermalFluxScale=float(fluxScale),thermalFluxCorrection=float(np.linalg.norm(correction.data)/max(np.linalg.norm(F.data),1e-30)),hydraulicDiameter=float(dh),elapsedSeconds=perf_counter()-start)
    return row,dict(points=section.points,cells=t1,velocityPoints=x2*R,velocityCells=t2,thermalCells=tc,velocity=velNodes,pressure=p*rho*U**2,temperature=referenceTemperature+bulk+theta,k=k,omega=omega,history=np.asarray(history),wallEdges=section.edges,wallTags=section.tags)
