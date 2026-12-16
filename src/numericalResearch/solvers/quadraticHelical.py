"""Research-only steady screw-invariant mixed Q8/Q4 and T6/P1 FEM.

Curved isoparametric transverse geometry, exact rigid screw derivatives,
fixed flux momentum/pressure Newton solve, quadratic thermal weak form.
No developing inlet/outlet or independent axial degrees of freedom.
"""
from time import perf_counter
import numpy as np
from scipy.sparse import csr_matrix,bmat,diags
from scipy.sparse.linalg import splu,spsolve
from scipy.spatial import cKDTree
from .helical import mat,load,fixedSolve,p2nodes,sst
from ..meshing.quadraticBasis import q8Basis,t6Basis,derivative,certifyQ8,certifyT6

def legacySection(section):
    p,t,emap=p2nodes(section.points,section.cells)
    return dict(points=p,quads=np.empty((0,8),int),tri=t,
                edges=np.column_stack((section.edges,[emap[tuple(sorted(e))] for e in section.edges])),tags=section.tags)

def q4(r,s):return .25*np.array([(1-r)*(1-s),(1+r)*(1-s),(1+r)*(1+s),(1-r)*(1+s)])
def p1(r,s):return np.array([1-r-s,r,s])

def quadrature(section,R):
    p=section["points"]/R;q=section["quads"];t=section["tri"]
    if len(q) and np.min(certifyQ8(p,q))<=0 or len(t) and np.min(certifyT6(p,t))<=0:raise ValueError("Nonpositive curved Jacobian")
    x,w=np.polynomial.legendre.leggauss(3)
    rq=np.array([(a,b) for a in x for b in x]);wq=np.outer(w,w).ravel()
    a=[.05971587178977,.470142064105115,.470142064105115];b=[.797426985353087,.101286507323456,.101286507323456]
    n=np.array([[1/3]*3,*[a[i:]+a[:i] for i in range(3)],*[b[i:]+b[:i] for i in range(3)]])
    rt=np.vstack([n[:,1:],[[1/3,1/3]]*2]);wt=np.r_[.225,[.132394152788506]*3,[.125939180544827]*3,0.,0.]/2
    corners=np.unique(np.r_[q[:,:4].ravel(),t[:,:3].ravel()]);ids=np.full(len(p),-1,int);ids[corners]=np.arange(len(corners))
    cells=[];pc=[];N=[];NP=[];G=[];GP=[];W=[];XY=[]
    for c,fn,fp,r,w in ((q,q8Basis,q4,rq,wq),(t,t6Basis,p1,rt,wt)):
        if not len(c):continue
        n0=len(c[0]);np0=4 if n0==8 else 3
        f=np.array([fn(*v) for v in r]);df=np.array([derivative(fn,*v) for v in r])
        f1=np.array([fp(*v) for v in r]);df1=np.array([derivative(fp,*v) for v in r])
        J=np.einsum("eai,qaj->eqij",p[c],df);D=np.linalg.det(J);inv=np.linalg.inv(J)
        if D.min()<=0:raise ValueError("Inverted sampled geometry")
        g=np.einsum("qaj,eqji->eqai",df,inv);g1=np.einsum("qaj,eqji->eqai",df1,inv)
        cells.append(np.pad(c,((0,0),(0,8-n0)),mode="edge"));pc.append(np.pad(ids[c[:,:np0]],((0,0),(0,4-np0)),mode="edge"))
        N.append(np.broadcast_to(np.pad(f,((0,0),(0,8-n0))),(len(c),9,8)))
        NP.append(np.broadcast_to(np.pad(f1,((0,0),(0,4-np0))),(len(c),9,4)))
        G.append(np.pad(g,((0,0),(0,0),(0,8-n0),(0,0))));GP.append(np.pad(g1,((0,0),(0,0),(0,4-np0),(0,0))))
        W.append(D*w);XY.append(np.einsum("qa,eai->eqi",f,p[c]))
    return (*map(np.concatenate,(cells,pc,N,NP,G,GP,W,XY)),corners)

def solveQuadraticHelical(section,pitch,length,meanSpeed,heatFlux,*,case="laminar",rho=1000.,nu=1e-6,cp=4180.,conductivity=.6,tol=2e-4,maxIter=90,streamline=.12,initial=None,quiet=False,robust=False):
    start=perf_counter()
    if case not in ("laminar","prescribed_sst","k_omega_sst"):raise ValueError("Unknown closure")
    p=section["points"];R=np.max(np.linalg.norm(p,axis=1));U=meanSpeed;kap=2*np.pi*R/pitch
    t2,t1,N2,N1,G2,G1,W,xy,corners=quadrature(section,R);n2=len(p);n1=len(corners);nv=3*n2;E,Q=W.shape
    jxy=np.stack((-xy[...,1],xy[...,0]),axis=-1)
    def helical(G):return np.concatenate((G,(-kap*np.einsum("eqad,eqd->eqa",G,jxy))[...,None]),axis=-1)
    G1=helical(G1);G2=helical(G2);rot=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,0.]])
    D=np.zeros((E,Q,24,3,3));V=np.zeros((E,Q,24,3))
    for i in range(3):
        D[:,:,8*i:8*i+8,i,:]=G2;D[:,:,8*i:8*i+8,:,2]+=kap*N2[...,None]*rot[:,i];V[:,:,8*i:8*i+8,i]=N2
    S=.5*(D+D.swapaxes(-1,-2));div=np.trace(D,axis1=-2,axis2=-1);vc=np.hstack([t2+i*n2 for i in range(3)])
    edges=section["edges"];tags=section["tags"];wall2=np.unique(edges);wall1=np.flatnonzero(np.isin(corners,np.unique(edges[:,:2])))
    fixed=np.r_[np.concatenate([wall2+i*n2 for i in range(3)]),nv];free=np.setdiff1d(np.arange(nv+n1),fixed)
    area=W.sum();mass=load(N2,W,t2,n2);flux=np.r_[np.zeros(2*n2),mass]
    B=mat(N1,div,W,t1,vc,(n1,nv));M=mat(V,V,W,vc,vc,(nv,nv));Z=csr_matrix((n1,n1));z1=csr_matrix((1,1))
    gd=mat(div,div,W*.025,vc,vc,(nv,nv));h=np.sqrt(W.sum(axis=1))[:,None]
    heat=np.zeros(n2);perimeter=0.;pinLength=0.
    gx,gw=np.polynomial.legendre.leggauss(5)
    for edge,tag in zip(edges,tags):
        x=p[edge]/R
        for t,w in zip(gx,gw):
            N=np.array([.5*t*(t-1),.5*t*(t+1),1-t*t]);G=np.array([t-.5,t+.5,-2*t])
            q=N@x;d=G@x;arc=np.linalg.norm(d);perimeter+=w*arc*R
            if tag!="pin":continue
            ds=w*R*np.sqrt(arc*arc+(kap*np.dot(q,d))**2);pinLength+=ds;heat[edge]+=N*ds*heatFlux/(rho*cp*U*R)
    xp=p[corners];a=p[edges[:,0]];b=p[edges[:,1]];delta=b-a
    d=xp[:,None]-a;f=np.clip(np.einsum("nei,ei->ne",d,delta)/np.sum(delta**2,axis=1),0,1)
    dist=np.linalg.norm(d-f[...,None]*delta,axis=2).min(axis=1);dist[wall1]=0.
    dh=4*area*R**2/perimeter;k0=1.5*(U*.05)**2;w0=np.sqrt(k0)/(.09**.25*.07*dh)
    k=k0*np.clip(dist/.0002,0,1)**2;omega=np.full(n1,w0);k[wall1]=0.
    internal=np.setdiff1d(np.arange(n1),wall1);omegaWall=60*nu/(.075*cKDTree(xp[internal]).query(xp[wall1])[0]**2)
    if case=="k_omega_sst":omega[wall1]=omegaWall
    u=np.zeros(nv);u[2*n2:]=1;u[fixed[fixed<nv]]=0;u*=area/(flux@u);force=0.;history=[]
    if initial is not None:
        from scipy.interpolate import LinearNDInterpolator,NearestNDInterpolator
        def interp(x,v,y):
            q=LinearNDInterpolator(x,v)(y);bad=~np.isfinite(q).all(axis=1) if q.ndim>1 else ~np.isfinite(q);q[bad]=NearestNDInterpolator(x,v)(y[bad]);return q
        u=interp(initial["points"],initial["velocity"],p).T.ravel()/U;u[fixed[fixed<nv]]=0.;u*=area/(flux@u)
    startup=(30 if initial is None else 18) if robust else (16 if initial is None else 3)
    def fields(u):return np.einsum("eqai,ea->eqi",V,u[vc]),np.einsum("eqaij,ea->eqij",D,u[vc])
    def at(a):return np.einsum("eqa,ea->eq",N1,a[t1])
    def grad(a):return np.einsum("eqad,ea->eqd",G1,a[t1])/R
    def coeff(u):
        if case=="laminar":return (np.zeros_like(W),)*7
        _,du=fields(u);return sst(nu,at(k),at(omega),at(dist),du*U/R,grad(k),grad(omega))
    def scalar(v,diff,sink,source,old,ids,vals,rate):
        adv=np.einsum("eqad,eqd->eqa",G1,v);C=mat(N1,adv,W,t1,t1,(n1,n1));A=.5*(C-C.T)+mat(G1,G1,W*diff,t1,t1,(n1,n1))
        off=A-diags(A.diagonal());pos=off.maximum(off.T).maximum(0);A=A+diags(np.asarray(pos.sum(axis=1)).ravel())-pos
        lump=load(N1,W*(sink+rate),t1,n1);b=load(N1,W*source,t1,n1)+rate*load(N1,W,t1,n1)*old
        return fixedSolve(A+diags(lump),b,ids,vals)
    for it in range(maxIter):
        v,du=fields(u);c=coeff(u);viscosity=(nu+c[0])/(U*R)
        adv=np.einsum("eqaij,eqj->eqai",D,v);C=mat(V,adv,W,vc,vc,(nv,nv));C=.5*(C-C.T)
        tau=streamline*h/np.maximum(np.linalg.norm(v,axis=-1),.1)
        A=mat(S,S,W*2*viscosity,vc,vc,(nv,nv))+C+gd+mat(adv,adv,W*tau,vc,vc,(nv,nv))
        advU=np.einsum("eqij,eqaj->eqai",du,V);left=np.einsum("eqaij,eqi->eqaj",D,v)
        extra=.5*(mat(V,advU,W,vc,vc,(nv,nv))-mat(left,V,W,vc,vc,(nv,nv)))
        accel=np.einsum("eqij,eqj->eqi",du,v);leftS=np.einsum("eqaij,eqi->eqaj",D,accel)
        extra+=mat(leftS,V,W*tau,vc,vc,(nv,nv))+mat(adv,advU,W*tau,vc,vc,(nv,nv))
        speed2=np.sum(v*v,axis=-1);deriv=-tau*np.where(speed2>.01,1/np.maximum(speed2,.01),0.)
        extra+=mat(np.einsum("eqai,eqi->eqa",adv,accel),np.einsum("eqai,eqi->eqa",V,v),W*deriv,vc,vc,(nv,nv))
        rate=(20*(.78**it) if robust else 1/(.05*1.4**it)) if it<startup else 0.
        J=A+extra+rate*M;K=bmat([[J,-B.T],[B,Z]],format="csr")
        rhs=np.column_stack((np.r_[extra@u+rate*(M@u),np.zeros(n1)],np.r_[flux,np.zeros(n1)]))
        sol=np.zeros_like(rhs);sol[free]=splu(K[free][:,free].tocsc(),permc_spec="COLAMD",diag_pivot_thresh=.01).solve(rhs[free])
        fn=(area-flux@sol[:nv,0])/(flux@sol[:nv,1]);un=sol[:nv,0]+fn*sol[:nv,1]
        err=np.linalg.norm(un-u)/max(np.linalg.norm(un),1e-15);relax=(.5 if it<startup else .65) if robust else (.65 if it<startup else .85)
        u=(1-relax)*u+relax*un;force=(1-relax)*force+relax*fn
        if case=="k_omega_sst":
            v,_=fields(u);nut,P,op,beta,sk,sw,cross=coeff(u);ww=np.maximum(at(omega),1e-10);scale=R/U
            kn=scalar(v,(nu+sk*nut)/(U*R),.09*ww*scale,P*scale,k,wall1,np.zeros(len(wall1)),rate)
            wn=scalar(v,(nu+sw*nut)/(U*R),(beta*ww+np.maximum(-cross,0)/ww)*scale,(op+np.maximum(cross,0))*scale,omega,wall1,omegaWall,rate)
            kn=np.maximum(kn,0);wn=np.maximum(wn,1e-10)
            err=max(err,np.linalg.norm(kn-k)/max(np.linalg.norm(kn),np.linalg.norm(k),k0*np.sqrt(n1)*1e-4),np.linalg.norm(wn-omega)/max(np.linalg.norm(wn),1e-15));k=.6*k+.4*kn;omega=.6*omega+.4*wn
        history.append(float(err))
        if not quiet and (it%10==0 or err<tol):print(case,it+1,float(err),round(perf_counter()-start,2),flush=True)
        if it>=startup and err<tol:break
    # Quadratic weak thermal form, conservative skew advection projected to
    # annihilate constants; flux constraint gives zero bulk cross-section mean.
    v,du=fields(u);nut=coeff(u)[0];diff=(conductivity/(rho*cp)+nut/.9)/(U*R)
    adv=np.einsum("eqad,eqd->eqa",G2,v);C=mat(N2,adv,W,t2,t2,(n2,n2));C=.5*(C-C.T)
    # Graph Laplacian edge-flux correction retains skew and zero row sum.
    F=C-C.T;weight=abs(F)+abs(mat(G2,G2,W*diff,t2,t2,(n2,n2)));weight=weight-diags(weight.diagonal());weight=.5*(weight+weight.T)
    lap=diags(np.asarray(weight.sum(axis=1)).ravel())-weight
    pot=fixedSolve(lap,-np.asarray(F.sum(axis=1)).ravel(),np.array([0]),np.array([0.]))
    wc=weight.tocoo();cor=csr_matrix((wc.data*(pot[wc.row]-pot[wc.col]),(wc.row,wc.col)),shape=F.shape)
    tau=.12*h/np.maximum(np.linalg.norm(v,axis=-1),.1)
    A=(F+cor)*.5+mat(G2,G2,W*diff,t2,t2,(n2,n2))+mat(adv,adv,W*tau,t2,t2,(n2,n2))
    g=heat.sum()/area;ft=load(N2,W*v[...,2],t2,n2);rhs=heat-g*ft-load(G2[...,2],W*g*diff,t2,n2)-load(adv,W*tau*g*v[...,2],t2,n2)
    fT=csr_matrix(ft[:,None]);sol=spsolve(bmat([[A,fT],[fT.T,z1]],format="csc"),np.r_[rhs,0.]);theta=sol[:-1];bulk=g*length/R
    vel=u.reshape(3,n2).T*U;wall=np.unique(edges[tags=="pin"]);divr=np.sqrt(np.sum(W*np.trace(du,axis1=-2,axis2=-1)**2)/area)*U/R
    row=dict(case=case,quads=len(section["quads"]),triangles=len(section["tri"]),velocityNodes=n2,pressureNodes=n1,iterations=it+1,converged=bool(err<tol),relativeUpdate=float(err),pressureDropPa=float(force*rho*U**2*length/R),bulkRiseK=float(bulk),maxPinTemperatureK=float(293.15+bulk+theta[wall].max()),maxPinExcessK=float(theta[wall].max()),meanPinExcessK=float(theta[wall].mean()),maxCrossflow=float(np.linalg.norm(vel[:,:2],axis=1).max()),maxSpeed=float(np.linalg.norm(vel,axis=1).max()),massFlowKgS=float(rho*U*area*R**2),heatInputW=float(heatFlux*pinLength*length),fluxRelativeError=float(abs(flux@u-area)/area),thermalAlgebraicResidual=float(np.linalg.norm(A@theta+ft*sol[-1]-rhs)/max(np.linalg.norm(rhs),1e-30)),heatBalanceRelativeError=float(abs(heat.sum()-g*ft.sum())/heat.sum()),divergenceRMS=float(divr),elapsedSeconds=perf_counter()-start)
    return row,dict(points=p,velocity=vel,temperature=293.15+bulk+theta,theta=theta,history=np.asarray(history),k=k,omega=omega)

def graphThermalLaminar(section,velocity,pitch,length,meanSpeed,heatFlux,rho=1000.,cp=4180.,conductivity=.6):
    """Historical positive P1 thermal graph on subtriangles of mixed elements.

    Q8 gets a thermal-only center evaluated from the Q8 field; T6 gets
    the same four subdivisions as the original helical solver. This is a
    separate low-order thermal baseline, not a quadratic thermal result.
    """
    start=perf_counter();p=section["points"];R=np.max(np.linalg.norm(p,axis=1));U=meanSpeed;kap=2*np.pi*R/pitch
    q=section["quads"];t=section["tri"];a,b,c,d,e,f=t.T
    tc=np.vstack((np.column_stack((a,d,f)),np.column_stack((d,b,e)),np.column_stack((f,e,c)),np.column_stack((d,e,f))))
    x=p/R;xv=np.asarray(velocity)/U
    if len(q):
        center=np.arange(len(p),len(p)+len(q));x=np.vstack((x,np.einsum("a,eai->ei",q8Basis(0.,0.),x[q])));xv=np.vstack((xv,np.einsum("a,eai->ei",q8Basis(0.,0.),xv[q])))
        ring=q[:,[0,4,1,5,2,6,3,7]];tc=np.vstack((tc,np.column_stack((ring.ravel(),np.roll(ring,-1,axis=1).ravel(),np.repeat(center,8)))))
    n=len(x);gt=np.array([[-1.,-1.],[1.,0.],[0.,1.]])
    J=np.einsum("eai,aj->eij",x[tc],gt);det=np.linalg.det(J)
    if np.any(det<=0):raise ValueError("Inverted thermal subtriangle")
    W=np.broadcast_to(det[:,None]/6,(len(tc),3));Nt=np.broadcast_to(np.array([[2/3,1/6,1/6],[1/6,2/3,1/6],[1/6,1/6,2/3]]),(*W.shape,3))
    Gt=np.broadcast_to(np.einsum("aj,eji->eai",gt,np.linalg.inv(J))[:,None],(*W.shape,3,2))
    xt=np.einsum("eqa,eai->eqi",Nt,x[tc]);jt=np.stack((-xt[...,1],xt[...,0]),axis=-1);Gt=np.concatenate((Gt,(-kap*np.einsum("eqad,eqd->eqa",Gt,jt))[...,None]),axis=-1)
    vt=np.einsum("eqa,eai->eqi",Nt,xv[tc]);area=quadrature(section,R)[6].sum();scale=area/np.sum(W*vt[...,2]);vt[...,2]*=scale
    diff=conductivity/(rho*cp*U*R);adv=np.einsum("eqad,eqd->eqa",Gt,vt);C=mat(Nt,adv,W,tc,tc,(n,n));F=C-C.T;Df=mat(Gt,Gt,W*diff,tc,tc,(n,n))
    weight=abs(F)+abs(Df);weight=weight-diags(weight.diagonal());weight=.5*(weight+weight.T);lap=diags(np.asarray(weight.sum(axis=1)).ravel())-weight
    pot=fixedSolve(lap,-np.asarray(F.sum(axis=1)).ravel(),np.array([0]),np.array([0.]))
    wc=weight.tocoo();cor=csr_matrix((wc.data*(pot[wc.row]-pot[wc.col]),(wc.row,wc.col)),shape=F.shape);F=F+cor
    conv=F.minimum(0.)+diags(np.asarray(F.maximum(0.).sum(axis=1)).ravel());off=Df-diags(Df.diagonal());pos=off.maximum(off.T).maximum(0)
    A=Df+diags(np.asarray(pos.sum(axis=1)).ravel())-pos+conv
    heat=np.zeros(n)
    for edge in section["edges"][section["tags"]=="pin"]:
        for ids in (edge[[0,2]],edge[[2,1]]):
            a,b=x[ids];delta=b-a;ell=np.linalg.norm(delta)
            for f in ((1-1/np.sqrt(3))/2,(1+1/np.sqrt(3))/2):
                shape=np.array([1-f,f]);q=shape@x[ids];ds=.5*R*np.sqrt(ell*ell+(kap*np.dot(q,delta))**2)
                heat[ids]+=shape*ds*heatFlux/(rho*cp*U*R)
    g=heat.sum()/area;ft=load(Nt,W*vt[...,2],tc,n);rhs=heat-g*ft-load(Gt[...,2],W*g*diff,tc,n);fT=csr_matrix(ft[:,None])
    sol=spsolve(bmat([[A,fT],[fT.T,csr_matrix((1,1))]],format="csc"),np.r_[rhs,0.]);theta=sol[:-1];bulk=g*length/R
    wall=np.unique(section["edges"][section["tags"]=="pin"])
    return dict(graphNodes=n,graphBulkRiseK=float(bulk),graphMaxPinTemperatureK=float(293.15+bulk+theta[wall].max()),graphMaxPinExcessK=float(theta[wall].max()),graphResidual=float(np.linalg.norm(A@theta+ft*sol[-1]-rhs)/np.linalg.norm(rhs)),graphSeconds=perf_counter()-start),dict(points=x*R,tri=tc,temperature=293.15+bulk+theta,theta=theta)
