"""Independent fixed-flow angular/radial thermal mesh sensitivity."""
from pathlib import Path
import json
from time import perf_counter
import numpy as np
from scipy.interpolate import LinearNDInterpolator,NearestNDInterpolator
from scipy.sparse import csr_matrix,bmat,diags
from scipy.sparse.linalg import spsolve
from local_bootstrap import activate
activate()
from fixture import pin
from numericalResearch.meshing.circularOffset import buildCircularSection,CircularOffsetPolicy
from numericalResearch.meshing.quadraticBasis import q8Basis,derivative,auditQ8,auditT6,certifyQ8,certifyT6
from numericalResearch.solvers.quadraticHelical import quadrature
from numericalResearch.solvers.helical import mat,load,fixedSolve
H=Path(__file__).resolve().parent; O=H/'results'; O.mkdir(exist_ok=True)
R=.00561; U=.8; pitch=.0508; kap=2*np.pi*R/pitch; qf=5000.; k=.6; rho=1000.; cp=4180.
def run(name,n,l,g,bias=3.,factor=.5,coarsen=False):
    start=perf_counter()
    policy=CircularOffsetPolicy(sectors=n,layers=l,growth=g,first=.000285/sum(g**np.arange(l)),wireBias=bias,wireFirstFactor=factor,coreRows=3,coarsenCore=coarsen)
    s=buildCircularSection(pin(True),R,policy);p=s['points'];nt=len(p)
    q=s['quads'];t=s['tri'];qa=auditQ8(p,q)['scaled'];ta=auditT6(p,t)['scaled'];cert=min(certifyQ8(p,q).min(),certifyT6(p,t).min())
    np.savez_compressed(O/(name+'_mesh.npz'),**s,qScaled=qa,tScaled=ta)
    if cert<=0: return dict(name=name,valid=False,minimumSJ=float(min(qa.min(),ta.min())),certificate=float(cert))
    c,_,N,_,G,_,W,xy,_=quadrature(s,R);jxy=np.stack((-xy[...,1],xy[...,0]),axis=-1)
    G=np.concatenate((G,(-kap*np.einsum('eqad,eqd->eqa',G,jxy))[...,None]),axis=-1)
    v=interp((xy*R).reshape(-1,2)).reshape(*W.shape,3)/U;bad=~np.isfinite(v).all(axis=-1);v[bad]=0.;area=W.sum();v[...,2]*=area/np.sum(W*v[...,2])
    diff=k/(rho*cp*U*R);adv=np.einsum('eqad,eqd->eqa',G,v);C=mat(N,adv,W,c,c,(nt,nt));F=C-C.T;D=mat(G,G,W*diff,c,c,(nt,nt))
    weight=abs(F)+abs(D);weight=weight-diags(weight.diagonal());weight=.5*(weight+weight.T);lap=diags(np.asarray(weight.sum(axis=1)).ravel())-weight
    pot=fixedSolve(lap,-np.asarray(F.sum(axis=1)).ravel(),np.array([0]),np.array([0.]));wc=weight.tocoo();cor=csr_matrix((wc.data*(pot[wc.row]-pot[wc.col]),(wc.row,wc.col)),shape=F.shape)
    tau=.12*np.sqrt(W.sum(axis=1))[:,None]/np.maximum(np.linalg.norm(v,axis=-1),.1)
    A=.5*(F+cor)+D+mat(adv,adv,W*tau,c,c,(nt,nt));heat=np.zeros(nt);gx,gw=np.polynomial.legendre.leggauss(5)
    for edge in s['edges'][s['tags']=='pin']:
        x=p[edge]/R
        for a,w in zip(gx,gw):
            z=np.array([.5*a*(a-1),.5*a*(a+1),1-a*a]);d=np.array([a-.5,a+.5,-2*a])@x;pos=z@x;ds=w*R*np.sqrt(d@d+(kap*pos@d)**2);heat[edge]+=z*ds*qf/(rho*cp*U*R)
    slope=heat.sum()/area;ft=load(N,W*v[...,2],c,nt);rhs=heat-slope*ft-load(G[...,2],W*slope*diff,c,nt)-load(adv,W*tau*slope*v[...,2],c,nt)
    fT=csr_matrix(ft[:,None]);sol=spsolve(bmat([[A,fT],[fT.T,csr_matrix((1,1))]],format='csc'),np.r_[rhs,0.]);theta=sol[:-1];T=293.15+slope*pitch/R+theta
    wall=s['edges'][s['tags']=='pin'];wallpts=np.unique(wall);angle=[];grad=[];Tw=[];weights=[]
    # r=-1 is the inner edge of the first n radial Q8 elements.
    keys=pinKeys(s)
    for i,cell in enumerate(q[:n]):
        key=tuple(sorted(cell[[0,3]]))
        if key not in keys:continue
        X=p[cell]
        for a,w in zip(gx,gw):
            z=q8Basis(-1.,a);d=derivative(q8Basis,-1.,a);P=z@X;J=X.T@d;gxy=theta[cell]@d@np.linalg.inv(J);rad=P/np.linalg.norm(P);ang=np.arctan2(P[1],P[0]);angle.append(ang);grad.append(gxy@rad);Tw.append(z@T[cell]);weights.append(w*np.linalg.norm(J[:,1]))
    angle=np.array(angle);grad=np.array(grad);Tw=np.array(Tw);weights=np.array(weights);err=abs(grad+qf/k)/(qf/k);near=abs(angle)<.55
    if not near.any():raise ValueError('No junction-facing pin points')
    arc=np.linalg.norm(p[s['edges'][s['tags']=='wire',1]]-p[s['edges'][s['tags']=='wire',0]],axis=1)
    row=dict(name=name,valid=True,sectors=n,layers=l,bias=bias,coarsenCore=coarsen,firstUm=policy.first*1e6,nearWireFirstUm=float(s['localDistances'][1].min()*1e6),wireEdgeMedianUm=float(np.median(arc)*1e6),wireEdgeMaxUm=float(arc.max()*1e6),nodes=nt,minimumSJ=float(min(qa.min(),ta.min())),certificate=float(cert),maxPinK=float(Tw.max()),meanPinK=float(np.average(Tw,weights=weights)),junctionMaxK=float(Tw[near].max()),gradientRMSPct=float(100*np.sqrt(np.average(err**2,weights=weights))),junctionGradientRMSPct=float(100*np.sqrt(np.average(err[near]**2,weights=weights[near]))),gradientP95Pct=float(100*np.percentile(err,95)),bulkRiseK=float(slope*pitch/R),velocityOutsideFraction=float(bad.mean()),seconds=perf_counter()-start)
    np.savez_compressed(O/(name+'_thermal.npz'),T=T,angle=angle,wallT=Tw,gradient=grad,weights=weights)
    return row
def pinKeys(s):return {tuple(sorted(e[:2])) for e in s['edges'][s['tags']=='pin']}
if __name__=='__main__':
    frozen=np.load(H/'frozen64.npz');interp=LinearNDInterpolator(frozen['points'],frozen['velocity'])
    groups={
      'thermalConvergence.json':[(name,n,l,g,3,False) for name,n,l,g in [
       ('ang64',64,4,1.5),('ang96',96,4,1.5),('ang128',128,4,1.5),('ang192',192,4,1.5),
       ('rad6',128,6,1.35),('rad9',128,9,1.25),('rad14',128,14,1.2),('both192',192,9,1.25),
       ('ang256',256,4,1.5),('ang384',384,4,1.5),('rad256_6',256,6,1.35),('rad384_6',384,6,1.35),('rad384_9',384,9,1.25)]],
      'thermalBias.json':[(name,n,6,1.35,b,False) for name,n,b in [('bias128_8',128,8),('bias160_8',160,8),('bias192_6',192,6),('rad192_6',192,3),('bias192_8',192,8)]],
      'thermalCoarsen.json':[(name,n,l,g,b,True) for name,n,l,g,b in [('coarse128',128,6,1.35,8),('coarse192',192,6,1.35,6),('coarse384',384,9,1.25,3)]]}
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--only',choices=list(groups));args=ap.parse_args()
    for filename,cases in groups.items():
        if args.only and args.only!=filename:continue
        rows=[]
        for name,n,l,g,b,coarsen in cases:
            try:r=run(name,n,l,g,bias=b,coarsen=coarsen)
            except Exception as e:r=dict(name=name,valid=False,error=str(e))
            print(r,flush=True);rows.append(r);(O/filename).write_text(json.dumps(rows,indent=2))
