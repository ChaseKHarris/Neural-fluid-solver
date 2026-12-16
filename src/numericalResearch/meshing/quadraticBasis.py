import numpy as np

def q8Basis(x,y):
    return np.array([-.25*(1-x)*(1-y)*(1+x+y),-.25*(1+x)*(1-y)*(1-x+y),-.25*(1+x)*(1+y)*(1-x-y),-.25*(1-x)*(1+y)*(1+x-y),.5*(1-x*x)*(1-y),.5*(1+x)*(1-y*y),.5*(1-x*x)*(1+y),.5*(1-x)*(1-y*y)])

def t6Basis(r,s):
    l=1-r-s;return np.array([l*(2*l-1),r*(2*r-1),s*(2*s-1),4*l*r,4*r*s,4*s*l])

def derivative(fun,r,s):
    h=1e-30;return np.stack((fun(r+1j*h,s).imag/h,fun(r,s+1j*h).imag/h),axis=1)


def auditQ8(p,cells,samples=9):
    X=p[cells];mins=np.ones(len(cells));detmin=np.full(len(cells),np.inf);aspect=np.zeros(len(cells));mean=np.ones(len(cells))
    for r in np.linspace(-1,1,samples):
        for s in np.linspace(-1,1,samples):
            J=X.transpose(0,2,1)@derivative(q8Basis,r,s);det=np.linalg.det(J);norm=np.linalg.norm(J,axis=1);sj=det/np.maximum(np.prod(norm,axis=1),1e-30)
            mins=np.minimum(mins,sj);detmin=np.minimum(detmin,det);aspect=np.maximum(aspect,norm.max(1)/np.maximum(norm.min(1),1e-30));mean=np.minimum(mean,2*det/np.maximum((J*J).sum((1,2)),1e-30))
    return dict(scaled=mins,det=detmin,aspect=aspect,mean=mean)

def auditT6(p,cells,samples=8):
    X=p[cells];mins=np.ones(len(cells));detmin=np.full(len(cells),np.inf);mean=np.ones(len(cells))
    H=np.array([[1,-1/np.sqrt(3)],[0,2/np.sqrt(3)]])
    for i in range(samples+1):
        for j in range(samples+1-i):
            J=X.transpose(0,2,1)@derivative(t6Basis,i/samples,j/samples)@H;det=np.linalg.det(J);norm=np.linalg.norm(J,axis=1);mins=np.minimum(mins,det/np.maximum(np.prod(norm,axis=1),1e-30));detmin=np.minimum(detmin,det);mean=np.minimum(mean,2*det/np.maximum((J*J).sum((1,2)),1e-30))
    return dict(scaled=mins,det=detmin,mean=mean)

def edgeCurve(p,edges,ns=12):
    t=np.linspace(0,1,ns);weights=np.array([(1-t)*(1-2*t),t*(2*t-1),4*t*(1-t)])
    return np.einsum('eji,jt->eti',p[np.asarray(edges)],weights)


def certifyQ8(p,cells,depth=6):
    """Tensor Bernstein lower bounds on polynomial transverse det J."""
    from math import comb
    x=np.linspace(0,1,4);V=np.array([[comb(3,i)*t**i*(1-t)**(3-i) for i in range(4)] for t in x]);IV=np.linalg.inv(V);X=p[cells]
    values=np.array([[np.linalg.det(X.transpose(0,2,1)@derivative(q8Basis,2*r-1,2*s-1)) for s in x] for r in x]).transpose(2,0,1)
    B=np.einsum('ij,ejk,lk->eil',IV,values,IV)
    def split(b,axis):
        b=np.moveaxis(b,axis,0);q=b.copy();lo=[q[0]];hi=[q[-1]]
        for _ in range(3):q=(q[:-1]+q[1:])/2;lo.append(q[0]);hi.append(q[-1])
        return np.moveaxis(np.stack(lo),0,axis),np.moveaxis(np.stack(hi[::-1]),0,axis)
    def lower(b,level):
        v=b.min()
        if v>0 or level==0:return v
        return min(lower(t,level-1) for a in split(b,0) for t in split(a,1))
    return np.array([lower(b,depth) for b in B])


def certifyT6(p,cells):
    """Exact quadratic determinant minimum on reference triangle, up to roundoff."""
    X=p[cells].transpose(0,2,1)
    def f(r,s):return np.linalg.det(X@derivative(t6Basis,r,s))
    c=f(0,0);f10=f(1,0);f01=f(0,1);a=2*(f10+c-2*f(.5,0));b=f10-c-a;d=2*(f01+c-2*f(0,.5));e=f01-c-d;g=4*(f(.5,.5)-c-.25*(a+d)-.5*(b+e))
    out=np.minimum.reduce([c,f10,f01])
    for A,B,C in ((a,b,c),(d,e,c),(a+d-g,b-e+g-2*d,f01)):
        t=np.clip(-B/np.where(abs(A)>1e-30,2*A,1e-30),0,1);out=np.minimum(out,A*t*t+B*t+C)
    den=4*a*d-g*g;valid=abs(den)>1e-30;r=np.divide(g*e-2*d*b,den,out=np.zeros_like(den),where=valid);s=np.divide(g*b-2*a*e,den,out=np.zeros_like(den),where=valid)
    v=a*r*r+d*s*s+g*r*s+b*r+e*s+c;inside=valid&(r>=0)&(s>=0)&(r+s<=1);return np.minimum(out,np.where(inside,v,np.inf))


