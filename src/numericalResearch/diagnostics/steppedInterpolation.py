"""Interpolate an independent meridional solution at physical points."""
import numpy as np
from scipy.spatial import cKDTree

def interpolateStep(data,coords):
    r,z=np.asarray(data['r']),np.asarray(data['z'])
    pts=np.asarray(data['points']);cells=np.asarray(data['cells'])
    # All cells are structured Q2 rectangles with first and last nodes at opposite corners.
    I=np.searchsorted(r,pts[cells[:,0],0]);J=np.searchsorted(z,pts[cells[:,0],1])
    lookup=np.full((len(r)-1,len(z)-1),-1,int);lookup[I,J]=np.arange(len(cells))
    coords=np.asarray(coords);x=np.clip(coords[:,0],r[0],r[-1]);y=np.clip(coords[:,1],z[0],z[-1])
    i=np.clip(np.searchsorted(r,x,side='right')-1,0,len(r)-2)
    j=np.clip(np.searchsorted(z,y,side='right')-1,0,len(z)-2)
    e=lookup[i,j]
    # At shared step faces, choose the active neighbor rather than solid.
    for di,dj in ((-1,0),(0,-1),(-1,-1),(1,0),(0,1)):
        ii=np.clip(i+di,0,len(r)-2);jj=np.clip(j+dj,0,len(z)-2)
        alternative=lookup[ii,jj];valid=(e<0)&(alternative>=0)&(x>=r[ii]-1e-10)&(x<=r[ii+1]+1e-10)&(y>=z[jj]-1e-10)&(y<=z[jj+1]+1e-10)
        e[valid]=alternative[valid];i[valid]=ii[valid];j[valid]=jj[valid]
    good=e>=0
    tx=np.clip(2*(x[good]-r[i[good]])/np.diff(r)[i[good]]-1,-1,1)
    ty=np.clip(2*(y[good]-z[j[good]])/np.diff(z)[j[good]]-1,-1,1)
    def basis(t):return np.column_stack((.5*t*(t-1),1-t*t,.5*t*(t+1)))
    N=np.einsum('ei,ej->eij',basis(tx),basis(ty)).reshape(-1,9)
    nearest=cKDTree(pts).query(coords[~good])[1] if not good.all() else np.empty(0,int)
    out={}
    for key in ('velocity','pressure','temperature'):
        vals=np.asarray(data[key]);result=np.zeros((len(coords),*vals.shape[1:]))
        result[good]=np.einsum('ea,ea...->e...',N,vals[cells[e[good]]])
        result[~good]=vals[nearest];out[key]=result
    return out


def warmStartAngular(points,velocity,pressure,target,sourceSectors,targetSectors):
    """Map one cyclic sector's nearby nodal data to a new angular mesh.
    
    A starting guess only: target boundary conditions and equations still apply.
    """
    from scipy.spatial import cKDTree
    sourceStep=2*np.pi/sourceSectors
    targetStep=2*np.pi/targetSectors
    theta=np.arctan2(points[:,1],points[:,0])
    ids=np.flatnonzero((theta>=-1e-10)&(theta<=sourceStep+1e-10))
    sp=points[ids]; sr=np.hypot(sp[:,0],sp[:,1]); sa=theta[ids]
    tree=cKDTree(np.column_stack((sr,sp[:,2],sr*sa)))
    u=velocity[ids]; ur=u[:,0]*np.cos(sa)+u[:,1]*np.sin(sa)
    ut=-u[:,0]*np.sin(sa)+u[:,1]*np.cos(sa)
    out=np.empty_like(target); p=np.empty(len(target)); largest=0.
    for lo in range(0,len(target),65536):
        sl=slice(lo,lo+65536); q=target[sl]
        ang=np.arctan2(q[:,1],q[:,0]); radius=np.hypot(q[:,0],q[:,1])
        phase=ang/targetStep; phase-=np.floor(phase)
        phase[phase>1-1e-10]=0.
        dist,j=tree.query(np.column_stack((radius,q[:,2],radius*phase*sourceStep)))
        largest=max(largest,float(dist.max()))
        out[sl,0]=ur[j]*np.cos(ang)-ut[j]*np.sin(ang)
        out[sl,1]=ur[j]*np.sin(ang)+ut[j]*np.cos(ang)
        out[sl,2]=u[j,2]; p[sl]=pressure[ids[j]]
    if largest>1.e-4 or not (np.isfinite(out).all() and np.isfinite(p).all()):
        raise ValueError(f'Angular warm transfer incompatible with source sector ({largest:.3e} m)')
    return out,p,largest


def warmStartNestedRadial(points, velocity, pressure, target, sectors, targetOrbit):
    """Interpolate cylindrical components along unchanged z/phase lines.

    Construct one value per target rotational orbit before rotating to
    Cartesian coordinates. Independent nearest-neighbor ties at new midsides
    can otherwise break symmetry of the advecting velocity and make the
    orbit linear solve incompatible with the original full rows. Only the
    initializer is transferred; no target equation or residual is altered.
    """
    period=2*np.pi/sectors
    def coordinates(p):
        theta=np.arctan2(p[:,1],p[:,0])
        phase=np.mod(theta,period)
        phase[np.isclose(phase,period,atol=1e-8,rtol=0)|np.isclose(phase,0.,atol=1e-8,rtol=0)]=0.
        return theta,np.hypot(p[:,0],p[:,1]),np.column_stack((np.round(p[:,2],11),np.round(phase,8)))
    theta=np.arctan2(points[:,1],points[:,0])
    ids=np.flatnonzero((theta>=-1e-10)&(theta<period-1e-10))
    st,sr,sk=coordinates(points[ids])
    su=velocity[ids]
    data=np.column_stack((su[:,0]*np.cos(st)+su[:,1]*np.sin(st),
                          -su[:,0]*np.sin(st)+su[:,1]*np.cos(st),
                          su[:,2],pressure[ids]))
    orbit=np.asarray(targetOrbit).ravel()
    n=int(orbit.max())+1
    rep=np.full(n,len(target),dtype=np.int64)
    np.minimum.at(rep,orbit,np.arange(len(target)))
    if np.any(rep==len(target)):raise ValueError('Empty target orbit')
    _,tr,tk=coordinates(target[rep])
    def groups(keys):
        unique,inv=np.unique(keys,axis=0,return_inverse=True)
        order=np.argsort(inv,kind='stable')
        offsets=np.r_[0,np.cumsum(np.bincount(inv))]
        return {tuple(k):order[offsets[i]:offsets[i+1]] for i,k in enumerate(unique)}
    sg,tg=groups(sk),groups(tk)
    values=np.empty((n,4));largest=0.
    for key,j in tg.items():
        if key not in sg:raise ValueError(f'Radial warm start missing unchanged z/phase line {key}')
        i=sg[key];order=np.argsort(sr[i],kind='stable');i=i[order]
        radii=sr[i]
        # Duplicate coincident radii (if present) are the same source point.
        unique,first=np.unique(np.round(radii,11),return_index=True)
        i=i[first];radii=sr[i]
        q=tr[j]
        if q.min()<radii[0]-1e-10 or q.max()>radii[-1]+1e-10:
            raise ValueError('Radial warm start outside source line')
        hi=np.searchsorted(radii,q).clip(0,len(radii)-1)
        lo=np.maximum(hi-1,0)
        largest=max(largest,float(np.max(np.minimum(abs(q-radii[lo]),abs(q-radii[hi])))))
        for k in range(4):values[j,k]=np.interp(q,radii,data[i,k])
    u=np.empty_like(target);p=np.empty(len(target))
    for lo in range(0,len(target),65536):
        s=slice(lo,lo+65536);v=values[orbit[s]]
        ang=np.arctan2(target[s,1],target[s,0]);co=np.cos(ang);si=np.sin(ang)
        u[s,0]=v[:,0]*co-v[:,1]*si;u[s,1]=v[:,0]*si+v[:,1]*co
        u[s,2]=v[:,2];p[s]=v[:,3]
    if not (np.isfinite(u).all() and np.isfinite(p).all()):raise ValueError('Nonfinite radial warm start')
    return u,p,largest


def warmStartNestedCorner(points, velocity, pressure, target, sectors, targetOrbit):
    """Nearest source guess for new local corner midsides, consistent per orbit."""
    orbit=np.asarray(targetOrbit).ravel()
    n=int(orbit.max())+1
    rep=np.full(n,len(target),dtype=np.int64)
    np.minimum.at(rep,orbit,np.arange(len(target)))
    if np.any(rep==len(target)):raise ValueError('Empty target orbit')
    v,p,largest=warmStartAngular(points,velocity,pressure,target[rep],sectors,sectors)
    a=np.arctan2(target[rep,1],target[rep,0])
    values=np.column_stack((v[:,0]*np.cos(a)+v[:,1]*np.sin(a),
                            -v[:,0]*np.sin(a)+v[:,1]*np.cos(a),v[:,2],p))
    u=np.empty_like(target);pp=np.empty(len(target))
    for lo in range(0,len(target),65536):
        sl=slice(lo,lo+65536);w=values[orbit[sl]]
        a=np.arctan2(target[sl,1],target[sl,0]); co=np.cos(a); si=np.sin(a)
        u[sl,0]=w[:,0]*co-w[:,1]*si
        u[sl,1]=w[:,0]*si+w[:,1]*co
        u[sl,2]=w[:,2];pp[sl]=w[:,3]
    return u,pp,largest
