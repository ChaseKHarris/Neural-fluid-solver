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
