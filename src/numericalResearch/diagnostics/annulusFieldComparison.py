"""Compare complete annular-step Q8/T6 x P2 FE fields at physical quadrature points.

The geometry map is the actual quadratic section followed by a straight
axial sweep. No averaging over angular orbits, nearest-node interpolation,
or use of the independent 2D reference in the 3D-to-3D norm.
"""
import numpy as np
from scipy.spatial import cKDTree
from ..meshing.quadraticBasis import q8Basis, t6Basis, derivative
from ..solvers.quadraticFlowElements import transverseRule, axial


class AnnulusField:
    def __init__(self, state, *, stepRadius=.01016, stepStart=.01016, stepEnd=.01524):
        self.stepRadius=stepRadius;self.stepStart=stepStart;self.stepEnd=stepEnd
        self.points=state['points']; self.cells=state['cells']; self.widths=state['widths']
        self.values=np.column_stack((state['velocity'],state['temperature']))
        self.r=state['r'];self.z=state['z'];self.section=state['sectionPoints']
        self.q=state['quads'];self.tri=state['tri']
        self.nt=(len(self.q)+len(self.tri)//2)//(len(self.r)-1)
        nr=len(self.r)-1;nt=self.nt;ns=len(self.section)
        if nt<8 or len(self.q)+len(self.tri)//2!=nr*nt:
            raise ValueError('Unexpected annular tensor topology')
        # Section corner numbering is radial-band-major, azimuth-minor.
        ideal=self.r[:,None,None]*np.stack((np.cos(np.arange(nt)*2*np.pi/nt),np.sin(np.arange(nt)*2*np.pi/nt)),axis=-1)
        np.testing.assert_allclose(self.section[:(nr+1)*nt],ideal.reshape(-1,2),rtol=0,atol=2e-14)
        self.quad=np.full((nr,nt),-1,int);self.tpair=np.full((nr,nt,2),-1,int)
        self.quad.ravel()[self.q[:,0]]=np.arange(len(self.q))
        for j,cell in enumerate(self.tri):
            i,k=divmod(int(cell[0]),nt);b=(i+1)*nt+k
            side=0 if cell[1]==b else 1
            self.tpair[i,k,side]=j
        if not np.all((self.quad>=0)^(self.tpair>=0).all(axis=-1)):
            raise ValueError('Invalid section split')
        self.lookup={}
        tree=cKDTree(self.section)
        for width,sec in ((8,self.q),(6,self.tri)):
            ids=np.flatnonzero(self.widths==width)
            c=self.cells[ids,:3*width]
            dist,idx=tree.query(self.points[c[:,:2],:2])
            if np.max(dist)>2e-14:raise ValueError('Section/volume connectivity mismatch')
            keys=sec[:,0]*ns+sec[:,1];order=np.argsort(keys)
            query=idx[:,0]*ns+idx[:,1];pos=np.searchsorted(keys[order],query)
            if np.any(pos>=len(keys)) or not np.array_equal(keys[order][pos],query):
                raise ValueError('Section cell correspondence failed')
            j=order[pos];slab=np.searchsorted(self.z,self.points[c[:,0],2])
            np.testing.assert_array_equal(self.z[slab],self.points[c[:,0],2])
            np.testing.assert_array_equal(self.z[slab+1],self.points[c[:,2*width],2])
            table=np.full((len(self.z)-1,len(sec)),-1,int)
            table[slab,j]=ids
            if np.count_nonzero(table>=0)!=len(ids):raise ValueError('Duplicate volume element')
            self.lookup[width]=table

    def evaluate(self, xyz):
        """Exact element interpolation; NaNs indicate outside common geometry."""
        x,y,z=xyz.T;theta=np.mod(np.arctan2(y,x),2*np.pi)
        step=2*np.pi/self.nt;half=step/2
        k=np.floor(theta/step).astype(int).clip(0,self.nt-1)
        ang=theta-(k+.5)*step
        # Q8 geometry is radius times the quadratic unit-circle arc.
        # Invert angle first, then physical radius; avoids tolerance issues
        # on nanometre corner layers where Cartesian nearest nodes are unsafe.
        eta=ang/half
        sine=np.sin(half);cosine=np.cos(half)-1
        ta=np.tan(ang)
        for _ in range(4):
            eta-=(sine*eta-ta*(1+cosine*eta**2))/(sine-2*ta*cosine*eta)
        radius=np.hypot(x,y)/np.hypot(1+cosine*eta**2,sine*eta)
        i=np.searchsorted(self.r,radius,side='right')-1
        iz=np.searchsorted(self.z,z,side='right')-1
        ok=(i>=0)&(i<len(self.r)-1)&(iz>=0)&(iz<len(self.z)-1)
        i=i.clip(0,len(self.r)-2); iz=iz.clip(0,len(self.z)-2)
        xi=2*(radius-self.r[i])/(self.r[i+1]-self.r[i])-1
        t=2*(z-self.z[iz])/(self.z[iz+1]-self.z[iz])-1
        out=np.full((len(xyz),4),np.nan)
        # For split bands the curved triangular map is not the same as
        # the parent Q8 map: invert both physical T6 candidates independently.
        for width,side in ((8,None),(6,0),(6,1)):
            j=self.quad[i,k] if width==8 else self.tpair[i,k,side]
            rows=np.flatnonzero(ok&(j>=0)&~np.isfinite(out[:,0]))
            j=j[rows]
            ids=self.lookup[width][iz[rows],j]
            keep=ids>=0;rows=rows[keep];ids=ids[keep];j=j[keep]
            if not len(ids):continue
            sec=(self.q if width==8 else self.tri)[j]
            X=self.section[sec]
            if width==8:
                N=q8Basis(xi[rows],eta[rows]).T
            else:
                # Reference rectangle coordinates give a good initial guess.
                u=(xi[rows]+1)/2; v=(eta[rows]+1)/2
                a,b=(u-v,v) if side==0 else (u,v-u)
                for _ in range(6):
                    N=t6Basis(a,b).T
                    diff=np.einsum('ei,eij->ej',N,X)-xyz[rows,:2]
                    dNa=t6Basis(a+1.e-30j,b).imag.T/1.e-30
                    dNb=t6Basis(a,b+1.e-30j).imag.T/1.e-30
                    Ja=np.einsum('ei,eij->ej',dNa,X);Jb=np.einsum('ei,eij->ej',dNb,X)
                    det=Ja[:,0]*Jb[:,1]-Ja[:,1]*Jb[:,0]
                    a-=(Jb[:,1]*diff[:,0]-Jb[:,0]*diff[:,1])/det
                    b-=(-Ja[:,1]*diff[:,0]+Ja[:,0]*diff[:,1])/det
                inside=(a>=-1.e-7)&(b>=-1.e-7)&(a+b<=1+1.e-7)
                rows=rows[inside];ids=ids[inside];X=X[inside]
                N=t6Basis(a[inside],b[inside]).T
            if not len(ids):continue
            mapped=np.einsum('ei,eij->ej',N,X)
            if np.max(np.linalg.norm(mapped-xyz[rows,:2],axis=1))>2.e-12:
                raise ValueError('Physical inverse-map residual too large')
            Z=t[rows];L=np.column_stack((.5*Z*(Z-1),1-Z*Z,.5*Z*(Z+1)))
            shape=(L[:,:,None]*N[:,None,:]).reshape(-1,3*width)
            out[rows]=np.einsum('ei,eij->ej',shape,self.values[self.cells[ids,:3*width]])
        expected=ok & ~((z>self.stepStart)&(z<self.stepEnd)&(radius<self.stepRadius))
        if np.any(expected & ~np.isfinite(out[:,0])):
            raise ValueError('Interior point was not found in an actual reference element')
        return out


def compareAnnulusFields(integration, reference, *, order=3, chunk=4096):
    """Integrate true Cartesian velocity and excess-temperature differences."""
    sums=np.zeros(6);maxerr=np.zeros(2)
    for width in (8,6):
        ids=np.flatnonzero(integration.widths==width)
        for lo in range(0,len(ids),chunk):
            cells=integration.cells[ids[lo:lo+chunk],:3*width]
            X=integration.points[cells[:,:width],:2]
            low=integration.points[cells[:,0],2];high=integration.points[cells[:,2*width],2]
            half=(high-low)/2;mid=(high+low)/2
            fields=integration.values[cells]
            for r,s,w in transverseRule(width,order=order):
                fun=q8Basis if width==8 else t6Basis
                N=fun(r,s);G=derivative(fun,r,s)
                J=X.transpose(0,2,1)@G;det=np.linalg.det(J)
                if np.any(det<=0):raise ValueError('Invalid transverse integration Jacobian')
                xy=np.einsum('i,eij->ej',N,X)
                for t,wt in zip(*np.polynomial.legendre.leggauss(order)):
                    L,_=axial(t);weight=det*half*w*wt
                    xyz=np.column_stack((xy,mid+half*t))
                    a=np.einsum('i,eij->ej',np.outer(L,N).ravel(),fields)
                    b=reference.evaluate(xyz)
                    ok=np.isfinite(b).all(axis=1)
                    sums[4]+=weight[ok].sum();sums[5]+=weight.sum()
                    if not ok.any():continue
                    diff=a[ok]-b[ok];ww=weight[ok]
                    uv=np.sum(diff[:,:3]**2,axis=1);tv=diff[:,3]**2
                    sums[:4]+=[ww@uv,ww@np.sum(b[ok,:3]**2,axis=1),ww@tv,ww@(b[ok,3]**2)]
                    maxerr=np.maximum(maxerr,[np.sqrt(uv.max()),np.sqrt(tv.max())])
    if sums[4]<=0:
        raise ValueError('No common physical volume')
    return dict(velocityL2=float(np.sqrt(sums[0]/max(sums[1],1.e-30))),
                temperatureL2=float(np.sqrt(sums[2]/max(sums[3],1.e-30))),
                maximumSampleVelocityDifference_m_s=float(maxerr[0]),
                maximumSampleTemperatureDifference_K=float(maxerr[1]),
                commonVolume_m3=float(sums[4]),excludedVolumeFraction=float(1-sums[4]/sums[5]),quadratureOrder=order,triangleRule='degree-five fixed')
