"""Conforming pin and exposed-wire patch blocks on a shared swept annulus."""
from dataclasses import dataclass
import numpy as np
import shapely as sh
from .radialPrisms import _rayRadius
from .targetedSizing import AngularDistribution,GapGrading


@dataclass
class TargetedRing:
    pin: object
    profile: tuple
    radius: float
    count: int
    rows: int
    zones: tuple
    angular: AngularDistribution
    grading: GapGrading
    chordTolerance: float
    rigid: bool=False
    blend: float=1.

    def __post_init__(self):
        self._patchShapes=[self.pin.section(0.,self.chordTolerance)]
        self._names=[self.pin.name]
        if self.pin.wire:
            self._patchShapes.append(self.pin.wire.section(self.pin,0.,self.chordTolerance))
            self._names.append(self.pin.wire.name)
        self._zones={z.surface:z for z in self.zones}

    @property
    def angles(self):
        return (np.arange(self.count)[None,:]+.5*((np.arange(self.rows+1)-self.rows)%2)[:,None])*2*np.pi/self.count

    def _wall(self,theta,phase):
        local=theta-phase
        radius=_rayRadius(local.ravel(),self.profile).reshape(local.shape)
        direction=np.stack((np.cos(theta),np.sin(theta)),axis=-1)
        rel=np.stack((np.cos(local),np.sin(local)),axis=-1)*radius[...,None]
        # Polygon outward normal: exact for a sampled contour edge; at a
        # pin/wire junction no unique wall normal exists.
        a,p=self.profile
        idx=(np.searchsorted(a,np.mod(local,2*np.pi),side="right")-1)%len(a)
        edge=p[(idx+1)%len(a)]-p[idx]
        normal=np.stack((edge[...,1],-edge[...,0]),axis=-1)
        normal/=np.maximum(np.linalg.norm(normal,axis=-1)[...,None],1e-30)
        c,s=np.cos(phase),np.sin(phase)
        normal=np.stack((c*normal[...,0]-s*normal[...,1],s*normal[...,0]+c*normal[...,1]),axis=-1)
        xy=rel.reshape(-1,2)+self.pin.center
        distances=np.stack([sh.distance(sh.points(xy),p.boundary) for p in self._patchShapes])
        tags=np.asarray(self._names)[distances.argmin(axis=0)].reshape(local.shape)
        return radius,direction,normal,tags

    def geometry(self,phase):
        """Base and requested coordinates; exact wall and stationary outer support.

        Pin and wire blocks share interface nodes. Normal offsets in each
        exposed patch are independent; the junction/core transition is blended.
        """
        phase=np.atleast_1d(phase)[:,None,None]
        theta=np.broadcast_to(self.angles,(len(phase),self.rows+1,self.count))
        origin=self.pin.wire.angle(0.) if self.pin.wire else 0.
        hand=self.pin.wire.handedness if self.pin.wire else 1
        biased=self.angular.map(theta,phase+origin,hand) if self.pin.wire else theta
        f=self.grading.fractions(self.rows,twoSided=self.rigid)[None,:,None]
        # Do not rotate the stationary support boundary of a multi-pin core.
        outer=biased if self.rigid else theta
        ray=biased+(outer-biased)*f
        r,d,_,_=self._wall(ray,phase)
        base=np.asarray(self.pin.center)+(r+f*(self.radius-r))[...,None]*d
        r,d,normal,tags=self._wall(biased,phase)
        wall=np.asarray(self.pin.center)+r[...,None]*d
        outerXY=np.asarray(self.pin.center)+self.radius*np.stack((np.cos(outer),np.sin(outer)),axis=-1)
        requested=base.copy()
        for name,zone in self._zones.items():
            # Each staggered row has its own ray; normal columns are evaluated
            # at that row's wall ray, not falsely treated as coincident nodes.
            H=zone.distances[-1]
            scale=np.minimum(1.,.70*(self.radius-r)/H)
            for j in range(1,self.rows):
                if j<=zone.layers:
                    target=wall[:,j]+(zone.distances[j]*scale[:,j])[...,None]*normal[:,j]
                else:
                    end=wall[:,j]+(H*scale[:,j])[...,None]*normal[:,j]
                    fraction=self.grading.fractions(self.rows-zone.layers,self.rigid)[j-zone.layers]
                    target=end+fraction*(outerXY[:,j]-end)
                requested[:,j]=np.where((tags[:,j]==name)[...,None],target,requested[:,j])
        requested[:,0]=base[:,0];requested[:,-1]=base[:,-1]
        return base,requested,tags

    def coords(self,phase):
        base,target,_=self.geometry(phase)
        return base+self.blend*(target-base)

    def stats(self,phase):
        base,target,tags=self.geometry(phase)
        xy=base+self.blend*(target-base)
        report=[]
        phase=np.atleast_1d(phase)
        for name,zone in self._zones.items():
            values=[];total=[];columns=0
            for i,a in enumerate(phase):
                c,s=np.cos(a),np.sin(a)
                solid=self.pin.solidSection(0.,self.chordTolerance)
                def distance(row):
                    p=xy[i,row][tags[i,row]==name]-self.pin.center
                    p=p@np.array([[c,-s],[s,c]])+self.pin.center
                    return sh.distance(sh.points(p),solid.boundary)
                values.extend(distance(1));total.extend(distance(zone.layers))
                columns+=int((tags[i,0]==name).sum())
            report.append(dict(requestedSurface=name,layers=zone.layers,firstHeight=zone.firstHeight,
                totalThickness=float(zone.distances[-1]),growth=zone.growth,ranges=[],
                sampledWallColumns=columns,retainedNormalBlend=self.blend,
                actualFirstHeightMin=float(min(values)) if values else None,
                actualFirstHeightMax=float(max(values)) if values else None,
                actualThicknessMin=float(min(total)) if total else None,
                actualThicknessMax=float(max(total)) if total else None))
        return report

    def triangles(self,ids):
        strips=[]
        for j,(a,b) in enumerate(zip(ids[:-1],ids[1:])):
            aa,bb=np.roll(a,-1),np.roll(b,-1)
            strips.append(np.vstack((np.column_stack((a,b,bb)),np.column_stack((a,bb,aa)))) if (j-self.rows)%2 else
                          np.vstack((np.column_stack((a,b,aa)),np.column_stack((b,bb,aa)))))
        return np.vstack(strips)
