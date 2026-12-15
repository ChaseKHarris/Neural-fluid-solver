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
    stagger: float=.5
    inflationStagger: float=.5

    def __post_init__(self):
        if not 0<=self.stagger<=.5 or not 0<=self.inflationStagger<=.5:
            raise ValueError("Row staggering must be between zero and half a cell")
        self._patchShapes=[self.pin.section(0.,self.chordTolerance)]
        self._names=[self.pin.name]
        if self.pin.wire:
            self._patchShapes.append(self.pin.wire.section(self.pin,0.,self.chordTolerance))
            self._names.append(self.pin.wire.name)
        self._zones={z.surface:z for z in self.zones}
        self.inflationLayers=max(z.layers for z in self.zones)
        self._offsetProfiles=[self.profile]
        # Nested, independently offset pin and exposed wire contours. Their
        # union supplies a continuous transition at the physical junction;
        # adjacent patches cannot create intersecting inflation columns.
        for j in range(1,self.inflationLayers+1):
            polys=[sh.buffer(p,self._zones[name].distances[min(j,self._zones[name].layers)],quad_segs=16)
                   for name,p in zip(self._names,self._patchShapes)]
            poly=sh.orient_polygons(sh.union_all(polys))
            if poly.geom_type!="Polygon":
                raise ValueError("Inflation offsets must form a connected contour")
            p=np.asarray(poly.exterior.coords)[:-1]-self.pin.center
            angle=np.mod(np.arctan2(p[:,1],p[:,0]),2*np.pi)
            order=np.argsort(angle);angle=angle[order];p=p[order]
            # Remove duplicate angular rays only when their points coincide
            # numerically; a genuinely non-star-shaped offset is unsupported.
            keep=np.r_[True,np.diff(angle)>1e-12]
            if not np.all(keep) and np.max(np.linalg.norm(p[1:][~keep[1:]]-p[:-1][~keep[1:]],axis=1))>1e-10:
                raise ValueError("Offset contour is not strictly star-shaped")
            angle,p=angle[keep],p[keep]
            b=np.roll(p,-1,axis=0)
            if np.any(p[:,0]*b[:,1]-p[:,1]*b[:,0]<=0):
                raise ValueError("Offset contour is not strictly star-shaped")
            self._offsetProfiles.append((angle,p))

    @property
    def angles(self):
        row=np.arange(self.rows+1)
        weight=np.where(row<=self.inflationLayers,self.inflationStagger,self.stagger)
        shift=((row-self.rows)%2)*weight
        return (np.arange(self.count)[None,:]+shift[:,None])*2*np.pi/self.count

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
        L=self.inflationLayers
        # Staggered rows follow their own offset contours, tapering to the stationary core.
        taper=np.clip((np.arange(self.rows+1)-L)/(self.rows-L),0.,1.)[None,:,None]
        ray=biased if self.rigid else biased+(theta-biased)*taper
        r,d,_,tags=self._wall(ray,phase)
        center=np.asarray(self.pin.center)
        base=center+(r+f*(self.radius-r))[...,None]*d
        requested=base.copy()
        for j in range(1,self.rows):
            local=ray[:,j]-phase[:,0]
            layer=min(j,L)
            rOffset=_rayRadius(local.ravel(),self._offsetProfiles[layer]).reshape(local.shape)
            if j<=L:
                radius=rOffset
            else:
                fraction=self.grading.fractions(self.rows-L,self.rigid)[j-L]
                radius=rOffset+fraction*(self.radius-rOffset)
            # Never enter a support ring or duct. The achieved thickness is
            # measured separately; clipping is not claimed as exact inflation.
            radius=np.minimum(radius,r[:,j]+.96*(self.radius-r[:,j]))
            requested[:,j]=center+radius[...,None]*d[:,j]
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
            # Both triangles start with a wall-normal edge. The cyclic
            # permutation preserves positive orientation and connectivity.
            strips.append(np.vstack((np.column_stack((a,b,bb)),np.column_stack((bb,aa,a)))) if (j-self.rows)%2 else
                          np.vstack((np.column_stack((a,b,aa)),np.column_stack((bb,aa,b)))))
        return np.vstack(strips)
