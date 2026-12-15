"""Direct structured strips with independently sampled circumferential counts.

A controlled experiment on the measured phase-aware contours, not a new CFD
backend. Preserve physical wall and stationary core interface coordinates.
Interior contours may be resampled with a common phase-independent address.
"""
from dataclasses import dataclass
import numpy as np
import shapely as sh
from scipy.spatial import cKDTree
from .phaseStrip import PhaseStripTopology
from .hybridSweep import sweepCells,sectionBoundary,HybridSweep
from .sweptHex import sweptHexQuality
from .metricQuality import metricPrismQuality
from .quality import prismQuality


@dataclass(frozen=True)
class StructuredStripSettings:
    transitionFraction: float=.65
    inflationFraction: float=1.
    directQuads: bool=True
    alignFraction: float=.5
    adaptiveCounts: bool=True

    def __post_init__(self):
        if not 0<self.transitionFraction<=1 or not 0<self.inflationFraction<=1 or not 0<=self.alignFraction<=1:
            raise ValueError("Invalid contour sampling controls")


class StructuredSweep:
    def __init__(self,settings=StructuredStripSettings()):
        self.settings=settings

    @staticmethod
    def resample(row,count,shift=0.):
        """Sample a closed contour at common periodic addresses in every phase."""
        n=row.shape[1];u=np.arange(count)*n/count+shift
        i=np.floor(u).astype(int);f=u-i
        return row[:,i%n]*(1-f)[None,:,None]+row[:,(i+1)%n]*f[None,:,None]

    @staticmethod
    def selectAddresses(row,count):
        """Drop low-curvature addresses consistently over the whole phase batch.

        Minimize worst chord sag relative to adjacent contour lengths; preserve
        the same surviving node labels at every elevation. No interpolation
        across narrow curved shoulders is used in this coarsening mode.
        """
        ids=np.arange(row.shape[1])
        while len(ids)>count:
            a=row[:,np.roll(ids,1)];b=row[:,np.roll(ids,-1)];p=row[:,ids]
            d=b-a;length=np.linalg.norm(d,axis=-1)
            t=np.clip(np.sum((p-a)*d,axis=-1)/np.maximum(length**2,1e-300),0,1)
            sag=np.linalg.norm(p-a-t[...,None]*d,axis=-1)
            score=np.max(sag/np.maximum(length,1e-300),axis=0)
            # Also penalize very large address gaps, so a long nearly straight
            # sector does not lose all its nodes.
            gap=(np.roll(ids,-1)-np.roll(ids,1))%row.shape[1]
            score+=.01*(gap-2)**2
            ids=np.delete(ids,int(np.argmin(score)))
        return ids

    @staticmethod
    def directStrip(inner,outer):
        """Direct quadrilateral connectivity; no pairing of existing triangles."""
        n=inner.shape[1]
        if n!=outer.shape[1]:raise ValueError("Equal counts required")
        a=np.arange(n);b=a+n
        return np.column_stack((a,b,np.roll(b,-1),np.roll(a,-1)))

    def generate(self,points,prisms,rings,axes,spacing,geometry,layers):
        from numericalResearch.geometry.domainProfiles import bundleProfile
        g=bundleProfile(geometry);z=np.unique(points[:,2]);nz=len(z)-1;n=len(points)//len(z)
        xyz=points.reshape(len(z),n,3);tri=prisms.reshape(-1,nz,6)[:,0,:3]
        sourceCenters=points[prisms].mean(axis=1).reshape(len(tri),nz,3)
        ax=axes.reshape(len(tri),nz,3,3);sp=spacing.reshape(len(tri),nz,3)
        # Remove only interior ring nodes; retain all stationary core nodes.
        remove=np.concatenate([ids[1:-1].ravel() for ids in rings]);keep=np.ones(n,bool);keep[remove]=False
        fixed=np.flatnonzero(keep);index=np.full(n,-1,int);index[fixed]=np.arange(len(fixed))
        coreMask=np.ones(len(tri),bool)
        for ids in rings:coreMask &= ~np.all(np.isin(tri,ids),axis=1)
        coords=xyz[:,fixed,:2].copy();triangles=[index[tri[coreMask]]];quads=[];audits=[]
        # Frozen source metric sampled by nearest physical source cell within
        # each axial slab and strip. It is not fitted to the new edge lengths.
        def metrics(newPoints,newCells,old):
            q=newPoints[newCells].mean(axis=1).reshape(-1,nz,3);ix=[]
            for k in range(nz):
                tree=cKDTree(sourceCenters[old,k]);ix.append(old[tree.query(q[:,k])[1]])
            ix=np.stack(ix,axis=1);k=np.broadcast_to(np.arange(nz),ix.shape)
            return ax[ix,k].reshape(-1,3,3),sp[ix,k].reshape(-1,3)
        wedgeMetrics=[(ax[coreMask].reshape(-1,3,3),sp[coreMask].reshape(-1,3))]
        hexMetrics=[]
        for pin,ids in zip(g.pins,rings):
            startCoords=len(coords[0]);rows=[];rowIds=[]
            for j,row in enumerate(ids):
                old=xyz[:,row,:2];N=len(row)
                if j in (0,len(ids)-1):
                    rows.append(old);rowIds.append(index[row]);continue
                f=self.settings.inflationFraction if j<=layers else self.settings.transitionFraction
                count=max(12,int(np.ceil(N*f)))
                # A staggered source row is shifted toward a common address
                # for direct quads, without moving the wall or core interface.
                shift=-self.settings.alignFraction if self.settings.directQuads and j%2 else 0.
                new=(old[:,self.selectAddresses(old,count)] if self.settings.adaptiveCounts and count<N and shift==0. else self.resample(old,count,shift))
                rows.append(new);rowIds.append(np.arange(len(coords[0]),len(coords[0])+count));coords=np.concatenate((coords,new),axis=1)
            # All contour polygons must remain nested at every actual plane.
            # Reject invalid contour resampling rather than healing topology.
            for i in range(len(z)):
                p=[sh.Polygon(row[i]) for row in rows]
                if any(not x.is_valid or x.area<=0 for x in p) or any(not b.buffer(1e-12).covers(a) for a,b in zip(p,p[1:])):
                    raise RuntimeError(f"{pin.name}: resampled contours not nested at plane {i}")
            for j,(a,b) in enumerate(zip(rows,rows[1:])):
                idsLocal=np.r_[rowIds[j],rowIds[j+1]]
                old=np.flatnonzero(np.all(np.isin(tri,np.r_[ids[j],ids[j+1]]),axis=1))
                if not len(old):raise RuntimeError("Source strip missing")
                local=np.concatenate((a,b),axis=1);nn=local.shape[1]
                p=np.concatenate((local,np.broadcast_to(z[:,None,None],(len(z),nn,1))),axis=2).reshape(-1,3)
                picked=False
                if self.settings.directQuads and a.shape[1]==b.shape[1]:
                    for shift in (0,-1,1):
                        q=self.directStrip(a,b);q[:,1:3]=a.shape[1]+(q[:,1:3]-a.shape[1]+shift)%b.shape[1]
                        c=sweepCells(q,nn,nz);A,S=metrics(p,c,old);v=sweptHexQuality(p,c,A,S)
                        if (v["minimumDeterminant"].min()>0 and v["metricQuality"].min()>=.08 and
                            v["scaledJacobian"].min()>=.08 and v["skewness"].max()<=.985):
                            quads.append(idsLocal[q]);hexMetrics.append((A,S));picked=True;break
                if not picked:
                    t=PhaseStripTopology(band=8,seamTrials=2).strip(a,b)
                    c=sweepCells(t,nn,nz);A,S=metrics(p,c,old);v=metricPrismQuality(p,c,A,S)
                    if v["minimumDeterminant"].min()<=0:raise RuntimeError("Nonpositive wedge strip")
                    triangles.append(idsLocal[t]);wedgeMetrics.append((A,S))
                audits.append(dict(pin=pin.name,strip=j,inner=len(rowIds[j]),outer=len(rowIds[j+1]),kind="hex" if picked else "wedge",
                    minimumQuality=float(v["quality"].min()),minimumMetricQuality=float(v["metricQuality"].min())))
        T=np.vstack(triangles);Q=np.vstack(quads) if quads else np.empty((0,4),int)
        nn=coords.shape[1];p=np.concatenate((coords,np.broadcast_to(z[:,None,None],(len(z),nn,1))),axis=2).reshape(-1,3)
        if not np.array_equal(sectionBoundary(T,Q),np.sort(index[sectionBoundary(tri,np.empty((0,4),int))],axis=1)):
            # Boundary edge order can change after remapping.
            expected=np.sort(index[sectionBoundary(tri,np.empty((0,4),int))],axis=1)
            if set(map(tuple,sectionBoundary(T,Q)))!=set(map(tuple,expected)):raise RuntimeError("Boundary changed")
        if len(np.unique(np.r_[T.ravel(),Q.ravel()]))!=nn:raise RuntimeError("Inactive section node")
        W=sweepCells(T,nn,nz);H=sweepCells(Q,nn,nz)
        A,S=(np.concatenate([v[i] for v in wedgeMetrics]) for i in range(2))
        w=metricPrismQuality(p,W,A,S) if len(W) else {k:np.empty(0) for k in ("measure","quality","minimumDeterminant","metricQuality","scaledJacobian","skewness")}
        h=sweptHexQuality(p,H,*(np.concatenate([v[i] for v in hexMetrics]) for i in range(2))) if len(H) else sweptHexQuality(p,H)
        before=float(prismQuality(points,prisms)["measure"].sum());after=float(w["measure"].sum()+h["measure"].sum())
        if not np.isclose(before,after,rtol=1e-9,atol=1e-18):raise RuntimeError("Fluid volume changed")
        def aggregate(key,fn):return float(fn(np.concatenate((w[key],h[key]))))
        # Interior node check on actual geometry; chordal wall approximations
        # remain unchanged. Exact positivity is independently required.
        newIds=np.arange(len(fixed),nn)
        clearance=g.clearance(p.reshape(len(z),nn,3)[:,newIds].reshape(-1,3))[0]
        if len(clearance) and clearance.min() < -1e-8:raise RuntimeError("New interior node inside solid")
        report=dict(nodes=len(p),sourceNodes=len(points),sourcePrisms=len(prisms),hexes=len(H),wedges=len(W),mixedCells=len(W)+len(H),
            sourceVolume=before,mixedVolume=after,nodeReduction=1-len(p)/len(points),reduction=1-(len(H)+len(W))/len(prisms),
            minimumDeterminant=aggregate("minimumDeterminant",np.min),minimumQuality=aggregate("quality",np.min),
            minimumMetricQuality=aggregate("metricQuality",np.min),minimumScaledJacobian=aggregate("scaledJacobian",np.min),
            maximumSkewness=aggregate("skewness",np.max),ringStrips=audits)
        report["shapeGate"]=bool(report["minimumDeterminant"]>0 and report["minimumMetricQuality"]>=.08 and report["minimumScaledJacobian"]>=.08 and report["maximumSkewness"]<=.985)
        return HybridSweep(p,nn,z,T,Q,np.empty(0,int),np.empty((0,2),int),h,w,report)
