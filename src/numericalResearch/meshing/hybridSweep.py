"""Phase-qualified structured quad recombination of existing swept pin blocks.

Keep every physical node, wall edge and stationary interface. Pair only
triangles in the same radial strip; leave the coarse core and unpairable
junctions as wedges. This is a separate mesh candidate, not a CFD mesh API.
"""
from dataclasses import dataclass
import numpy as np
from numpy.typing import NDArray
from scipy.optimize import linear_sum_assignment
from .sweptHex import sweptHexQuality
from .quality import prismQuality

Array=NDArray[np.float64]
Ids=NDArray[np.int64]


def sweepCells(section: Ids,n: int,nz: int) -> Ids:
    return (np.column_stack((section,section+n))[:,None,:]+np.arange(nz)[None,:,None]*n).reshape(-1,2*section.shape[1])


def sectionBoundary(tri: Ids,quad: Ids) -> Ids:
    edges=np.vstack([np.column_stack((e[:,j],e[:,(j+1)%e.shape[1]]))
                     for e in (tri,quad) for j in range(e.shape[1])])
    keys,count=np.unique(np.sort(edges,axis=1),axis=0,return_counts=True)
    if np.any(count>2):raise ValueError("Nonmanifold mixed section")
    return keys[count==1]


@dataclass(frozen=True)
class HybridSweep:
    points: Array
    sectionNodes: int
    stations: Array
    triangles: Ids
    quads: Ids
    wedgeSources: Ids
    hexSources: Ids
    hexQuality: dict
    wedgeQuality: dict
    report: dict

    @property
    def wedges(self):return sweepCells(self.triangles,self.sectionNodes,len(self.stations)-1)
    @property
    def hexes(self):return sweepCells(self.quads,self.sectionNodes,len(self.stations)-1)


@dataclass(frozen=True)
class QuadRecombination:
    minimumScaledJacobian: float=.08
    minimumMetricQuality: float=.08
    maximumSkewness: float=.985

    def __post_init__(self):
        if not 0<self.minimumScaledJacobian<=1 or not 0<self.minimumMetricQuality<=1 or not 0<self.maximumSkewness<1:
            raise ValueError("Invalid independent hex shape gates")

    @staticmethod
    def _cycle(a: Ids,b: Ids) -> tuple[int,...]:
        # Remove common oriented diagonal; remaining edges form a CCW quad.
        edges=[(int(x),int(y)) for t in (a,b) for x,y in zip(t,np.roll(t,-1))]
        sides=[(x,y) for x,y in edges if (y,x) not in edges]
        if len(sides)!=4:raise ValueError("Expected two adjacent oriented triangles")
        nxt=dict(sides);start=min(nxt);result=[start]
        for _ in range(3):result.append(nxt[result[-1]])
        if nxt[result[-1]]!=start or len(set(result))!=4:raise ValueError("Invalid quad cycle")
        return tuple(result)

    def generate(self,points: Array,prisms: Ids,ringNodes: tuple[Ids,...],
                 axes: Array,spacing: Array) -> HybridSweep:
        z=np.unique(points[:,2]);nz=len(z)-1;n=len(points)//len(z)
        if nz<1 or n*len(z)!=len(points):raise ValueError("Expected matching axial node layers")
        tri=prisms.reshape(-1,nz,6)[:,0,:3]
        if not np.array_equal(sweepCells(tri,n,nz),prisms):raise ValueError("Expected triangle-major prism sweep")
        if axes.shape!=(len(prisms),3,3) or spacing.shape!=(len(prisms),3):
            raise ValueError("Independent source metric must accompany every prism")
        axes=axes.reshape(len(tri),nz,3,3);spacing=spacing.reshape(len(tri),nz,3)
        selected=[];quadRows=[];audits=[]
        nodeRow=np.full(n,-1,int);nodeRing=np.full(n,-1,int)
        for k,ids in enumerate(ringNodes):
            for j,row in enumerate(ids):nodeRow[row]=j;nodeRing[row]=k
        for k,ids in enumerate(ringNodes):
            for j in range(len(ids)-1):
                mask=np.all(nodeRing[tri]==k,axis=1)&(nodeRow[tri].min(axis=1)==j)&(nodeRow[tri].max(axis=1)==j+1)
                local=np.flatnonzero(mask);left=local[np.sum(nodeRow[tri[local]]==j,axis=1)==2]
                right=local[np.sum(nodeRow[tri[local]]==j+1,axis=1)==2]
                rightMap={}
                for h,b in enumerate(right):
                    for u,v in zip(tri[b],np.roll(tri[b],-1)):
                        if nodeRow[u]!=nodeRow[v]:rightMap[tuple(sorted((u,v)))]=h
                candidates=[]
                for i,a in enumerate(left):
                    for u,v in zip(tri[a],np.roll(tri[a],-1)):
                        if nodeRow[u]==nodeRow[v]:continue
                        h=rightMap.get(tuple(sorted((u,v))))
                        if h is not None:candidates.append((i,h,self._cycle(tri[a],tri[right[h]])))
                weight=np.full((len(left),len(right)+len(left)),-1e6)
                weight[:,len(right):]=0.
                feasible={};reject=dict(determinant=0,scaledJacobian=0,metric=0,skewness=0)
                # Each candidate is tested over every actual slab. Use both
                # prescribed source triangle metrics, never fit axes to the hex.
                for start in range(0,len(candidates),64):
                    batch=candidates[start:start+64]
                    qc=np.asarray([q for _,_,q in batch],int)
                    aa=np.asarray([left[i] for i,_,_ in batch]);bb=np.asarray([right[h] for _,h,_ in batch])
                    volume=sweepCells(qc,n,nz)
                    qa=sweptHexQuality(points,volume,axes[aa].reshape(-1,3,3),spacing[aa].reshape(-1,3))
                    qb=sweptHexQuality(points,volume,axes[bb].reshape(-1,3,3),spacing[bb].reshape(-1,3))
                    qa["metricQuality"]=np.minimum(qa["metricQuality"],qb["metricQuality"])
                    for l,(i,h,q) in enumerate(batch):
                        sl=slice(l*nz,(l+1)*nz);v={key:float(val[sl].min()) for key,val in qa.items()}
                        v["skewness"]=float(qa["skewness"][sl].max())
                        reasons=(v["minimumDeterminant"]<=0,v["scaledJacobian"]<self.minimumScaledJacobian,
                                 v["metricQuality"]<self.minimumMetricQuality,v["skewness"]>self.maximumSkewness)
                        if any(reasons):
                            for key,bad in zip(reject,reasons):reject[key]+=int(bad)
                            continue
                        # Cardinality first; quality tie-break. One match
                        # per inner/outer triangle enforces no overlap.
                        weight[i,h]=10000+v["metricQuality"]+v["scaledJacobian"]
                        feasible[i,h]=q
                count=0
                if len(left):
                    rr,cc=linear_sum_assignment(weight,maximize=True)
                    for i,h in zip(rr,cc):
                        if (i,h) not in feasible:continue
                        selected.append((left[i],right[h]));quadRows.append(feasible[i,h]);count+=1
                audits.append(dict(ring=k,strip=j,sourceTriangles=len(local),quads=count,
                                   rejectedTests=reject,candidatePairs=len(candidates)))
        pairs=np.asarray(selected,int).reshape(-1,2);quads=np.asarray(quadRows,int).reshape(-1,4)
        keep=np.ones(len(tri),bool);keep[pairs.ravel()]=False
        remaining=tri[keep];source=np.flatnonzero(keep)
        if not np.array_equal(sectionBoundary(remaining,quads),sectionBoundary(tri,np.empty((0,4),int))):
            raise RuntimeError("Mixed sweep boundary mismatch")
        if not np.array_equal(np.unique(np.r_[remaining.ravel(),quads.ravel()]),np.arange(n)):
            raise RuntimeError("Mixed sweep lost an active node")
        hexes=sweepCells(quads,n,nz);wedges=sweepCells(remaining,n,nz)
        h=sweptHexQuality(points,hexes,axes[pairs[:,0]].reshape(-1,3,3),spacing[pairs[:,0]].reshape(-1,3))
        if len(hexes):
            other=sweptHexQuality(points,hexes,axes[pairs[:,1]].reshape(-1,3,3),spacing[pairs[:,1]].reshape(-1,3))
            h["metricQuality"]=np.minimum(h["metricQuality"],other["metricQuality"])
        w=prismQuality(points,wedges) if len(wedges) else {"measure":np.empty(0),"quality":np.empty(0),"minimumDeterminant":np.empty(0),"scaledJacobian":np.empty(0)}
        before=float(prismQuality(points,prisms)["measure"].sum());after=float(h["measure"].sum()+w["measure"].sum())
        if not np.isclose(before,after,rtol=1e-10,atol=1e-18):raise RuntimeError("Mixed sweep volume changed")
        report=dict(nodes=len(points),sourcePrisms=len(prisms),hexes=len(hexes),wedges=len(wedges),
            mixedCells=len(hexes)+len(wedges),sourceVolume=before,mixedVolume=after,
            reduction=1-(len(hexes)+len(wedges))/len(prisms),ringStrips=audits,
            hexQuality={key:dict(min=float(v.min()),median=float(np.median(v)),max=float(v.max()))
                        for key,v in h.items() if len(v)},
            note="Hex cells satisfy independent hex gates; unconverted wedges retain source quality. Not a qualified mixed CFD mesh.")
        return HybridSweep(points,n,z,remaining,quads,source,pairs,h,w,report)
