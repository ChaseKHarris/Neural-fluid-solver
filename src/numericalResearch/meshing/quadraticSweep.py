"""Conforming mixed Q8×P2/T6×P2 volume mesh on an exact screw map.

Cell and face keys include all midside field nodes. Volume geometry is evaluated
from the curved transverse map followed by an exact rotation, not a 24/18-node
polynomial fit to the helix. The supplied section describes a single circular
duct; independently translating multiple patches is not supported here.
"""
from dataclasses import dataclass
import hashlib
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from .circularOffset import buildSweptSection
from .quadraticBasis import certifyQ8,certifyT6

@dataclass(frozen=True)
class QuadraticSurface:
    facets: np.ndarray
    @property
    def nodeIds(self):return np.unique(self.facets)

def padFaces(faces,width=9):
    return np.array([np.pad(f,(0,width-len(f)),mode="edge") for f in faces],int)

class QuadraticTopology:
    def __init__(self,faces,owner,neighbor,local,cellCount):
        self.faces=padFaces(faces);self.owner=np.array(owner);self.neighbor=np.array(neighbor)
        self.local=np.asarray(local,int);self.keys=[tuple(sorted(set(f))) for f in self.faces]
        self._lookup={k:i for i,k in enumerate(self.keys)}
        self.boundaryIds=np.flatnonzero(self.neighbor<0);self.internalIds=np.flatnonzero(self.neighbor>=0)
        i=self.internalIds;a=self.owner[i];b=self.neighbor[i]
        self.componentCount=connected_components(coo_matrix((np.ones(len(a)),(a,b)),shape=(cellCount,cellCount)),directed=False,return_labels=False)
    def faceIds(self,facets,boundaryOnly=False):
        ids=np.array([self._lookup[tuple(sorted(set(f)))] for f in facets],int)
        if boundaryOnly and np.any(self.neighbor[ids]>=0):raise ValueError("Expected boundary faces")
        return ids

class QuadraticSweepMesh:
    cellType="quadraticSweep"
    geometryFingerprint=None
    def __init__(self,section,elementZ,*,active=None,periodicAngle=None):
        self.section={k:np.asarray(v).copy() for k,v in section.items()}
        self.elementZ=np.asarray(elementZ,float).copy()
        if (len(section["quads"]) and np.min(certifyQ8(section["points"],section["quads"]))<=0) or (len(section["tri"]) and np.min(certifyT6(section["points"],section["tri"]))<=0):
            raise ValueError("Nonpositive section Jacobian")
        v=buildSweptSection(section,self.elementZ)
        self.points=v["points"];self.fieldZ=v["fieldZ"];self.hex24=v["hex24"];self.wedge18=v["wedge18"];self.nSection=len(section["points"])
        if active is not None:
            # A conforming step removes whole swept elements, never collapses
            # a cell or changes the quadratic interpolation/geometry map.
            for name,sec in (("hex24","quads"),("wedge18","tri")):
                c=getattr(self,name);corners=self.section["points"][self.section[sec][:,:self.section[sec].shape[1]//2]]
                keep=np.asarray(active(corners,(self.elementZ[:-1]+self.elementZ[1:])/2),bool)
                if keep.shape!=(len(self.elementZ)-1,len(corners)):raise ValueError("Invalid active mask")
                setattr(self,name,c[keep.ravel()])
        self.cells=np.vstack((self.hex24,np.pad(self.wedge18,((0,0),(0,6)),mode="constant") if not len(self.wedge18) else np.pad(self.wedge18,((0,0),(0,6)),mode="edge")))
        self.widths=np.r_[np.full(len(self.hex24),8,int),np.full(len(self.wedge18),6,int)]
        self.metrics={"method":"quadratic_screw_volume","sectionNodeCount":self.nSection,"axialStations":len(self.fieldZ)}
        used=np.unique(self.cells)
        if active is None and len(used)!=len(self.points):raise ValueError("Inactive mesh nodes")
        remap=np.full(len(self.points),-1,int);remap[used]=np.arange(len(used))
        self.sectionIds=used%self.nSection
        self.stationIds=used//self.nSection
        self.points=self.points[used];self.cells=remap[self.cells]
        self.hex24=remap[self.hex24];self.wedge18=remap[self.wedge18]
        self.activeStep=active is not None
        self.periodicAngle=periodicAngle
        self.periodicSurfaceNames=("cyclicStart","cyclicEnd") if periodicAngle is not None else ()
        self._topology,self._surfaces=self._buildTopology()
        if self._topology.componentCount!=1:raise ValueError("Disconnected volume")

    def _buildTopology(self):
        faces=[];owner=[];neighbor=[];local=[];known={}
        wall={tuple(sorted(e[:2])):str(tag) for e,tag in zip(self.section["edges"],self.section["tags"])}
        tags={}
        for i,(row,n) in enumerate(zip(self.cells,self.widths)):
            c=row[:3*n].reshape(3,n);nc=n//2
            fs=[c[0],c[2]]+[c[:,[j,(j+1)%nc,j+nc]].ravel() for j in range(nc)]
            for j,f in enumerate(fs):
                key=tuple(sorted(f))
                if key in known:
                    k=known[key]
                    if neighbor[k]>=0:raise ValueError("Nonmanifold quadratic face")
                    neighbor[k]=i
                    continue
                k=len(faces);known[key]=k;faces.append(f);owner.append(i);neighbor.append(-1);local.append(j)
                if j==0 and np.all(self.stationIds[f]==0):tags[k]="inlet"
                elif j==1 and np.all(self.stationIds[f]==len(self.fieldZ)-1):tags[k]="outlet"
                elif j>=2:
                    e=tuple(sorted((self.sectionIds[c[0,[j-2,(j-1)%nc]]]).tolist()))
                    if e in wall:tags[k]=wall[e]
        topo=QuadraticTopology(faces,owner,neighbor,local,len(self.cells))
        patches={}
        for k in topo.boundaryIds:
            if k not in tags:
                if not self.activeStep:raise ValueError("Unmatched exterior face")
                tags[k]="stepShoulders" if topo.local[k]<2 else "stepWall"
                if self.periodicAngle is not None and topo.local[k]>=2:
                    xy=self.points[topo.faces[k],:2];angle=np.arctan2(xy[:,1],xy[:,0])
                    if np.max(abs(angle))<1e-9:tags[k]="cyclicStart"
                    elif np.max(abs(angle-self.periodicAngle))<1e-9:tags[k]="cyclicEnd"
            patches.setdefault(tags[k],[]).append(topo.faces[k])
        if self.periodicSurfaceNames:
            first,last=(np.asarray(patches[k]) for k in self.periodicSurfaceNames)
            if len(first)!=len(last):raise ValueError("Unequal cyclic face counts")
            def rz(f):
                p=self.points[np.unique(f)];return np.array(sorted(map(tuple,np.round(np.column_stack((np.linalg.norm(p[:,:2],axis=1),p[:,2])),12))))
            if not np.array_equal(rz(first),rz(last)):raise ValueError("Cyclic faces do not match")
        return topo,{k:np.asarray(v) for k,v in patches.items()}

    @property
    def nodeCount(self):return len(self.points)
    @property
    def cellCount(self):return len(self.cells)
    @property
    def surfaceNames(self):return tuple(self._surfaces)
    def nodeCoordinates(self,ids):return self.points[ids]
    def faceTopology(self):return self._topology
    def surface(self,*names):return QuadraticSurface(np.vstack([self._surfaces[n] for n in names]))
    def fingerprint(self):
        h=hashlib.sha256()
        for a in (self.points,self.cells,self.widths,self.elementZ,np.asarray(self.section["pitch"])):
            h.update(np.ascontiguousarray(a).tobytes())
        for n in sorted(self._surfaces):h.update(n.encode());h.update(self._surfaces[n].tobytes())
        return h.hexdigest()
