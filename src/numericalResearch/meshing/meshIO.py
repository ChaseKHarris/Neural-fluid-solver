"""Versioned CSV mesh interchange. Geometry fingerprint and payload digests checked."""
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from .mesh import SectionMesh, VoxelMesh
from .mesh import TetMesh
from .mesh import PrismMesh
from .quality import prismQuality
from .topology import CellTopology, canonicalFaces
from numericalResearch.geometry.geometryIO import geometryFingerprint


def _digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
    return h.hexdigest()


def exportMesh(mesh,geometry,directory):
    """Write CSV node/element/surface data plus JSON manifest; no remeshing required."""
    fingerprint=geometryFingerprint(geometry)
    mesh.assertGeometry(geometry)
    directory=Path(directory); directory.mkdir(parents=True,exist_ok=False)
    if isinstance(mesh,SectionMesh):
        kind='triangle'; points=mesh.nodeCoordinates(np.arange(mesh.nodeCount)); elements=mesh.triangles; width=2; extra={'coordinate':float(mesh.coordinate),'axis':mesh.axis}
    elif isinstance(mesh,TetMesh):
        kind='tetrahedron'; points=mesh.points; elements=mesh.tetrahedra; width=3; extra={}
    elif isinstance(mesh,PrismMesh):
        kind="prism"; points=mesh.points; elements=mesh.prisms; width=4; extra={"trianglePadding":"repeat_last_node"}
    elif isinstance(mesh,VoxelMesh):
        kind='voxel'; points=None; elements=None; width=4; extra={'shape':list(mesh.occupied.shape)}
    else: raise TypeError('Unsupported mesh type')
    paths=[]
    def save(name,array,header,fmt):
        p=directory/name; np.savetxt(p,array,delimiter=',',header=header,comments='',fmt=fmt); paths.append(p)
    if kind=='voxel':
        for key in ('x','y','z'): save(key+'.csv',getattr(mesh,key),key,'%.17g')
        save('activeCells.csv',np.argwhere(mesh.occupied),'k,j,i','%d')
    else:
        save('nodes.csv',points,'x,y,z','%.17g'); save('elements.csv',elements,','.join('n'+str(i) for i in range(elements.shape[1])),'%d')
    p=directory/'surfaces.csv'
    with p.open('w',newline='') as f:
        writer=csv.writer(f); writer.writerow(['surface']+['n'+str(i) for i in range(width)])
        for name in mesh.surfaceNames:
            writer.writerows((name,*row) for row in mesh.surface(name).facets)
    paths.append(p)
    manifest=dict(schema='bundle-mesh-v2',units='m',indexBase=0,kind=kind,geometryFingerprint=fingerprint,nodeCount=mesh.nodeCount,metrics=mesh.metrics,surfaceNames=list(mesh.surfaceNames),approximate=bool(getattr(mesh,'_approximateSurfaces',False)),files={p.name:_digest(p) for p in paths},**extra)
    (directory/'mesh.json').write_text(json.dumps(manifest,indent=2,allow_nan=False)+'\n'); return directory


def importMesh(directory,geometry):
    """Verify geometry, file digests, index ranges and unstructured boundary partition."""
    directory=Path(directory); d=json.loads((directory/'mesh.json').read_text())
    if d['schema']!='bundle-mesh-v2' or d['units']!='m' or d['indexBase']!=0: raise ValueError('Unsupported mesh schema')
    if d['geometryFingerprint']!=geometryFingerprint(geometry): raise ValueError('Mesh geometry fingerprint mismatch')
    kind=d['kind']; expected={'surfaces.csv',*({'x.csv','y.csv','z.csv','activeCells.csv'} if kind=='voxel' else {'nodes.csv','elements.csv'})}
    if set(d['files'])!=expected: raise ValueError('Unexpected mesh files')
    for name,sha in d['files'].items():
        if _digest(directory/name)!=sha: raise ValueError('Mesh payload checksum mismatch: '+name)
    def load(name,dtype=float): return np.loadtxt(directory/name,delimiter=',',skiprows=1,dtype=dtype,ndmin=2)
    if kind=='voxel':
        axes=[load(k+'.csv').ravel() for k in ('x','y','z')]; shape=tuple(len(a)-1 for a in axes[::-1]); active=load('activeCells.csv',int)
        if any(not np.isfinite(a).all() or np.any(np.diff(a)<=0) for a in axes) or list(shape)!=d['shape'] or active.shape[1]!=3 or np.any(active<0) or np.any(active>=shape): raise ValueError('Invalid structured data')
        mask=np.zeros(shape,bool); mask[tuple(active.T)]=True
        if mask.sum()!=len(active): raise ValueError('Duplicate active cells')
        mesh=VoxelMesh(*axes,mask,d['metrics']); width=4
    elif kind=='prism':
        points=load('nodes.csv'); elements=load('elements.csv',int); width=4
        if points.shape[1]!=3 or not np.isfinite(points).all() or elements.shape[1]!=6 or np.any(elements<0) or np.any(elements>=len(points)): raise ValueError('Invalid wedge data')
        q=prismQuality(points,elements)
        if np.any(q['minimumDeterminant']<=0): raise ValueError('Invalid prism Jacobian')
        boundary=CellTopology.fromCells(elements,kind,len(points)).summary()[0]; mesh=PrismMesh(points,elements,boundary,d['metrics'])
    elif kind in ('triangle','tetrahedron'):
        points=load('nodes.csv'); elements=load('elements.csv',int); width=2 if kind=='triangle' else 3
        if points.shape[1]!=3 or not np.isfinite(points).all() or elements.shape[1]!=width+1 or np.any(elements<0) or np.any(elements>=len(points)): raise ValueError('Invalid node/element data')
        if kind=='triangle':
            from numericalResearch.geometry.planes import planeAxes
            k,uv=planeAxes(d['axis'])
            if not np.all(points[:,k]==d['coordinate']): raise ValueError('Invalid plane coordinates')
            local=points[:,list(uv)]; a,b,c=local[elements].transpose(1,0,2); measure=(b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(b[:,1]-a[:,1])*(c[:,0]-a[:,0])
            faces=((0,1),(1,2),(2,0))
        else:
            a,b,c,e=points[elements].transpose(1,0,2); measure=np.einsum('ij,ij->i',b-a,np.cross(c-a,e-a)); faces=((0,1,2),(0,1,3),(0,2,3),(1,2,3))
        if np.any(measure<=0): raise ValueError('Invalid element orientation/measure')
        boundary=CellTopology.fromCells(elements,kind,len(points)).summary()[0]
        mesh=SectionMesh(d['coordinate'],local,elements,boundary,d['metrics'],d['axis']) if kind=='triangle' else TetMesh(points,elements,boundary,d['metrics'])
    else: raise ValueError('Unsupported mesh kind')
    if mesh.nodeCount!=d['nodeCount']: raise ValueError('Node count mismatch')
    names=d['surfaceNames']; allowed={getattr(c,'patch',c.name) for c in geometry.components}|{'inlet','outlet','crop','left','right','bottom','top'}
    if len(names)!=len(set(names)) or not set(names)<=allowed: raise ValueError('Invalid surface registry')
    rows={n:[] for n in names}
    with (directory/'surfaces.csv').open(newline='') as f:
        reader=csv.reader(f); next(reader)
        for row in reader:
            if len(row)!=width+1 or row[0] not in rows: raise ValueError('Invalid surface row')
            rows[row[0]].append([int(v) for v in row[1:]])
    tags={n:np.asarray(a,dtype=int).reshape(-1,width) for n,a in rows.items()}
    allFacets=np.concatenate(list(tags.values())) if tags else np.empty((0,width),int)
    keys=canonicalFaces(allFacets) if kind=='prism' else np.sort(allFacets,axis=1)
    if np.any(allFacets<0) or np.any(allFacets>=mesh.nodeCount) or len(np.unique(keys,axis=0))!=len(allFacets): raise ValueError('Invalid/duplicate surface indices')
    if kind!='voxel' and names and not np.array_equal(np.unique(keys,axis=0),boundary): raise ValueError('Surface partition mismatch')
    if kind=='prism': mesh.boundaryFaces=allFacets
    mesh.bindSurfaces(geometry.components,tags,approximate=d['approximate'])
    mesh.geometryFingerprint = d['geometryFingerprint']
    from numericalResearch.geometry import Domain
    if isinstance(geometry, Domain):
        mesh.bindDomain(geometry)
    return mesh
