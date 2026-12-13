import numpy as np
from numericalResearch.geometry.helicalBundle import HelicalBundle
from numericalResearch.meshing.quality import prismQuality
from numericalResearch.meshing.mesh import PrismMesh
from numericalResearch.meshing.seededMesh import meshSeededVolume
from numericalResearch.meshing.seeds import BundleSeeds
from numericalResearch.meshing.inflation import InflationZone
from numericalResearch.meshing.meshIO import exportMesh,importMesh
from numericalResearch.meshing.quality import qualityDiagnostics


def testWedgeJacobian():
    tri=np.array([[0.,0.,0.],[1.,0.,0.],[.5,np.sqrt(3)/2,0.]])
    p=np.vstack((tri,tri+[0,0,1])); e=np.arange(6)[None,:]; q=prismQuality(p,e)
    assert np.allclose(q['quality'],1) and np.allclose(q['measure'],np.sqrt(3)/4)
    p[3:,:2]=-tri[:,:2]; q=prismQuality(p,e); assert q['minimumDeterminant'][0]<=0


def testPrismSweepRestart(tmp_path):
    g=HelicalBundle(.00762,.010944,1,.1016,.0185,wireDiameter=.0015,wireOverlap=.00015,wrapPitch=.1016,junctionFill=.5)
    s=BundleSeeds(fluidGapDivisor=6,axialPlanes=5)
    zone=InflationZone.fromThickness(g.pinAt(1,1).wire.name,36.4e-6,3,1.2,.00015)
    m=meshSeededVolume(g,(0,.001),s,[zone]); assert isinstance(m,PrismMesh) and m.prisms.shape[1]==6
    assert np.array_equal(np.unique(m.points[:,2]),np.linspace(0,.001,5))
    assert len(m.prisms)%4==0 and np.all(qualityDiagnostics(m)['minimumDeterminant']>0)
    assert sum(len(m.surface(n).facets) for n in m.surfaceNames)==len(m.boundaryFaces)
    r=importMesh(exportMesh(m,g,tmp_path/'mesh'),g); assert np.array_equal(r.prisms,m.prisms) and np.array_equal(r.points,m.points)
    for name in m.surfaceNames: assert np.array_equal(m.surface(name).facets,r.surface(name).facets)
