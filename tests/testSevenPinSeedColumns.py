"""Exercise independent inflation at several wire phases on the example bundle."""
import numpy as np
import pytest
from numericalResearch.geometry import RingPositionGrid, FluidDomain, StructuralDomain, Cylinder, HelicalWire, PolygonSurface, AxisPlane
from numericalResearch.meshing import PlanarMeshSettings, MeshLayerSettings, PrismMeshSettings, SurfaceSeed, InflationZone, RefinementSettings
from numericalResearch import Model, Water

def make_model(length):
    grid=RingPositionGrid(.0127,1,-30.)
    duct=FluidDomain("duct",PolygonSurface(.01905*np.cos(np.pi/6),6),length)
    geometry=duct; pins=[]; wires=[]
    for ring,pos in grid.addresses():
        xy=grid.xy(ring,pos)
        pin=StructuralDomain(f"pin-{ring}-{pos}",Cylinder(.00381,xy),length)
        wire=StructuralDomain(f"wire-{ring}-{pos}",HelicalWire(.00446,.0015,.0762,axisCenter=xy,pinRadius=.00381,junctionFill=1.),length)
        geometry=geometry-(pin+wire); pins.append(pin); wires.append(wire)
    opts=dict(size=.0012,algorithm="fitted",chordTolerance=2e-5,
        surfaceSeeds=tuple([SurfaceSeed(duct,pointsPerFace=16)]+[SurfaceSeed(p,circumferentialPoints=32) for p in pins]+[SurfaceSeed(w,circumferentialPoints=12) for w in wires]),
        inflation=tuple(InflationZone.fromThickness(w.name,.00005,3,growth=1.35,tangentialSpacing=.00035) for w in wires),
        refinement=RefinementSettings(iterations=1,maxCollapses=10,maxSplits=30,maxSmooth=100,maxFlips=30),
        minimumGapCells=2,maximumGapCells=4,minQuality=.99)
    return Model(geometry,Water()),opts

@pytest.mark.parametrize("phase",[0,60,120,180])
def test_wire_phases(phase):
    model,opts=make_model(.0762)
    mesh=model.generateMesh(PlanarMeshSettings(**opts,plane=AxisPlane("z",.0762*phase/360)))
    assert mesh.metrics["minimumTriangleArea"]>0
    assert not mesh.metrics["qualityTargetMet"]
    assert len(mesh.metrics["inflationZones"])==7
    assert all(z["requestedSurface"].startswith("wire-") and z["acceptedColumns"]>0 for z in mesh.metrics["inflationZones"])
    assert len(mesh.metrics["protectedNodeIds"])==sum(z["acceptedColumns"]*z["layers"] for z in mesh.metrics["inflationZones"])

def test_short_layer_sweep():
    model,opts=make_model(.0762/360)
    layers=model.generateMesh(MeshLayerSettings(**opts,axialPlanes=3))
    mesh=model.generateMesh(PrismMeshSettings(layers,minQuality=.99))
    assert mesh.metrics["minimumJacobian"]>0 and not mesh.metrics["qualityTargetMet"]
    assert len(layers.layers)>=3
