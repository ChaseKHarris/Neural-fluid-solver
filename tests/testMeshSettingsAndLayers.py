"""Model-owned mesh settings and cell-wise plot regression."""
import numpy as np
import matplotlib.pyplot as plt
import pytest
from numericalResearch import Model, Water
from numericalResearch.geometry import FluidDomain, StructuralDomain, PolygonSurface, Cylinder, HelicalWire
from numericalResearch.meshing import (PlanarMeshSettings, MeshLayerSettings, PrismMeshSettings,
    RefinementSettings, SurfaceSeed, InflationZone, qualityDiagnostics)


def test_layer_stack_and_quality_plots():
    length = .0005
    duct = FluidDomain("duct", PolygonSurface(.01, 6), length)
    pin = StructuralDomain("pin", Cylinder(.002), length)
    wire = StructuralDomain("wire", HelicalWire(.0024, .0008, .04,
        pinRadius=.002, junctionFill=1.), length)
    model = Model(duct - (pin + wire), Water())
    common = dict(size=.001, surfaceSeeds=(SurfaceSeed(wire, circumferentialPoints=16),),
        inflation=(InflationZone.fromThickness("wire", .00002, 2, tangentialSpacing=.0003),),
        refinement=RefinementSettings(iterations=0), chordTolerance=1e-5)
    layer = model.generateMesh(PlanarMeshSettings(**common, algorithm="fitted"))
    assert layer.metrics["inflationZones"][0]["requestedSurface"] == "wire"
    plt.close(layer.plot(mode="quality", colorbar=True))
    stack = model.generateMesh(MeshLayerSettings(**common, axialPlanes=3))
    assert len(stack.layers) == 3
    mesh = model.generateMesh(PrismMeshSettings(stack))
    assert np.array_equal(mesh.points, np.vstack([x.nodeCoordinates(np.arange(x.nodeCount)) for x in stack.layers]))
    assert np.all(qualityDiagnostics(mesh)["minimumDeterminant"] > 0)
    plt.close(mesh.plot(mode="quality", transparentAbove=.8))
    plt.close(mesh.plot(mode="quality", layer=1))
