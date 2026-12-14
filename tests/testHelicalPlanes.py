"""Analytic helical derivative and volume checks on the actual 004 section."""
import json
from pathlib import Path
import numpy as np
from numericalResearch.geometry import FluidDomain, StructuralDomain, Cylinder, HelicalWire
from numericalResearch.solvers import HelicalSection, HelicalPlaneSettings, HelicalFlowElements

def test_mapped_helical_planes():
    d=json.loads((Path(__file__).resolve().parents[1]/"benchmarks/004_heated_wrapped_pin/referenceSection.json").read_text())
    s=HelicalSection(d["points"],d["cells"],d["edges"],d["tags"])
    L=.0508
    pin=StructuralDomain("pin",Cylinder(.00381),L)
    wire=StructuralDomain("wire",HelicalWire(.00446,.0015,L,pinRadius=.00381,junctionFill=.7),L)
    duct=FluidDomain("duct",Cylinder(.00561),L)
    g=duct-(pin+wire)
    for n in (5,9,17,65):
        m=HelicalPlaneSettings(s,n,L).generate(g);f=HelicalFlowElements(m,L)
        assert f.minimumMappedDeterminant>0
        assert np.max(np.abs(f.grad(np.ones(f.n))))<1e-10
        assert np.allclose(f.grad(f.points[:,2]),[0,0,1],atol=1e-10)
        # A scalar which is x in the reference coordinates has physical
        # axial derivative kappa*q_y; verify the transform at quadrature.
        q=np.tile(s.points,(n,1)); grad=f.grad(q[:,0])
        assert np.allclose(grad[...,2],2*np.pi/L*f.at(q[:,1]),atol=1e-10)
        p=s.points[s.cells];a=p[:,1]-p[:,0];b=p[:,2]-p[:,0]
        assert np.isclose(f.W.sum(),.5*np.sum(a[:,0]*b[:,1]-a[:,1]*b[:,0])*L,rtol=1e-12)
        assert np.allclose(f.W.sum(),m.metrics["sectionSpan"][1]*.5*np.sum(a[:,0]*b[:,1]-a[:,1]*b[:,0]),rtol=1e-12)
