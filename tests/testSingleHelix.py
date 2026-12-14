"""Single-helix mesh quality and frozen-SST transport distinction."""
import numpy as np
from numericalResearch import Model, Water
from numericalResearch.geometry import FluidDomain, StructuralDomain, Cylinder, HelicalWire
from numericalResearch.meshing import SingleHelixMeshSettings, qualityDiagnostics
from numericalResearch.solvers import IncompressibleSolver, Boundary, PrescribedSST
from numericalResearch.meshing import SectionMesh

def test_single_helix_full_pitch():
    L=.0508
    pin=StructuralDomain("pin",Cylinder(.00381),L)
    wire=StructuralDomain("wire",HelicalWire(.00446,.0015,L,pinRadius=.00381,junctionFill=.7),L)
    duct=FluidDomain("duct",Cylinder(.00561),L)
    model=Model(duct-(pin+wire),Water())
    mesh=model.generateMesh(SingleHelixMeshSettings())
    q=qualityDiagnostics(mesh)
    assert q["quality"].min()>.3 and q["minimumDeterminant"].min()>0
    assert mesh.faceTopology().componentCount==1
    assert mesh.cellCount<=45000 and mesh.metrics["offsetDistanceMin"]>0
    assert all(len(mesh.surface(name).facets)>0 for name in ("inlet","outlet","pin","wire","duct"))
    n=mesh.metrics["sectionNodeCount"]
    assert np.allclose(mesh.points[:n,:2],mesh.points[-n:,:2],atol=1e-12)
    assert np.isclose(mesh.points[-1,2],L)

def test_prescribed_sst_retains_k_omega():
    mesh=SectionMesh.fromArrays([[0.,0.],[1.,0.],[1.,1.],[0.,1.]],[[0,1,2],[0,2,3]])
    mesh.bindSurfaces((),{"boundary":mesh.boundaryEdges})
    solver=IncompressibleSolver(mesh,{"boundary":Boundary(velocity=(0.,0.),temperature=300.)},Water(),PrescribedSST())
    initial=solver.initial(k=.01,omega=2.)
    result=solver.step(initial,.01)
    assert np.array_equal(result.state.k,initial.k) and np.array_equal(result.state.omega,initial.omega)
    assert result.converged
