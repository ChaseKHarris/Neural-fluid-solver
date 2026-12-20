import numpy as np
from numericalResearch.diagnostics.annulusFieldComparison import AnnulusField,compareAnnulusFields
from numericalResearch.meshing.quadraticStep import steppedQuadraticMesh


def _field(nt):
    m,r,z=steppedQuadraticMesh(.00762,.01016,.0127,.01016,.01524,.0762,nr=3,nz=4,nt=nt)
    x,y,Z=m.points.T
    u=np.column_stack((x-y,y+Z,Z+x));T=2*x+3*y+Z
    return AnnulusField(dict(points=m.points,cells=m.cells,widths=m.widths,velocity=u,temperature=T,r=r,z=z,
        sectionPoints=m.section['points'],quads=m.section['quads'],tri=m.section['tri']))


def testFullAnnulusFieldPhysicalInterpolation():
    a,b=_field(8),_field(12)
    for x,y in ((a,a),(a,b),(b,a)):
        result=compareAnnulusFields(x,y,chunk=128)
        assert result['velocityL2']<1e-10
        assert result['temperatureL2']<1e-10
        assert result['excludedVolumeFraction']<.01
