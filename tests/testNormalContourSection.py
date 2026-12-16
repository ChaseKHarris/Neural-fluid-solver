import numpy as np
from numericalResearch.geometry.components import Pin, Wire
from numericalResearch.meshing.normalContourSection import normalContourSection
from numericalResearch.meshing.quadraticBasis import auditQ8,certifyQ8

def testWrappedNormalContour():
    p=Pin('pin',(0.,0.),.00762,Wire('wire',.0015,.0508,overlap=.0001,junctionFill=.7))
    s=normalContourSection(p,.00561,sectors=48,layers=7,coreRows=6,ductLayers=4)
    assert certifyQ8(s['points'],s['quads']).min()>0
    assert auditQ8(s['points'],s['quads'])['scaled'].min()>.5
    assert set(s['tags'])=={'pin','wire','duct'}
    assert len(np.unique(s['quads']))==len(s['points'])
    assert np.allclose(np.linalg.norm(s['points'][s['edges'][s['tags']=='pin']],axis=-1),p.radius)
