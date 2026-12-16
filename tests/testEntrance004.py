import json
import os
from pathlib import Path
import subprocess
import sys
import numpy as np
from numericalResearch.meshing.axialGrading import gradedStations, partitionAxialFacets

ROOT=Path(__file__).resolve().parents[1]
H=ROOT/'benchmarks/meshConvergence004'


def test_phase_spacing_and_breaks():
    pitch=.0508
    for order in (1,2):
        for intervals in (18,36,72):
            base=np.linspace(0,pitch,intervals//order+1)
            old=np.sort(np.r_[base,base[1]*np.array([1/64,1/16,1/4])])
            np.testing.assert_array_equal(gradedStations(pitch,pitch,intervals,order),old)
            z=gradedStations(3*pitch,pitch,intervals,order,(2*pitch,))
            assert 2*pitch in z
            assert np.diff(z).max() <= pitch*order/intervals*(1+1e-12)
            j=np.where(z==2*pitch)[0][0]
            np.testing.assert_allclose(z[j]-z[j-1],z[j+1]-z[j])


def test_entrance_geometry_and_boundary_partition():
    # Both real section meshes with unchanged pitch, complete patch coverage,
    # identical 1-pitch heated area and no heat applied upstream.
    code="""
import numpy as np
import run as r
for family in ('legacy','quadratic'):
    m=r.build(family,0,18,'wall_inlet_graded')
    assert np.isclose(m.fieldZ[-1],2*r.PITCH)
    assert r.HEATED_START in m.fieldZ
    pin=m.surface('pin').facets; lead=m.surface('pinEntrance').facets
    assert np.min(m.points[pin,2])>=r.HEATED_START-1e-12
    assert np.max(m.points[lead,2])<=r.HEATED_START+1e-12
    names=('inlet','outlet','pin','pinEntrance','wire','duct')
    ids=np.concatenate([m.faceTopology().faceIds(m.surface(n).facets,True) for n in names])
    np.testing.assert_array_equal(np.sort(ids),m.faceTopology().boundaryIds)
    np.testing.assert_allclose(m.points[:m.nSection,:2],m.points[-m.nSection:,:2],atol=1e-14)
"""
    subprocess.run([sys.executable,'-c',code],cwd=H,env=dict(os.environ,NR_004_CASE=str(H/'caseEntrance1.json')),check=True)
    orig=json.loads((H/'case.json').read_text())
    for count in (1,2):
        v=json.loads((H/f'caseEntrance{count}.json').read_text())
        assert v['material']==orig['material']
        assert v['geometry'].pop('length_m')==orig['geometry']['pitch_m']*(count+1)
        assert v['boundary'].pop('pinHeatingStart_m')==orig['geometry']['pitch_m']*count
        assert v['boundary']==orig['boundary']
        assert v['geometry']=={k:x for k,x in orig['geometry'].items() if k!='length_m'}
