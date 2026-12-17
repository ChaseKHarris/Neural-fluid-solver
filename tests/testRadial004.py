"""Benchmark 004 radial refinement changes only the inflation discretization."""
from pathlib import Path

import numpy as np

BENCHMARK = Path(__file__).resolve().parents[1] / 'benchmarks' / 'meshConvergence004'


def test_radial_mesh_controls_and_quadratic_transfer(monkeypatch):
    monkeypatch.syspath_prepend(str(BENCHMARK))
    from radial004 import audit_layers, temperature_profiles, transfer_initializer
    from run import Tin, build

    meshes = [
        build('quadratic', 0, 18, 'wall_inlet_graded', radial_layers=layers)
        for layers in (5, 7, 9)
    ]
    baseline, medium, fine = meshes
    assert baseline.fingerprint() == build('quadratic', 0, 18, 'wall_inlet_graded').fingerprint()
    audits = [audit_layers(mesh) for mesh in meshes]
    for key in ('wallAndAngularHash','coreGeometryHash','axialHash'):
        assert len({audit[key] for audit in audits}) == 1
    first = [audit['groups']['pin']['firstCornerStep_um'][1] for audit in audits]
    points = [audit['groups']['pin']['fieldPointsWithin100um'][1] for audit in audits]
    assert np.all(np.diff(first)<0)
    assert np.all(np.diff(points)>0)
    assert all(audit['minimumQ8JacobianCertificate_m2']>0 for audit in audits)
    assert all(audit['minimumT6JacobianCertificate_m2']>0 for audit in audits)

    for source,target in ((baseline,medium),(medium,fine)):
        xy = source.section['points']
        affine = np.column_stack((xy,np.ones(len(xy))))[None]
        transfer = transfer_initializer(source.section,target.section,affine)[0]
        np.testing.assert_allclose(transfer[:,:2],target.section['points'],rtol=0,atol=1e-13)
        np.testing.assert_allclose(transfer[:,2],1.,rtol=0,atol=1e-13)

    # A field affine in co-rotating X and physical Z is reproduced identically
    # by every mapped Q8×P2 mesh at the shared sample locations.
    def profiles(mesh):
        temperature = Tin + 100*mesh.section['points'][None,:,0] + 20*mesh.fieldZ[:,None]
        return temperature_profiles(mesh,temperature.ravel(),Tin)

    reference = profiles(baseline)
    for mesh in (medium,fine):
        measured = profiles(mesh)
        assert reference['distance_um'] == measured['distance_um']
        for a,b in zip(reference['profiles'],measured['profiles']):
            assert a['theta_deg'] == b['theta_deg'] and a['zOverL'] == b['zOverL']
            np.testing.assert_allclose(a['rise_K'], b['rise_K'], atol=1e-9, rtol=0)
