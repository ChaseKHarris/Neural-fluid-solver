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
        for layers in (5, 7, 8, 9)
    ]
    baseline = meshes[0]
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

    for source,target in zip(meshes,meshes[1:]):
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
    for mesh in meshes[1:]:
        measured = profiles(mesh)
        assert reference['distance_um'] == measured['distance_um']
        for a,b in zip(reference['profiles'],measured['profiles']):
            assert a['theta_deg'] == b['theta_deg'] and a['zOverL'] == b['zOverL']
            np.testing.assert_allclose(a['rise_K'], b['rise_K'], atol=1e-9, rtol=0)


def test_local_axial_refinement_preserves_existing_stations(monkeypatch):
    monkeypatch.syspath_prepend(str(BENCHMARK))
    from radial004 import audit_layers
    from run import build
    from numericalResearch.meshing.axialGrading import gradedStations

    z = gradedStations(0.1, 0.1, 18, 2)
    zf = gradedStations(0.1, 0.1, 18, 2, inletRefinements=2)
    np.testing.assert_array_equal(zf[[0, *range(3, len(zf))]], z)
    np.testing.assert_allclose(zf[1:3], z[1]*np.array([.25,.5]))
    coarse = build('quadratic', 0, 18, 'wall_inlet_graded', radial_layers=9)
    finer = build('quadratic', 0, 18, 'wall_inlet_graded', radial_layers=9,
                  inlet_refinements=2)
    assert coarse.nSection == finer.nSection
    assert len(finer.fieldZ) == len(coarse.fieldZ) + 4
    a, b = audit_layers(coarse), audit_layers(finer)
    assert a['wallAndAngularHash'] == b['wallAndAngularHash']
    assert a['coreGeometryHash'] == b['coreGeometryHash']
    assert a['axialHash'] != b['axialHash']


def test_warm_initializer_combined_axial_and_radial_refinement(monkeypatch,tmp_path):
    from types import SimpleNamespace
    monkeypatch.syspath_prepend(str(BENCHMARK))
    from run import build, initial, Tin

    coarse=build('quadratic',0,18,'wall_inlet_graded',radial_layers=9)
    fine=build('quadratic',0,24,'wall_inlet_graded',radial_layers=10)
    seed=tmp_path/'seed.npz'
    # Pressure field affine in z is exactly represented by both transfers.
    np.savez(seed,points=coarse.points,velocity=np.tile([0.,0.,1.],(coarse.nodeCount,1)),
             pressure=1.+20*coarse.points[:,2])
    from dataclasses import dataclass
    @dataclass
    class Initial:
        velocity: object
        pressure: object
    solver=SimpleNamespace(fe=SimpleNamespace(mesh=fine),
        bc=SimpleNamespace(fixed=lambda *args:(np.array([],int),np.empty((0,3)))),
        initial=lambda **kw:Initial(kw['velocity'],None))
    state=initial(solver,None,SimpleNamespace(warm=True,from_state=seed,
        family='quadratic',radial_layers=10))
    np.testing.assert_allclose(state.velocity[:,2],1.,atol=1e-12,rtol=0.)
    np.testing.assert_allclose(state.pressure,1.+20*fine.points[:,2],atol=1e-12,rtol=0.)
