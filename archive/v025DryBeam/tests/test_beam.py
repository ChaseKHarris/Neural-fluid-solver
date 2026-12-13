import unittest
from dataclasses import replace
import numpy as np
from beam import BeamConfig, BeamModel, Support
from run_benchmarks import BASE, F, pinned_step_reference, relative


class BeamTests(unittest.TestCase):
    def test_invalid_properties(self):
        for name, value in [('length',0), ('density',np.nan), ('elements',2.5), ('damping_ratio',1)]:
            with self.subTest(name=name), self.assertRaises(ValueError):
                replace(BASE, **{name:value})

    def test_rigid_body_supports_rejected(self):
        with self.assertRaises(ValueError):
            replace(BASE,left=Support.FREE,right=Support.PINNED)

    def test_cantilever_reactions(self):
        model = BeamModel(BASE)
        r = model.static(model.point_load(node=BASE.elements,force=F))
        self.assertAlmostEqual(r.reactions[0],-F,places=7)
        self.assertAlmostEqual(r.reactions[1],-F*BASE.length,places=7)
        self.assertEqual(r.displacement[0],0)
        self.assertEqual(r.rotation[0],0)

    def test_reversed_cantilever(self):
        a = BeamModel(BASE)
        b = BeamModel(replace(BASE,left=Support.FREE,right=Support.CLAMPED))
        u = a.static(a.point_load(node=BASE.elements,force=F)).displacement
        v = b.static(b.point_load(node=0,force=F)).displacement
        np.testing.assert_allclose(u,v[::-1],rtol=1e-8,atol=1e-12)

    def test_symmetric_support_reactions(self):
        for support in (Support.PINNED,Support.CLAMPED):
            with self.subTest(support=support):
                m = BeamModel(replace(BASE,left=support,right=support))
                r = m.static(m.point_load(node=BASE.elements//2,force=F))
                np.testing.assert_allclose(r.reactions[[0,-2]],[-F/2,-F/2],atol=1e-7)

    def test_step_undamped_matches_continuum(self):
        c = replace(BASE,left=Support.PINNED,right=Support.PINNED,damping_ratio=0.)
        m = BeamModel(c)
        t = np.linspace(0,.08,801)
        r = m.step(m.point_load(node=c.elements//2,force=F),t,modes=12)
        u,_ = pinned_step_reference(c,t,F)
        self.assertLess(relative(r.displacement[:,c.elements//2],u),.001)

    def test_invalid_load_and_time(self):
        m = BeamModel(BASE)
        with self.assertRaises(ValueError):
            m.static([1,2])
        with self.assertRaises(ValueError):
            m.point_load(node=-1,force=1)
        with self.assertRaises(ValueError):
            m.step(np.zeros_like(m.x),[0,0])

    def test_mode_support_and_order(self):
        m=BeamModel(BASE)
        r=m.modes(6)
        self.assertTrue(np.all(np.diff(r.frequency_hz)>0))
        self.assertTrue(np.all(r.shapes[:2,:]==0))
        with self.assertRaises(ValueError):
            m.modes(0)

    def test_result_arrays_readonly(self):
        m=BeamModel(BASE)
        r=m.static(np.zeros_like(m.x))
        with self.assertRaises(ValueError):
            r.displacement[0]=2

    def test_damped_step_approaches_static(self):
        m=BeamModel(BASE)
        f=m.point_load(node=BASE.elements,force=F)
        r=m.step(f,[0,100])
        np.testing.assert_allclose(r.displacement[-1],m.static(f).displacement,rtol=1e-7,atol=1e-12)


if __name__=='__main__':
    unittest.main()
