import unittest
from dataclasses import replace
import numpy as np
from numericalResearch.structures.beam import BeamConfig, BeamModel, Support
BASE = BeamConfig(length=.8,width=.04,depth=.012,youngsModulus=70e9,density=2700.,elements=32)
F=10.
def pinnedStepReference(config,timeS,force,terms=400):
    """Midspan displacement [m] and velocity [m/s] from continuum series."""
    n=np.arange(1,2*terms,2)
    w=(n*np.pi)**2/config.length**2*np.sqrt(config.youngsModulus*config.inertia/(config.density*config.area))
    z=config.dampingRatio; wd=w*np.sqrt(1-z*z)
    static=2*force/(config.density*config.area*config.length*w*w)
    phase=timeS[:,None]*wd; decay=np.exp(-timeS[:,None]*z*w)
    return (1-decay*(np.cos(phase)+z*w/wd*np.sin(phase)))@static,(decay*np.sin(phase)*w*w/wd)@static
def relative(a,b):
    return np.linalg.norm(a-b)/np.linalg.norm(b)


class BeamTests(unittest.TestCase):
    def test_invalid_properties(self):
        for name, value in [('length',0), ('density',np.nan), ('elements',2.5), ('dampingRatio',1)]:
            with self.subTest(name=name), self.assertRaises(ValueError):
                replace(BASE, **{name:value})

    def test_rigid_body_supports_rejected(self):
        with self.assertRaises(ValueError):
            replace(BASE,left=Support.FREE,right=Support.PINNED)

    def test_cantilever_reactions(self):
        model = BeamModel(BASE)
        r = model.static(model.pointLoad(node=BASE.elements,force=F))
        self.assertAlmostEqual(r.reactions[0],-F,places=7)
        self.assertAlmostEqual(r.reactions[1],-F*BASE.length,places=7)
        self.assertEqual(r.displacement[0],0)
        self.assertEqual(r.rotation[0],0)

    def test_reversed_cantilever(self):
        a = BeamModel(BASE)
        b = BeamModel(replace(BASE,left=Support.FREE,right=Support.CLAMPED))
        u = a.static(a.pointLoad(node=BASE.elements,force=F)).displacement
        v = b.static(b.pointLoad(node=0,force=F)).displacement
        np.testing.assert_allclose(u,v[::-1],rtol=1e-8,atol=1e-12)

    def test_symmetric_support_reactions(self):
        for support in (Support.PINNED,Support.CLAMPED):
            with self.subTest(support=support):
                m = BeamModel(replace(BASE,left=support,right=support))
                r = m.static(m.pointLoad(node=BASE.elements//2,force=F))
                np.testing.assert_allclose(r.reactions[[0,-2]],[-F/2,-F/2],atol=1e-7)

    def test_step_undamped_matches_continuum(self):
        c = replace(BASE,left=Support.PINNED,right=Support.PINNED,dampingRatio=0.)
        m = BeamModel(c)
        t = np.linspace(0,.08,801)
        r = m.step(m.pointLoad(node=c.elements//2,force=F),t,modes=12)
        u,_ = pinnedStepReference(c,t,F)
        self.assertLess(relative(r.displacement[:,c.elements//2],u),.001)

    def test_invalid_load_and_time(self):
        m = BeamModel(BASE)
        with self.assertRaises(ValueError):
            m.static([1,2])
        with self.assertRaises(ValueError):
            m.pointLoad(node=-1,force=1)
        with self.assertRaises(ValueError):
            m.step(np.zeros_like(m.x),[0,0])

    def test_mode_support_and_order(self):
        m=BeamModel(BASE)
        r=m.modes(6)
        self.assertTrue(np.all(np.diff(r.frequencyHz)>0))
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
        f=m.pointLoad(node=BASE.elements,force=F)
        r=m.step(f,[0,100])
        np.testing.assert_allclose(r.displacement[-1],m.static(f).displacement,rtol=1e-7,atol=1e-12)


if __name__=='__main__':
    unittest.main()
