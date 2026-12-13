import unittest
from dataclasses import replace
import numpy as np
from numericalResearch.structures.beam import BeamConfig, BeamModel
from numericalResearch.structures.mechanicalHistory import MechanicalHistorySolver, Integrator


class TestHistory(unittest.TestCase):
    def setUp(self):
        self.config = BeamConfig(length=.5,width=.03,depth=.01,youngsModulus=70e9,density=2700,elements=6)
        self.beam = BeamModel(self.config)
        self.solver = MechanicalHistorySolver(self.beam, modes=3)
        self.t = np.linspace(0,.1,201)
        self.load = np.sin(30*self.t)[:,None]*self.beam.pointLoad(node=6,force=1.)

    def test_zero_load(self):
        for method in Integrator:
            r=self.solver.solve(self.t,np.zeros_like(self.load),method=method)
            self.assertEqual(np.max(abs(r.displacement)),0.)
            self.assertEqual(np.max(abs(r.acceleration)),0.)

    def test_linearity(self):
        for method in Integrator:
            a=self.solver.solve(self.t,self.load,method=method)
            b=self.solver.solve(self.t,2*self.load,method=method)
            np.testing.assert_allclose(b.velocity,2*a.velocity,atol=1e-12)

    def test_damped_step(self):
        f=self.beam.pointLoad(node=6,force=1.)
        r=self.solver.solve(self.t,np.broadcast_to(f,self.load.shape))
        s=self.beam.step(f,self.t,modes=3)
        np.testing.assert_allclose(r.displacement,s.displacement,atol=1e-12)
        np.testing.assert_allclose(r.velocity,s.velocity,atol=1e-11)

    def test_invalid_timestamps(self):
        for t in (self.t+1.,self.t[::-1],np.zeros_like(self.t)):
            with self.assertRaises(ValueError): self.solver.solve(t,self.load)

    def test_invalid_force_shape(self):
        with self.assertRaises(ValueError): self.solver.solve(self.t,self.load.T)

    def test_nonfinite(self):
        self.load[2,1]=np.nan
        with self.assertRaises(ValueError): self.solver.solve(self.t,self.load)

    def test_results_readonly(self):
        r=self.solver.solve(self.t,self.load)
        self.assertEqual(r.displacement.shape,self.load.shape)
        self.assertEqual(r.modalVelocity.shape,(len(self.t),3))
        for arr in (r.displacement,r.velocity,r.acceleration,r.energyJ,r.timeS):
            self.assertFalse(arr.flags.writeable)

    def test_method_validation(self):
        with self.assertRaises(ValueError): self.solver.solve(self.t,self.load,method='bogus')

    def test_constrained_force(self):
        f=np.ones((len(self.t),1))*self.beam.pointLoad(node=0,force=1.)
        self.assertEqual(np.max(abs(self.solver.solve(self.t,f).displacement)),0.)

    def test_no_damping_loss(self):
        solver=MechanicalHistorySolver(BeamModel(replace(self.config,dampingRatio=0)),modes=3)
        self.assertEqual(np.max(abs(solver.solve(self.t,self.load).dissipatedEnergyJ)),0.)

if __name__=='__main__': unittest.main()
