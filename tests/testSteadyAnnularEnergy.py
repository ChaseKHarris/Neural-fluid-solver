import numpy as np
from numericalResearch.solvers.steadyAnnularEnergy import gradedRadius,solveSteadyAnnularEnergy

def testSteadyAnnularEnergy():
    a,b,L=.00381,.008,.0254
    r,z,T,u,g,m=solveSteadyAnnularEnergy(a,b,L,.05,1000,.001,.6,4180,5000,gradedRadius(a,b,32,2.5),L*np.linspace(0,1,65)**2)
    assert abs(m['pressureDrop_Pa']-.860336112)<1e-7
    assert abs(m['meanVelocity_m_s']-.05)<1e-10
    assert 4.36<m['peakWallRise_K']<4.39
    assert m['gradientRelativeL2']<.02 and m['energyError']<.001
    assert m['minimumRise_K']>-.001 and m['relativeResidual']<1e-9
