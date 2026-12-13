"""Analytical reference helpers recovered from the maintained regression tests.

This is a reconstructed helper, not the complete original benchmark driver.
"""
import numpy as np
from beam import BeamConfig, BeamModel, Support
BASE = BeamConfig(length=.8,width=.04,depth=.012,youngs_modulus=70e9,density=2700.,elements=32)
F=10.
def pinned_step_reference(config,time_s,force,terms=400):
    """Midspan displacement [m] and velocity [m/s] from continuum series."""
    n=np.arange(1,2*terms,2)
    w=(n*np.pi)**2/config.length**2*np.sqrt(config.youngs_modulus*config.inertia/(config.density*config.area))
    z=config.damping_ratio; wd=w*np.sqrt(1-z*z)
    static=2*force/(config.density*config.area*config.length*w*w)
    phase=time_s[:,None]*wd; decay=np.exp(-time_s[:,None]*z*w)
    return (1-decay*(np.cos(phase)+z*w/wd*np.sin(phase)))@static,(decay*np.sin(phase)*w*w/wd)@static
def relative(a,b):
    return np.linalg.norm(a-b)/np.linalg.norm(b)
