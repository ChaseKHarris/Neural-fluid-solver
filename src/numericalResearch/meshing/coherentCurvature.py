"""Project interior axial wall samples and spread corrections through ring rows.

The geometry planes and stationary interface are unchanged. The resulting
cubic map admits the same full-interval Bernstein determinant check.
"""
from dataclasses import replace
import numpy as np
import shapely as sh
from .cubicSweep import CubicSweep

def coherentCurvature(mapping: CubicSweep,rings: tuple,centers: np.ndarray,referenceBoundary,
                      pitch: float,alpha: float=1.,decayPower: float=1.) -> CubicSweep:
    if not 0<=alpha<=1 or decayPower<=0:raise ValueError('Invalid correction policy')
    out=replace(mapping);controls=mapping.controls.copy()
    for k in range(len(mapping.z)-1):
        delta=[]
        for t in (1/3,2/3):
            p,_=mapping.evaluate(k,t);change=np.zeros((mapping.n,2));phase=2*np.pi*p[0,2]/pitch
            c,s=np.cos(phase),np.sin(phase);R=np.array([[c,-s],[s,c]])
            for ids,center in zip(rings,centers):
                local=(p[ids[0],:2]-center)@R
                projected=sh.get_coordinates(sh.get_point(sh.shortest_line(sh.points(local),referenceBoundary),1))
                d=(projected-local)@R.T;change[ids[0]]=d
                angle=np.mod(np.arctan2(local[:,1],local[:,0]),2*np.pi);order=np.argsort(angle)
                for j,row in enumerate(ids[1:-1],1):
                    q=(p[row,:2]-center)@R;u=np.mod(np.arctan2(q[:,1],q[:,0]),2*np.pi)
                    w=(1-j/(len(ids)-1))**decayPower
                    change[row]=w*np.column_stack([np.interp(u,angle[order],d[order,i],period=2*np.pi) for i in range(2)])
            delta.append(change)
        controls[k,1]+=alpha*(3*delta[0]-1.5*delta[1]);controls[k,2]+=alpha*(3*delta[1]-1.5*delta[0])
    object.__setattr__(out,'controls',controls)
    return out
