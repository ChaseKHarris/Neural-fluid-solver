"""Reuse local geometry of rigidly rotated screw-sweep slabs.

Each axial plane still has independent fields. Only material-independent
quadrature geometry is copied; boundary tags and assembly are unchanged.
"""
import numpy as np


class HelicalTemplates:
    """Find identical section cells at equal axial spans, up to FP roundoff."""

    def __init__(self, sectionCells, axialBounds):
        bounds=np.asarray(axialBounds)
        widths=np.diff(bounds,axis=1).ravel()
        atol=16*np.finfo(float).eps*np.max(np.abs(bounds))
        spans, slab=np.unique(bounds,axis=0,return_inverse=True)
        distinct=np.diff(spans,axis=1).ravel()
        cls=np.zeros(len(spans),dtype=int)
        representatives=[]
        for i,w in enumerate(distinct):
            k=next((k for k,v in enumerate(representatives) if abs(w-v)<=atol),len(representatives))
            if k==len(representatives):
                representatives.append(w)
            cls[i]=k
        _, transverse=np.unique(sectionCells,axis=0,return_inverse=True)
        _, self.representatives, self.indices=np.unique(
            np.column_stack((cls[slab], transverse)),axis=0,return_index=True,return_inverse=True)
        rep=self.representatives[self.indices]
        if np.any(abs(widths-widths[rep])>atol):
            raise ValueError("Inconsistent helical template widths")
        self.shift=bounds[:,0]-bounds[rep,0]

    def gradient(self, grad, pitch):
        """Rotate representative Cartesian gradients to every physical cell."""
        angle=(2*np.pi/pitch)*self.shift
        c,s=np.cos(angle)[:,None],np.sin(angle)[:,None]
        out=grad[self.indices]
        gx,gy=out[...,0].copy(),out[...,1].copy()
        out[...,0]=c*gx-s*gy
        out[...,1]=s*gx+c*gy
        return out
